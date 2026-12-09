"""Injection-recovery and simulated-null tests on survey light curves (step 4).

Planet transits are injected into the mission flux *before* Quicklook fits
and removes the binary, so recovery includes eclipse-subtraction losses.
The injection profile and eligible-window rule follow Quicklook's
``scripts/benchmark_circumbinary.py``. The null simulation extends it to two
timescales (see ``null_flux``): a single AR(1) fitted to the total scatter put
day-scale stellar variability onto transit timescales and made nulls 3-6x
noisier than the data for variable stars and too quiet for quiet ones.
"""

from __future__ import annotations

import hashlib
import json
import time as clock
import traceback
from dataclasses import asdict, dataclass
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from ..search.edges import EDGE_CUTOFF_DAYS, search_with_cutoff
from ..search.lightcurves import fetch_lightcurves, safe_name
from ..search.pool import time_limit
from ..search.prewhiten import prewhitened
from ..search.rednoise import RED_SCALE_RULE

EVENT_KEYS = (
    "t0",
    "duration",
    "depth",
    "snr",
    "delta_bic_systematics",
    "primary_pass",
    "masked_detection",
    "binary_phase",
    "eclipse_overlap",
    "recurrent_contact",
    "dist_to_gap",
    "raw_depth",
)
# Two-scale nulls keep observed residual structure slower than this (days) and
# simulate only faster noise; chunks split at gaps like Quicklook's detrending.
# It matches the search's 3-day biweight: only structure the search removes
# anyway is copied, so real transit-length dips are never inherited by a null.
SLOW_WINDOW_DAYS = 3.0
CHUNK_GAP_DAYS = 0.5
# Recorded with every null set so results from different null models never mix.
NULL_MODEL = "two-scale-surrogate-3d"
NULL_STREAM = 1
# Fast-noise surrogates: robust clipping level and minimum chunk size.
OUTLIER_SIGMA = 5.0
MIN_CHUNK_POINTS = 20


@dataclass(frozen=True)
class InjectionConfig:
    catalog: Path
    out_dir: Path
    cache_dir: Path
    depths_ppt: tuple[float, ...] = (1.0, 2.0, 4.0, 8.0)
    durations_hours: tuple[float, ...] = (4.0, 10.0)
    centers_per_class: int = 1
    n_nulls: int = 4
    seed: int = 80081
    quality_bitmask: str = "default"
    fluxtype: str = "pdcsap"
    max_segments: int | None = 4
    edge_cutoff_days: float = EDGE_CUTOFF_DAYS
    red_scale_rule: str = RED_SCALE_RULE
    # Remove sinusoids before every search (strongly variable samples).
    prewhiten: bool = False
    # Wall-clock limit per target (s); a target that runs longer is recorded as failed.
    time_limit_s: float | None = None


def eligible_centers(time, eclipse, duration, exposure, at_edge):
    """Indices with local coverage on both sides; ``at_edge`` straddles a stellar contact."""
    centers = []
    for i, center in enumerate(time):
        left, right = time.searchsorted([center - duration / 2, center + duration / 2])
        lo, hi = time.searchsorted([center - duration, center + duration])
        if min(left - lo, hi - right, (right - left) / 2) < 0.4 * duration / exposure:
            continue
        local = eclipse[left:right]
        if (at_edge and local.any() and not local.all()) or (not at_edge and not local.any()):
            centers.append(i)
    return np.asarray(centers, dtype=int)


def injection_profile(time, center, duration, exposure):
    """Trapezoid with 20% ingress/egress, integrated over each exposure."""
    offsets = ((np.arange(21) + 0.5) / 21 - 0.5) * exposure
    phase = abs(time[:, None] - center + offsets) / duration
    return np.clip((0.5 - phase) / 0.2, 0, 1).mean(axis=1)


def matches(events, center, duration):
    return [event for event in events if abs(event["t0"] - center) <= duration / 2]


def slow_component(time, residual, valid, window_days=SLOW_WINDOW_DAYS):
    """Running median of ``residual`` over ``window_days`` within each data chunk.

    Only ``valid`` (out-of-eclipse) points enter the median; the rest are
    interpolated from neighbors. Chunks split at gaps longer than CHUNK_GAP_DAYS,
    as in Quicklook's detrending, so no structure leaks across gaps.
    """
    slow = np.zeros(len(time))
    cadence = np.median(np.diff(time))
    window = max(5, round(window_days / cadence))
    for idx in chunks(time):
        values = np.where(valid[idx], residual[idx], np.nan)
        if not np.isfinite(values).any():
            continue
        median = pd.Series(values).rolling(window, center=True, min_periods=1).median()
        slow[idx] = median.interpolate(limit_direction="both").to_numpy()
    return slow


def ar1_noise(time, scatter, rho, rng):
    """Lag-one correlated Gaussian noise that restarts after every gap."""
    cadence = np.median(np.diff(time))
    noise = rng.normal(0, scatter, len(time))
    gaps = np.r_[True, np.diff(time) >= 1.5 * cadence]
    for i in range(1, len(time)):
        if not gaps[i]:
            noise[i] = rho * noise[i - 1] + np.sqrt(1 - rho**2) * noise[i]
    return noise


def chunks(time, gap_days=CHUNK_GAP_DAYS):
    """Index arrays of continuous data, split at gaps longer than ``gap_days``."""
    return np.split(np.arange(len(time)), np.where(np.diff(time) > gap_days)[0] + 1)


def surrogate(values, valid, rng):
    """Gaussian noise with the power spectrum of ``values[valid]`` (random Fourier phases).

    Invalid points (eclipses) are filled by linear interpolation and the chunk
    is mirror-extended before the transform, so neither eclipse gaps nor the
    jump between the chunk's ends turn slow variability into broadband noise.
    Outliers beyond OUTLIER_SIGMA robust sigma are clipped so flares and
    isolated dips do not set the noise level.
    """
    good = valid & np.isfinite(values)
    if good.sum() < MIN_CHUNK_POINTS:
        return np.zeros(len(values))
    center = np.median(values[good])
    sigma = 1.4826 * np.median(np.abs(values[good] - center))
    index = np.arange(len(values))
    x = np.clip(values[good] - center, -OUTLIER_SIGMA * sigma, OUTLIER_SIGMA * sigma)
    x = np.interp(index, index[good], x)
    mirrored = np.r_[x, x[::-1]]
    amplitude = np.abs(np.fft.rfft(mirrored))
    amplitude[0] = 0.0
    phases = np.exp(2j * np.pi * rng.uniform(size=len(amplitude)))
    return np.fft.irfft(amplitude * phases, len(mirrored))[: len(x)]


def fast_noise(time, fast, outside, rng):
    """Noise with the observed high-passed residual's spectrum, chunk by chunk."""
    noise = np.zeros(len(time))
    for idx in chunks(time):
        noise[idx] = surrogate(fast[idx], outside[idx], rng)
    return noise


def eclipse_shape_error(time, residual, fit, inside):
    """Phase-binned median residual inside eclipses (imperfect eclipse model)."""
    cadence = np.median(np.diff(time))
    phase = ((time - fit["epoch_bjd"]) / fit["period_days"]) % 1
    bins = np.floor(phase * np.ceil(fit["period_days"] / cadence)).astype(int)
    shape = np.zeros(len(time))
    for b in np.unique(bins[inside]):
        members = (bins == b) & inside
        shape[members] = np.median(residual[members])
    return shape


def null_flux(frame, time, fit, rng):
    """Two-scale planet-free light curve built on the observed one.

    Keeps the observed residual structure slower than SLOW_WINDOW_DAYS (stellar
    variability the binary model misses, so detrending and data edges behave
    as in the real light curve) and the phase-locked eclipse-shape error, and
    replaces only the faster residual with a phase-randomized surrogate of the
    high-passed residual (``fast_noise``), which has the same noise spectrum
    on every timescale.
    Matching noise on transit timescales is what sets the false-alarm rate.
    """
    flux = frame.flux.to_numpy()
    model = frame.binary_model.to_numpy()
    flat = frame.normalized_input.to_numpy()
    residual = flat - model
    ok = np.isfinite(residual)
    outside = ok & ~frame.eclipse_mask.to_numpy()
    slow = slow_component(time, residual, outside)
    shape = eclipse_shape_error(time, residual - slow, fit, ok & ~outside)
    noise = fast_noise(time, np.where(ok, residual - slow, 0.0), outside, rng)
    out = flux.copy()
    out[ok] = (model[ok] + slow[ok] + shape[ok] + noise[ok]) * flux[ok] / flat[ok]
    return out


def trim(events):
    return [{k: e.get(k) for k in EVENT_KEYS} for e in events]


def target_seed(seed: int, target: str) -> int:
    return seed + int(hashlib.sha256(target.encode()).hexdigest()[:8], 16)


def load_frame(target, mission, config):
    from quicklook.circumbinary_io import catalog_row, read_curves

    prior = catalog_row(config.catalog, target)
    _, paths = fetch_lightcurves(target, mission, config.cache_dir)
    if config.max_segments is not None:
        paths = sorted(paths)[: config.max_segments]
    frame, sources = read_curves(paths, config.quality_bitmask, config.fluxtype)
    return prior, frame, sources


def build_search(config):
    search = search_with_cutoff(config.edge_cutoff_days)
    return prewhitened(search) if config.prewhiten else search


def null_base(frame, sources, prior, search):
    """Searched copy of the light curve, and its binary fit, to build nulls on."""
    base = frame.copy()
    fit, _ = search(base, sources, prior)
    return base, fit


def run_trials(target, prior, frame, sources, config, search, null_base_search=None):
    """Control search, injected trials and simulated nulls for one light curve.

    Pass ``null_base_search`` when ``search`` alters the flux (pre-whitening):
    nulls must be built on the light curve that still has the variability.
    """
    rng = np.random.default_rng(target_seed(config.seed, target))
    base = frame.copy()
    fit, sham = search(base, sources, prior)
    time = base.time.to_numpy()
    exposure = float(np.median([s["exposure_days"] for s in sources]))
    eclipse = base.eclipse_mask.to_numpy()
    trials, skipped = [], []
    for hours, at_edge in product(config.durations_hours, (False, True)):
        duration = hours / 24
        choices = eligible_centers(time, eclipse, duration, exposure, at_edge)
        if len(choices) < config.centers_per_class:
            skipped.append(dict(duration_hours=hours, edge=at_edge))
            continue
        centers = rng.choice(choices, size=config.centers_per_class, replace=False)
        for depth_ppt, i in product(config.depths_ppt, centers):
            trial = frame.copy()
            profile = injection_profile(time, time[i], duration, exposure)
            for key in ("flux", "raw_flux"):
                trial[key] -= depth_ppt * 1e-3 * np.median(frame[key]) * profile
            _, events = search(trial, sources, prior)
            detected = matches(events, time[i], duration)
            old = matches(sham, time[i], duration)
            trials.append(
                dict(
                    center_bjd=float(time[i]),
                    duration_hours=hours,
                    depth_ppt=depth_ppt,
                    edge=at_edge,
                    binary_phase=float(((time[i] - fit["epoch_bjd"]) / fit["period_days"]) % 1),
                    sham_match=bool(old),
                    matched=trim(detected),
                    new_recovery=bool(detected) and not old,
                    triggers=len(events),
                )
            )
    plain, plain_fit = (
        null_base(frame, sources, prior, null_base_search) if null_base_search else (base, fit)
    )
    nulls = simulate_nulls(plain, frame, plain_fit, sources, prior, config, search, rng)
    return dict(
        null_model=NULL_MODEL,
        binary_period_days=fit["period_days"],
        sham_events=trim(sham),
        trials=trials,
        skipped_classes=skipped,
        null_events=nulls,
        baseline_days=float(np.ptp(time)),
        segments=sorted({s["segment"] for s in sources}),
    )


def simulate_nulls(base, frame, fit, sources, prior, config, search, rng):
    """Search ``config.n_nulls`` planet-free versions of the light curve."""
    time = base.time.to_numpy()
    nulls = []
    for _ in range(config.n_nulls):
        trial = frame.copy()
        trial["flux"] = null_flux(base, time, fit, rng)
        trial["raw_flux"] = trial.flux
        _, events = search(trial, sources, prior)
        nulls.append(trim(events))
    return nulls


def replace_nulls(target, record, search=None):
    """Re-simulate only the nulls of a completed record with the current null model.

    Injected trials do not use the null model, so they are kept. Nulls use
    their own random stream so they do not depend on how many trials ran.
    """
    config = InjectionConfig(
        **{
            **record["config"],
            **{k: Path(record["config"][k]) for k in ("catalog", "out_dir", "cache_dir")},
            "depths_ppt": tuple(record["config"]["depths_ppt"]),
            "durations_hours": tuple(record["config"]["durations_hours"]),
            # Records written before the edge cutoff existed searched all data.
            "edge_cutoff_days": record["config"].get("edge_cutoff_days", 0.0),
            "red_scale_rule": record["config"].get("red_scale_rule", "fail-open"),
        }
    )
    plain = search or search_with_cutoff(config.edge_cutoff_days)
    search = search or build_search(config)
    prior, frame, sources = load_frame(target, record["mission"], config)
    base, fit = null_base(frame, sources, prior, plain)
    rng = np.random.default_rng((target_seed(config.seed, target), NULL_STREAM))
    nulls = simulate_nulls(base, frame, fit, sources, prior, config, search, rng)
    return dict(record, null_events=nulls, null_model=NULL_MODEL)


def rerun_nulls(out_dir: Path, target: str) -> dict:
    """Never raises; updates one record in place, keeping the old one on failure."""
    path = result_path(out_dir, target)
    record = json.loads(path.read_text())
    if record.get("status") != "ok" or record.get("null_model") == NULL_MODEL:
        return dict(target=target, status="skipped")
    start = clock.monotonic()
    try:
        updated = replace_nulls(target, record)
    except Exception as exc:  # noqa: BLE001 - failures are counted per target
        return dict(target=target, status="failed", error=str(exc)[:300])
    updated["null_elapsed_s"] = round(clock.monotonic() - start, 1)
    path.write_text(json.dumps(updated, indent=1, default=str))
    return dict(target=target, status="ok")


def result_path(out_dir: Path, target: str) -> Path:
    return Path(out_dir) / "injections" / f"{safe_name(target)}.json"


def run_target(target: str, mission: str, config: InjectionConfig) -> dict:
    """Never raises; writes one JSON record per target."""
    search = build_search(config)
    plain = search_with_cutoff(config.edge_cutoff_days) if config.prewhiten else None
    start = clock.monotonic()
    record = dict(target=target, mission=mission, config=asdict(config))
    try:
        with time_limit(config.time_limit_s):
            prior, frame, sources = load_frame(target, mission, config)
            result = run_trials(target, prior, frame, sources, config, search, plain)
        record.update(status="ok", **result)
    except Exception as exc:  # noqa: BLE001 - failures are counted per target
        record.update(status="failed", error=str(exc)[:500], traceback=traceback.format_exc(4))
    record["elapsed_s"] = round(clock.monotonic() - start, 1)
    path = result_path(config.out_dir, target)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=1, default=str))
    return dict(target=target, status=record["status"])


def draw_sample(catalog: Path, size: int, seed: int) -> list[tuple[str, str]]:
    """Seeded random validation sample from a selection, fixed before any search."""
    import pandas as pd

    rows = pd.read_csv(catalog, usecols=["target", "mission"], dtype={"target": str})
    picked = rows.sample(n=min(size, len(rows)), random_state=seed)
    return list(zip(picked.target, picked.mission, strict=True))
