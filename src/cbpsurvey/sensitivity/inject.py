"""Injection-recovery and simulated-null tests on survey light curves (step 4).

Planet transits are injected into the mission flux *before* Quicklook fits
and removes the binary, so recovery includes eclipse-subtraction losses.
The injection profile, eligible-window rule and null simulation follow
Quicklook's ``scripts/benchmark_circumbinary.py`` (validation report).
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

from ..search.lightcurves import fetch_lightcurves, safe_name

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
)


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


def null_flux(frame, time, fit, rng):
    """Phase-locked eclipse residuals plus gap-aware, lag-one correlated noise."""
    flux = frame.flux.to_numpy()
    model = frame.binary_model.to_numpy()
    flat = frame.normalized_input.to_numpy()
    residual = flat - model
    ok = np.isfinite(residual)
    outside = ok & ~frame.eclipse_mask.to_numpy()
    scatter = 1.4826 * np.median(abs(residual[outside] - np.median(residual[outside])))
    cadence = np.median(np.diff(time))
    pairs = outside[1:] & outside[:-1] & (np.diff(time) < 1.5 * cadence)
    clipped = np.clip(residual, -4 * scatter, 4 * scatter)
    rho = np.clip(np.corrcoef(clipped[:-1][pairs], clipped[1:][pairs])[0, 1], -0.95, 0.95)
    if not np.isfinite(rho) or not scatter > 0:
        raise ValueError("Insufficient out-of-eclipse noise for a null simulation")
    phase = ((time - fit["epoch_bjd"]) / fit["period_days"]) % 1
    bins = np.floor(phase * np.ceil(fit["period_days"] / cadence)).astype(int)
    shape_error = np.zeros(len(time))
    for b in np.unique(bins[ok & ~outside]):
        inside = (bins == b) & ok & ~outside
        shape_error[inside] = np.median(residual[inside])
    noise = rng.normal(0, scatter, len(time))
    gaps = np.r_[True, np.diff(time) >= 1.5 * cadence]
    for i in range(1, len(time)):
        if not gaps[i]:
            noise[i] = rho * noise[i - 1] + np.sqrt(1 - rho**2) * noise[i]
    out = flux.copy()
    out[ok] = (model[ok] + shape_error[ok] + noise[ok]) * flux[ok] / flat[ok]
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


def run_trials(target, prior, frame, sources, config, search):
    """Control search, injected trials and simulated nulls for one light curve."""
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
    nulls = []
    for _ in range(config.n_nulls):
        trial = frame.copy()
        trial["flux"] = null_flux(base, time, fit, rng)
        trial["raw_flux"] = trial.flux
        _, events = search(trial, sources, prior)
        nulls.append(trim(events))
    return dict(
        binary_period_days=fit["period_days"],
        sham_events=trim(sham),
        trials=trials,
        skipped_classes=skipped,
        null_events=nulls,
        baseline_days=float(np.ptp(time)),
        segments=sorted({s["segment"] for s in sources}),
    )


def result_path(out_dir: Path, target: str) -> Path:
    return Path(out_dir) / "injections" / f"{safe_name(target)}.json"


def run_target(target: str, mission: str, config: InjectionConfig) -> dict:
    """Never raises; writes one JSON record per target."""
    from quicklook.circumbinary import search

    start = clock.monotonic()
    record = dict(target=target, mission=mission, config=asdict(config))
    try:
        prior, frame, sources = load_frame(target, mission, config)
        record.update(status="ok", **run_trials(target, prior, frame, sources, config, search))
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
