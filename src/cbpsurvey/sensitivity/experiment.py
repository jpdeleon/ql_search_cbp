"""Generate independent planted and planet-free trials on cached survey photometry."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from ..search.edges import search_with_cutoff
from ..search.lightcurves import cached_lightcurves, safe_name
from ..search.pool import time_limit
from ..search.prewhiten import remove_sinusoids
from ..search.runner import _check_identity, quicklook_version
from ..vetting.shortlist import STRONG_VARIABILITY_RATIO, frame_variability_ratio
from .inject import (
    eligible_centers,
    fast_noise,
    injection_profile,
    null_flux,
    slow_component,
    target_seed,
)


def make_null(frame, base, fit, rng):
    """Share the simulated stellar signal while preserving raw-channel excess noise."""
    trial = frame.copy()
    time = frame.time.to_numpy()
    trial["flux"] = null_flux(base, time, fit, rng)
    for _, group in frame.groupby("source"):
        idx = group.index
        raw_scale = np.nanmedian(group.raw_flux)
        scale = np.nanmedian(group.flux)
        difference = (group.raw_flux / raw_scale - group.flux / scale).to_numpy()
        outside = ~base.loc[idx, "eclipse_mask"].to_numpy() & np.isfinite(difference)
        slow = slow_component(time[idx], difference, outside)
        extra = fast_noise(time[idx], difference - slow, outside, rng)
        trial.loc[idx, "raw_flux"] = raw_scale * (trial.loc[idx, "flux"] / scale + slow + extra)
        trial.loc[idx[group.raw_flux.isna()], "raw_flux"] = np.nan
    return trial


def placements(base, sources, rng, hours, edge, count):
    """Eligible centers by source at its own integration time."""
    choices = []
    for label, group in base.groupby("source"):
        indices = eligible_centers(
            group.time.to_numpy(),
            group.eclipse_mask.to_numpy(),
            hours / 24,
            sources[label]["exposure_days"],
            edge,
        )
        choices.extend(group.index[indices])
    centers = []
    while choices and len(centers) < count:
        center = float(base.time.iloc[rng.choice(choices)])
        centers.append(center)
        choices = [i for i in choices if abs(base.time.iat[i] - center) > max(1, hours / 12)]
    return centers


def plant(frame, sources, centers, hours, depth):
    trial = frame.copy()
    for label, group in frame.groupby("source"):
        profile = sum(
            injection_profile(
                group.time.to_numpy(), center, hours / 24, sources[label]["exposure_days"]
            )
            for center in centers
        )
        for key in ("flux", "raw_flux"):
            trial.loc[group.index, key] -= depth * 1e-3 * np.nanmedian(group[key]) * profile
    return trial


def search_trial(frame, sources, prior, target, directory, cutoff):
    from quicklook.circumbinary import save_results

    search = search_with_cutoff(cutoff)
    plain = frame.copy()
    fit, events = search(plain, sources, prior)
    save_results(directory / "plain.zip", target, plain, sources, prior, fit, events, True)
    ratio = frame_variability_ratio(plain)
    details = dict(
        variability_ratio=ratio, variable_selected=bool(ratio > STRONG_VARIABILITY_RATIO)
    )
    if details["variable_selected"]:
        try:
            whitened = frame.copy()
            cols = remove_sinusoids(frame, ~plain.eclipse_mask.to_numpy(bool), fit["period_days"])
            for key, values in cols.items():
                whitened[key] = values
            white_fit, events = search(whitened, sources, prior)
            save_results(
                directory / "variable.zip",
                target,
                whitened,
                sources,
                prior,
                white_fit,
                events,
                True,
            )
        except Exception as exc:
            details["variable_error"] = str(exc)
    return plain, fit, details


def generate(target, mission, config, design_index):
    from quicklook.circumbinary_io import catalog_row, read_curves

    root = config.out_dir / "trials" / safe_name(target)
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(target_seed(config.seed, target))
    null_rng = np.random.default_rng([target_seed(config.seed, target), 1])
    records = []

    def search(frame, name):
        with time_limit(config.time_limit_s):
            return search_trial(frame, sources, prior, target, root / name, config.edge_cutoff_days)

    def record(name, **fields):
        records.append(dict(trial=name, **fields))
        tmp = root / "records.tmp"
        tmp.write_text(json.dumps(records, indent=2))
        tmp.replace(root / "records.json")

    try:
        prior = catalog_row(config.catalog, target)
        cached = cached_lightcurves(target, mission, config.cache_dir, None)
        if not cached:
            raise ValueError(f"No complete cached light curves for {target}")
        frame, sources = read_curves(cached[1], config.quality_bitmask, config.fluxtype)
        frame = frame.reset_index(drop=True)
        _check_identity(target, sources)
        base, fit, details = search(frame, "control")
        record("control", status="ok", **details)
    except Exception as exc:
        record("control", status="failed", error=str(exc))
        return dict(target=target, status="failed")

    def run(name, trial, **truth):
        try:
            _, _, details = search(trial, name)
        except Exception as exc:
            record(name, status="failed", error=str(exc), **truth)
        else:
            record(name, status="ok", **truth, **details)

    for i, hours in enumerate((1.0, 2.0, 4.0, 10.0)):
        for edge in (False, True):
            name = f"plant-{i}-{int(edge)}"
            depth = config.depths_ppt[(design_index + i + int(edge)) % len(config.depths_ppt)]
            count = 2 if i == design_index % 4 and not edge else 1
            centers = placements(base, sources, rng, hours, edge, count)
            truth = dict(hours=hours, depth=depth, edge=edge, count=count, centers=centers)
            if len(centers) != count:
                record(name, status="no eligible placement", **truth)
                continue
            run(name, plant(frame, sources, centers, hours, depth), **truth)
    for i in range(config.n_nulls):
        run(f"null-{i}", make_null(frame, base, fit, null_rng))
    return dict(target=target, status="ok")


def generate_sample(catalog, sample, cache, out, workers, seed, cutoff, nulls, time_limit_s=None):
    import pandas as pd

    from ..catalog.release import code_revision
    from ..search.pool import run_parallel
    from .inject import InjectionConfig

    rows = pd.read_csv(sample)
    if rows.empty or rows.target.duplicated().any():
        raise ValueError("Sample must contain distinct targets")
    catalog_rows = pd.read_csv(catalog, usecols=["target", "mission"])
    valid = rows[["target", "mission"]].merge(
        catalog_rows, how="left", indicator=True, validate="one_to_one"
    )
    if not valid["_merge"].eq("both").all():
        raise ValueError("Each sampled target and mission must occur in the search catalog")
    if nulls < 1:
        raise ValueError("At least one null realization is required")
    config = InjectionConfig(
        catalog,
        out,
        cache,
        seed=seed,
        edge_cutoff_days=cutoff,
        n_nulls=nulls,
        max_segments=None,
        time_limit_s=time_limit_s,
    )
    out.mkdir(parents=True, exist_ok=True)
    manifest = dict(
        seed=seed,
        targets=rows.target.tolist(),
        catalog=str(catalog),
        sample=str(sample),
        cache=str(cache),
        cutoff=cutoff,
        nulls=nulls,
        code_revision=code_revision(),
        quicklook_version=quicklook_version(),
        depths_ppt=list(config.depths_ppt),
        durations_hours=[1, 2, 4, 10],
        generator_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        sample_sha256=hashlib.sha256(sample.read_bytes()).hexdigest(),
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
    )
    with (out / "experiment.json").open("x") as handle:
        json.dump(manifest, handle, indent=2)
    jobs = [(r.target, r.mission, config, i) for i, r in enumerate(rows.itertuples())]
    return run_parallel(generate, jobs, workers)
