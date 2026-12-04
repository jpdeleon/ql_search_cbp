"""Rebuild one stored null light curve exactly and show what Quicklook sees near given times.

The seed sequence of run_trials is replayed: the control search runs for real,
injected trials only consume their random draws (no search), then the requested
null is generated with null_flux and searched once. For each requested time the
script prints, within +/-0.5 d, the real and null flux, Quicklook's detrended
input, binary model, residual and masked reductions.

Usage:
  uv run --extra search python scripts/replay_null.py <run_dir> <target> <null_index> t0 [t0 ...]
"""

import json
import sys
from itertools import product
from pathlib import Path

import numpy as np

from cbpsurvey.sensitivity.inject import (
    InjectionConfig,
    eligible_centers,
    load_frame,
    null_flux,
    target_seed,
)

COLUMNS = ("normalized_input", "binary_model", "residual_flux", "masked_flat_flux")


def replay(target: str, record: dict, null_index: int):
    from quicklook.circumbinary import search

    config = InjectionConfig(**{**record["config"], "catalog": Path(record["config"]["catalog"])})
    prior, frame, sources = load_frame(target, record["mission"], config)
    rng = np.random.default_rng(target_seed(config.seed, target))
    base = frame.copy()
    fit, _ = search(base, sources, prior)
    time = base.time.to_numpy()
    exposure = float(np.median([s["exposure_days"] for s in sources]))
    eclipse = base.eclipse_mask.to_numpy()
    for hours, at_edge in product(config.durations_hours, (False, True)):
        choices = eligible_centers(time, eclipse, hours / 24, exposure, at_edge)
        if len(choices) >= config.centers_per_class:
            rng.choice(choices, size=config.centers_per_class, replace=False)
    for _ in range(null_index):
        null_flux(base, time, fit, rng)
    null = frame.copy()
    null["flux"] = null_flux(base, time, fit, rng)
    null["raw_flux"] = null.flux
    _, events = search(null, sources, prior)
    return base, null, events


def describe(base, null, t0: float) -> None:
    near = (base.time - t0).abs() < 0.5
    print(f"\n t0={t0:.3f}: {int(near.sum())} cadences within 0.5 d")
    rows = np.flatnonzero(near.to_numpy())
    if not len(rows):
        return
    step = max(1, len(rows) // 12)
    print(
        "   time        real_flux/med null_flux/med " + " ".join(f"{c[:12]:>12}" for c in COLUMNS)
    )
    med_real, med_null = np.nanmedian(base.flux), np.nanmedian(null.flux)
    for i in rows[::step]:
        values = " ".join(f"{null[c].iloc[i]:12.5f}" for c in COLUMNS)
        print(
            f"   {base.time.iloc[i]:.4f} {base.flux.iloc[i] / med_real:13.5f} "
            f"{null.flux.iloc[i] / med_null:13.5f} {values}"
        )


def main(run_dir: str, target: str, null_index: str, *t0s: str) -> None:
    record = json.loads(Path(run_dir, "injections", f"{target.replace(' ', '_')}.json").read_text())
    base, null, events = replay(target, record, int(null_index))
    stored = record["null_events"][int(null_index)]
    print(f"replayed events: {len(events)}; stored events: {len(stored)}")
    print("replayed t0:", sorted(round(e["t0"], 3) for e in events))
    print("stored   t0:", sorted(round(e["t0"], 3) for e in stored))
    for value in map(float, t0s):
        describe(base, null, value)


if __name__ == "__main__":
    main(*sys.argv[1:])
