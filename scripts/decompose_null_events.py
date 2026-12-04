"""Split null events that pass the strictest criteria into their null components.

Rebuilds the null light curves of one target exactly as ``replace_nulls`` does
(same random stream, same edge cutoff), searches them, and for every event that
passes the strictest criteria prints the box depth of each null component over
the event window relative to its flanks: the copied slow residual, the
eclipse-shape error and the phase-scrambled fast noise. Also prints how much of
the event window lies inside the binary's eclipse mask.

Usage:
  uv run --extra search python scripts/decompose_null_events.py <run_dir> <target>
"""

import json
import sys
from pathlib import Path

import numpy as np

from cbpsurvey.search.edges import search_with_cutoff
from cbpsurvey.sensitivity import inject
from cbpsurvey.sensitivity.thresholds import Criteria

STRICTEST = Criteria(15.0, 40.0, True)


def box(values: np.ndarray, time: np.ndarray, t0: float, duration: float) -> float:
    """Mean inside the event minus mean of the flanks (one duration on each side)."""
    inside = abs(time - t0) <= duration / 2
    flank = (abs(time - t0) > duration / 2) & (abs(time - t0) <= 1.5 * duration)
    return float(np.nanmean(values[inside]) - np.nanmean(values[flank]))


def components(base, fit, rng):
    """Draw one null as null_flux does, keeping its parts (same random calls)."""
    time = base.time.to_numpy()
    residual = (base.normalized_input - base.binary_model).to_numpy()
    ok = np.isfinite(residual)
    outside = ok & ~base.eclipse_mask.to_numpy()
    slow = inject.slow_component(time, residual, outside)
    shape = inject.eclipse_shape_error(time, residual - slow, fit, ok & ~outside)
    noise = inject.fast_noise(time, np.where(ok, residual - slow, 0.0), outside, rng)
    return dict(slow=slow, shape=shape, noise=noise, real=residual)


def main(run_dir: str, target: str) -> None:
    path = Path(run_dir, "injections", f"{target.replace(' ', '_')}.json")
    record = json.loads(path.read_text())
    cfg = record["config"]
    config = inject.InjectionConfig(
        **{
            **cfg,
            **{k: Path(cfg[k]) for k in ("catalog", "out_dir", "cache_dir")},
            "depths_ppt": tuple(cfg["depths_ppt"]),
            "durations_hours": tuple(cfg["durations_hours"]),
        }
    )
    search = search_with_cutoff(config.edge_cutoff_days)
    prior, frame, sources = inject.load_frame(target, record["mission"], config)
    base = frame.copy()
    fit, _ = search(base, sources, prior)
    time = base.time.to_numpy()
    eclipse = base.eclipse_mask.to_numpy()
    seed = (inject.target_seed(config.seed, target), inject.NULL_STREAM)
    parts_rng = np.random.default_rng(seed)
    search_rng = np.random.default_rng(seed)
    print(f"{target}: binary P = {fit['period_days']:.4f} d, nulls = {config.n_nulls}")
    header = " null  t0            snr    dur_d  depth_ppt  in_eclipse"
    print(header + " | box_ppt: real  slow  shape  noise")
    for k in range(config.n_nulls):
        parts = components(base, fit, parts_rng)
        trial = frame.copy()
        trial["flux"] = inject.null_flux(base, time, fit, search_rng)
        trial["raw_flux"] = trial.flux
        _, events = search(trial, sources, prior)
        for e in events:
            if not STRICTEST.passes(e):
                continue
            t0, dur = e["t0"], e["duration"]
            inside = abs(time - t0) <= dur / 2
            boxes = [box(parts[n], time, t0, dur) * 1e3 for n in ("real", "slow", "shape", "noise")]
            print(
                f" {k:>4}  {t0:.4f}  {e['snr']:6.1f}  {dur:5.2f}  {e['depth'] * 1e3:8.2f}  "
                f"{eclipse[inside].mean():9.2f}  | " + "  ".join(f"{b:6.2f}" for b in boxes)
            )


if __name__ == "__main__":
    main(*sys.argv[1:])
