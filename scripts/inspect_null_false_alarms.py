"""Compare null false alarms with events in the target's real (control) light curve.

A null event that sits at the time of a real-data event means the dip is
inherited from the real flux (the trend carried into the null), not created
by the simulated noise.

Usage: uv run python scripts/inspect_null_false_alarms.py runs/inject_v20261202
"""

import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

from cbpsurvey.search.lightcurves import cached_lightcurves
from cbpsurvey.sensitivity.thresholds import Criteria, _tag

STRICT = Criteria(15, 40, True)
LOOSE = Criteria(8, 40, True)


def cached_times(target: str, cache: Path) -> np.ndarray:
    """Good-quality cadence times (BJD) of the cached light curves."""
    found = cached_lightcurves(target, "TESS", cache, None)
    times = []
    for path in found[1] if found else []:
        with fits.open(path, memmap=False) as hdus:
            data, head = hdus[1].data, hdus[1].header
            good = (
                (data["QUALITY"] == 0)
                & np.isfinite(data["TIME"])
                & np.isfinite(data["PDCSAP_FLUX"])
            )
            times.append(data["TIME"][good] + head.get("BJDREFI", 2457000) + head.get("BJDREFF", 0))
    return np.sort(np.concatenate(times)) if times else np.array([])


def gap_distance(t0: float, times: np.ndarray, gap_days: float = 0.5) -> float:
    """Days from ``t0`` to the nearest data edge (gap longer than ``gap_days``)."""
    if not len(times):
        return float("nan")
    jumps = np.flatnonzero(np.diff(times) > gap_days)
    edges = np.r_[times[0], times[jumps], times[jumps + 1], times[-1]]
    return float(np.min(np.abs(edges - t0)))


def main(directory: str, cache: str = "data/lightcurves") -> None:
    totals = dict(passing=0, at_control_time=0, recurring_in_nulls=0)
    for path in sorted(Path(directory, "injections").glob("*.json")):
        record = json.loads(path.read_text())
        if record["status"] != "ok":
            continue
        period = record["binary_period_days"]
        control = record.get("sham_events", [])
        control_t0 = np.array([e["t0"] for e in control])
        times = cached_times(record["target"], Path(cache))
        curves = [_tag(events, period) for events in record["null_events"]]
        passing = [(i, e) for i, c in enumerate(curves) for e in c if LOOSE.passes(e)]
        if not passing:
            continue
        print(f"\n{record['target']}  P={period:.3f} d  control events={len(control)}")
        for i, event in passing:
            near = (
                np.abs(control_t0 - event["t0"]) < max(event["duration"], 0.1)
                if len(control_t0)
                else np.array([], bool)
            )
            others = sum(
                any(abs(e["t0"] - event["t0"]) < max(event["duration"], 0.1) for e in c)
                for j, c in enumerate(curves)
                if j != i
            )
            totals["passing"] += 1
            totals["at_control_time"] += bool(near.any())
            totals["recurring_in_nulls"] += others >= 1
            edge = gap_distance(event["t0"], times)
            totals["within_1d_of_edge"] = totals.get("within_1d_of_edge", 0) + (edge < 1.0)
            flag = "STRICT" if STRICT.passes(event) else "loose"
            print(
                f"  null{i} t0={event['t0']:.3f} snr={event['snr']:.1f} "
                f"depth={event['depth'] * 1e3:.2f}ppt dur={event['duration'] * 24:.1f}h "
                f"phase={event['binary_phase']:.3f} {flag} "
                f"control_event_here={bool(near.any())} same_time_in_{others}_other_nulls "
                f"edge_dist={edge:.2f}d"
            )
    print("\nsummary (S/N>=8, dBIC>=40, both reductions):", totals)


if __name__ == "__main__":
    main(*sys.argv[1:])
