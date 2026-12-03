"""Re-evaluate the criteria grid with a data-edge veto, from stored injection results.

Distances to the nearest data edge (gap > 0.5 d, or the start/end of the data)
are computed from the cached light curves used by each injection record. No
new Quicklook runs are needed.

Usage: uv run python scripts/evaluate_edge_veto.py runs/inject_v20261202
"""

import json
import sys
from pathlib import Path

import numpy as np

from cbpsurvey.sensitivity.thresholds import SNR_GRID, Criteria, load_results

sys.path.insert(0, str(Path(__file__).parent))
from inspect_null_false_alarms import cached_times, gap_distance  # noqa: E402

EDGE_VETO_DAYS = (0.0, 0.1, 0.25, 0.5, 1.0)


def times_by_target(directory: str, cache: Path) -> dict[str, np.ndarray]:
    out = {}
    for path in sorted(Path(directory, "injections").glob("*.json")):
        record = json.loads(path.read_text())
        if record["status"] == "ok":
            segments = record.get("segments")
            times = cached_times(record["target"], cache)
            out[record["target"]] = (times, segments)
    return out


def main(directory: str, cache: str = "data/lightcurves") -> None:
    trials, nulls, meta = load_results(directory)
    times = {t: v[0] for t, v in times_by_target(directory, Path(cache)).items()}
    eligible = trials[~trials.sham_match.astype(bool)].copy()
    clear = ~eligible.edge.astype(bool)
    print(f"null model: {meta['null_model']}; null curves: {len(nulls)}; trials: {len(eligible)}")
    all_times = [t for t in times.values() if len(t)]
    for veto in EDGE_VETO_DAYS[1:]:
        lost = np.mean([np.mean([gap_distance(x, t) < veto for x in t[::30]]) for t in all_times])
        print(f"data within {veto} d of an edge (vetoed): {lost:.1%}")
    print("snr  dbic  veto_d  rec_clear  null_pass  null_per_curve")
    for snr in SNR_GRID:
        for dbic in (20.0, 40.0):
            criteria = Criteria(snr, dbic, True)
            for veto in EDGE_VETO_DAYS:

                def passes(event, target, criteria=criteria, veto=veto):
                    edge = gap_distance(event["t0"], times[target])
                    return criteria.passes(event) and edge >= veto

                recovered = [
                    any(passes(e, row.target) for e in row.matched) for row in eligible.itertuples()
                ]
                rec = float(np.mean(np.array(recovered)[clear.to_numpy()]))
                null_pass = sum(passes(e, c["target"]) for c in nulls for e in c["events"])
                print(
                    f"{snr:>4} {dbic:>5} {veto:>6}  {rec:9.3f}  {null_pass:9d}  "
                    f"{null_pass / len(nulls):.3f}"
                )


if __name__ == "__main__":
    main(*sys.argv[1:])
