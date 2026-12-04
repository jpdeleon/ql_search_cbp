"""Summarize the injection/null criteria grid and the null events that pass it.

Usage: uv run python scripts/inspect_criteria_grid.py runs/inject_v20261202
"""

import sys
from collections import Counter

from cbpsurvey.sensitivity.thresholds import Criteria, grid, load_results


def main(directory: str) -> None:
    trials, nulls, meta = load_results(directory)
    print(f"targets={meta['targets']} failed={len(meta['failed'])} null_curves={len(nulls)}")
    print(f"trials={len(trials)} sham_matched={int(trials.sham_match.astype(bool).sum())}")
    print("\nsnr  dbic masked  rec_clear rec_edge null_pass")
    for row in grid(trials, nulls):
        print(
            f"{row['snr_min']:>4} {row['delta_bic_min']:>5} {row['require_masked']!s:>6}"
            f"  {row['recovery_clear']:.3f}    {row['recovery_edge']:.3f}   "
            f"{row['null_events_passing']}"
        )
    strict = Criteria(15, 40, True)
    passing = [
        (curve["target"], event)
        for curve in nulls
        for event in curve["events"]
        if strict.passes(event)
    ]
    print(f"\nnull events passing the strictest criteria ({strict}): {len(passing)}")
    print("by target:", Counter(t for t, _ in passing).most_common(10))
    keys = ("t0", "snr", "delta_bic_systematics", "depth", "duration", "binary_phase")
    for target, event in passing[:15]:
        print(target, {k: round(event[k], 4) for k in keys if isinstance(event.get(k), float)})


if __name__ == "__main__":
    main(sys.argv[1])
