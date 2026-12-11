"""Compare replay with published production dispositions on the original archives."""

import argparse
from pathlib import Path

import pandas as pd

from cbpsurvey.search.runner import archive_path
from cbpsurvey.sensitivity.replay import DISPOSITIONS, SurveyPass
from cbpsurvey.sensitivity.thresholds import load_criteria
from cbpsurvey.vetting.novelty import load_references


def compare(root):
    criteria = load_criteria(root / "config/thresholds.yaml")
    refs = load_references(root / "data/raw/novelty")
    catalog = pd.read_csv(root / "catalog/ijspeert2024_v20261207/selected_ijspeert_detached.csv")
    rows = []
    for name in ("ijspeert2024_v20261207", "ijspeert2024_sines"):
        directory = root / "runs" / name
        survey = SurveyPass(directory, criteria, catalog, refs, root / "data/lightcurves")
        expected = pd.concat(
            [
                pd.read_csv(directory / "shortlist" / f"{stage}.csv").assign(stage=stage)
                for stage in DISPOSITIONS
            ]
        )
        for target, group in expected.groupby("target"):
            replay = survey.replay(target, archive_path(directory, target), False)
            actual = replay[replay.stage.isin(DISPOSITIONS)].set_index("event_id")
            original = group.set_index("event_id")
            if set(actual.index) != set(original.index):
                raise ValueError(f"Post-funnel events changed for {name} {target}")
            for event, row in original.iterrows():
                seen = actual.loc[event]
                if seen.stage != row.stage or seen.priority != row.priority:
                    raise ValueError(f"Disposition mismatch for {name} {event}")
                if row.stage == "shortlist" and seen["rank"] != row["rank"]:
                    raise ValueError(f"Rank mismatch for {name} {event}")
                if row.stage == "vetting_rejected" and seen.reason != row.vetting_status:
                    raise ValueError(f"Rejection reason mismatch for {name} {event}")
                rows.append(
                    dict(
                        run=name,
                        target=target,
                        event_id=event,
                        disposition=seen.stage,
                        priority=seen.priority,
                        rank=seen["rank"],
                        reason=seen.reason,
                    )
                )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    compare(Path(".")).to_csv(args.output, index=False)
