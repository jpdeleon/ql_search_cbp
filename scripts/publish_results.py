"""Copy the survey deliverables from gitignored run directories into results/<version>/.

Usage:
    uv run python scripts/publish_results.py <version> <survey run> <injection run> <known run>

Copies the shortlist tables, the known recoveries, the vetting rejections, the
frozen criteria, the criteria grid, the known-planet control windows, the
survey summary and the panels of every shortlisted or tertiary event. Figure
paths in the tables are rewritten to the published copies.
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import pandas as pd

TABLES = (
    "shortlist.csv",
    "known_recoveries.csv",
    "tertiary_candidates.csv",
    "vetting_rejected.csv",
)
FIGURE_TABLES = ("shortlist.csv", "tertiary_candidates.csv", "known_recoveries.csv")


def copy_figures(table: pd.DataFrame, source: Path, out: Path) -> pd.DataFrame:
    """Copy each row's panels next to the tables and point ``figures`` at them."""
    paths = []
    for value in table.figures.fillna(""):
        copied = []
        for name in filter(None, str(value).split(";")):
            src = Path(name)
            relative = src.relative_to(source) if src.is_relative_to(source) else src.name
            dest = out / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest)
            copied.append(str(dest))
        paths.append(";".join(copied))
    return table.assign(figures=paths)


def main(version: str, survey: Path, injections: Path, known: Path) -> None:
    out = Path("results") / version
    out.mkdir(parents=True, exist_ok=True)
    shortlist = survey / "shortlist"
    for name in TABLES:
        table = pd.read_csv(shortlist / name)
        if name in FIGURE_TABLES:
            table = copy_figures(table, shortlist, out)
        table.to_csv(out / name, index=False)
    table = pd.read_csv(out / "shortlist.csv")
    table.to_json(out / "shortlist.json", orient="records", indent=1)
    shutil.copy2(shortlist / "shortlist_summary.json", out / "shortlist_summary.json")
    shutil.copy2(survey / "summary.json", out / "survey_summary.json")
    shutil.copy2(injections / "criteria_grid.json", out / "criteria_grid.json")
    shutil.copy2(known / "known_windows.csv", out / "known_windows.csv")
    shutil.copy2("config/thresholds.yaml", out / "thresholds.yaml")
    manifest = dict(
        version=version,
        survey_run=str(survey),
        injection_run=str(injections),
        known_run=str(known),
        files=sorted(str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()),
    )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    print(f"Published {len(manifest['files'])} files to {out}")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(sys.argv[1], *map(Path, sys.argv[2:]))
