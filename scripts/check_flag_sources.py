"""Diagnose flag catalogs and benchmark membership for a snapshot.

Usage: uv run python scripts/check_flag_sources.py data/raw catalog/v20261202
"""

import sys
from pathlib import Path

import pandas as pd

from cbpsurvey.catalog.fetch import load_tables
from cbpsurvey.catalog.sources import get_source

BENCHMARKS = {"KIC 8572936": "Kepler-34", "KIC 9837578": "Kepler-35", "TIC 260128333": "TOI-1338"}


def main(raw: Path, snapshot: Path) -> None:
    names = ["zasche2022_double", "zasche2022_quad", "pesta2023", "ding2024"]
    tables = load_tables(raw, [get_source(n) for n in names])
    for name in ("zasche2022_double", "zasche2022_quad"):
        print(name, tables[name].TIC.head(5).tolist())
    pesta = tables["pesta2023"]
    for column in ("ProbLate", "ProbEarly", "Amp"):
        stats = pd.to_numeric(pesta[column], errors="coerce").describe().round(3)
        print("pesta", column, stats.to_dict())
    catalog = pd.read_csv(snapshot / "eb_catalog.csv.gz", low_memory=False)
    for target, label in BENCHMARKS.items():
        row = catalog[catalog.target == target]
        if row.empty:
            print(label, target, "NOT IN CATALOG")
            continue
        cols = [
            "morphology",
            "period_days",
            "mag",
            "epoch_suspect",
            "flag_contact_candidate",
            "period_check_ijspeert2024",
            "n_catalog_signals",
        ]
        print(label, target, row[cols].iloc[0].to_dict())


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
