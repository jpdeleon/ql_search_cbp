"""Confirm every selected row parses with Quicklook's ``catalog_row``.

Run with an interpreter that has Quicklook installed, e.g.
  ../quicklook/.venv/bin/python scripts/check_quicklook_rows.py \
      catalog/v20261202/selected_tess_detached.csv
"""

import sys

import pandas as pd
from quicklook.circumbinary_io import catalog_row


def main(path: str) -> int:
    targets = pd.read_csv(path, dtype={"target": str}).target
    failures = []
    for target in targets:
        try:
            row = catalog_row(path, target)
        except ValueError as exc:
            failures.append(f"{target}: {exc}")
            continue
        if not {"period_days", "epoch_bjd"} <= set(row):
            failures.append(f"{target}: missing ephemeris")
    print(f"{len(targets) - len(failures)}/{len(targets)} rows parsed")
    for failure in failures[:20]:
        print("  ", failure)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
