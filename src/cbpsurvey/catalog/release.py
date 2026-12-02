"""Write versioned catalog snapshots and selection products to disk."""

from __future__ import annotations

import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from .build import build_catalog
from .fetch import load_tables
from .select import Selection, apply_cuts, quicklook_rows

CATALOG_FILE = "eb_catalog.csv.gz"


def code_revision() -> str:
    try:
        result = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, check=True
        )
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return result.stdout.strip()


def write_snapshot(raw_dir: Path, out_dir: Path, version: str) -> Path:
    """Build the merged catalog from cached raw tables into ``out_dir/version``."""
    raw_dir, target = Path(raw_dir), Path(out_dir) / version
    manifest = json.loads((raw_dir / "manifest.json").read_text())
    catalog = build_catalog(load_tables(raw_dir))
    target.mkdir(parents=True, exist_ok=True)
    catalog.to_csv(target / CATALOG_FILE, index=False, float_format="%.10g")
    summary = dict(
        version=version,
        built_utc=datetime.now(timezone.utc).isoformat(),
        code_revision=code_revision(),
        rows=len(catalog),
        rows_by_mission=catalog.mission.value_counts().to_dict(),
        provenance_counts={
            column: catalog[column].value_counts().to_dict()
            for column in catalog.columns
            if column.endswith("_source")
        },
        flags={
            column: int(catalog[column].sum())
            for column in catalog.columns
            if column.startswith("flag_")
        },
        period_check_ijspeert2024=catalog.period_check_ijspeert2024.value_counts().to_dict(),
        sources=manifest,
    )
    (target / "snapshot.json").write_text(json.dumps(summary, indent=2, sort_keys=True))
    return target


def write_selection(snapshot_dir: Path, config: Path) -> Path:
    """Apply a selection config to a snapshot and write the Quicklook input."""
    snapshot_dir = Path(snapshot_dir)
    cuts = Selection.from_yaml(config)
    catalog = pd.read_csv(snapshot_dir / CATALOG_FILE, low_memory=False)
    selected, flow = apply_cuts(catalog, cuts)
    output = snapshot_dir / f"selected_{cuts.name}.csv"
    quicklook_rows(selected).to_csv(output, index=False, float_format="%.10g")
    record = dict(
        selection=cuts.name,
        config=Path(config).name,
        config_text=Path(config).read_text(),
        cutflow=flow,
        selected=len(selected),
    )
    (snapshot_dir / f"cutflow_{cuts.name}.json").write_text(json.dumps(record, indent=2))
    return output
