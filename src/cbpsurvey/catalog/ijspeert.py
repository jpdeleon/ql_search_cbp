"""TESS OBAF eclipsing binaries of IJspeert et al. (2024) as a circumbinary search sample.

The VizieR table (``J/A+A/691/A242/obaf-eb1``) lists 69,057 OBAF stars with
eclipses found by ECLIPSR in at least one TESS dataset (SPOC or QLP, years
1-4). Each dataset has its own period, primary-eclipse time and a binary
score (1 = eclipses found). A period may be half the orbital period when the
two eclipses look the same.

Single-sector catalog periods let the binary fit settle on an alias, which
leaves the binary's own eclipses in the residuals. Here a period is adopted
only when independent datasets agree, and it is refined over the full
baseline between their eclipse times when the cycle count is unambiguous.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd
import yaml

from .normalize import TESS_BJD_OFFSET
from .release import code_revision
from .select import quicklook_rows

SOURCE = "ijspeert2024"
DATASETS = tuple(f"{pipeline}y{year}" for pipeline in ("SPOC", "QLP") for year in (1, 2, 3, 4))
# Datasets agree when their periods are within this fraction of the median.
PERIOD_AGREEMENT = 1e-3
# A baseline cycle count is trusted when the epoch difference is within this
# fraction of a cycle of an integer (a half-cycle offset means the two years
# labelled different eclipses as primary).
CYCLE_TOLERANCE = 0.05
# Refine only over at least this span: SPOC and QLP of one year analyse the
# same photometry, so their agreement is not an independent check.
MIN_BASELINE_DAYS = 180.0
CATALOG_FILE = "eb_catalog_ijspeert2024.csv.gz"
EXTRA_COLUMNS = (
    "n_period_agree",
    "period_rule",
    "baseline_days",
    "eclipsr_score",
    "sine_like",
    "wide",
    "base_source",
)


class Ephemeris(NamedTuple):
    period_days: float
    epoch_bjd: float
    n_agree: int
    period_rule: str
    baseline_days: float


def _num(value: object) -> float:
    number = pd.to_numeric(value, errors="coerce")
    return float(number) if pd.notna(number) else np.nan


def consensus_ephemeris(row: pd.Series) -> Ephemeris:
    """Period and epoch agreed by the row's datasets with eclipses found.

    ``period_rule`` is ``baseline`` (refined between the earliest and latest
    agreeing eclipse times), ``median`` (agreeing periods, ambiguous cycle
    count), ``single`` (one dataset) or ``none``.
    """
    entries = []
    for key in DATASETS:
        period, t0 = _num(row.get(f"Per{key}")), _num(row.get(f"t0{key}"))
        if _num(row.get(f"score{key}")) == 1 and period > 0 and np.isfinite(t0):
            entries.append((period, t0 + TESS_BJD_OFFSET))
    if not entries:
        return Ephemeris(np.nan, np.nan, 0, "none", 0.0)
    periods = np.array([p for p, _ in entries])
    median = float(np.median(periods))
    agree = [(p, t) for p, t in entries if abs(p / median - 1) < PERIOD_AGREEMENT]
    if len(entries) == 1:
        return Ephemeris(median, entries[0][1], 1, "single", 0.0)
    if len(agree) < 2:
        return Ephemeris(median, entries[0][1], len(agree), "median", 0.0)
    times = sorted(t for _, t in agree)
    span = times[-1] - times[0]
    cycles = span / median
    whole = round(cycles)
    if span >= MIN_BASELINE_DAYS and abs(cycles - whole) < CYCLE_TOLERANCE:
        refined = span / whole
        if abs(refined / median - 1) < PERIOD_AGREEMENT:
            return Ephemeris(refined, times[0], len(agree), "baseline", span)
    return Ephemeris(median, times[0], len(agree), "median", span)


def build_catalog(raw: pd.DataFrame, multiple: set[int], contact: set[int]) -> pd.DataFrame:
    """One survey row per star, in the main catalog's column conventions."""
    ephemerides = [consensus_ephemeris(row) for _, row in raw.iterrows()]
    tic = pd.to_numeric(raw.TIC, errors="coerce").astype("Int64")
    catalog = pd.DataFrame(
        {
            "target": "TIC " + tic.astype(str),
            "mission": "TESS",
            "tic": tic,
            "ra_deg": pd.to_numeric(raw.RAJ2000, errors="coerce"),
            "dec_deg": pd.to_numeric(raw.DEJ2000, errors="coerce"),
            "mag": pd.to_numeric(raw.Tmag, errors="coerce"),
            "mag_band": "TESS",
            "period_days": [e.period_days for e in ephemerides],
            "epoch_bjd": [e.epoch_bjd for e in ephemerides],
            "n_period_agree": [e.n_agree for e in ephemerides],
            "period_rule": [e.period_rule for e in ephemerides],
            "baseline_days": [e.baseline_days for e in ephemerides],
            "eclipsr_score": pd.to_numeric(raw.score, errors="coerce"),
            "sine_like": pd.to_numeric(raw.slike, errors="coerce").fillna(0),
            "wide": pd.to_numeric(raw.wide, errors="coerce").fillna(0),
        }
    )
    catalog["flag_multiply_eclipsing"] = catalog.tic.isin(multiple).fillna(False).astype(bool)
    catalog["flag_contact_candidate"] = catalog.tic.isin(contact).fillna(False).astype(bool)
    for column in ("period_days_source", "epoch_bjd_source", "base_source"):
        catalog[column] = SOURCE
    catalog["time_system"] = "BJD_TDB"
    return catalog.dropna(subset=["tic"]).reset_index(drop=True)


@dataclass(frozen=True)
class Selection:
    name: str
    min_agreeing_datasets: int
    period_min_days: float
    period_max_days: float
    mag_max: float
    exclude_flags: tuple[str, ...] = ()
    require_baseline_period: bool = False
    description: str = ""

    @classmethod
    def from_yaml(cls, path: Path) -> Selection:
        data = yaml.safe_load(Path(path).read_text())
        if not isinstance(data, dict):
            raise ValueError(f"{path}: expected a mapping")
        unknown = set(data) - set(cls.__dataclass_fields__)
        if unknown:
            raise ValueError(f"{path}: unknown selection keys {sorted(unknown)}")
        if "exclude_flags" in data:
            data["exclude_flags"] = tuple(data["exclude_flags"])
        return cls(**data)


def select(
    catalog: pd.DataFrame, cuts: Selection, surveyed: set[int]
) -> tuple[pd.DataFrame, list[dict]]:
    """Selected rows and the ordered cut-flow (rows remaining after each cut)."""
    steps = [
        ("finite ephemeris", catalog.period_days.notna() & catalog.epoch_bjd.notna()),
        (
            f"{cuts.min_agreeing_datasets}+ datasets agree on the period",
            catalog.n_period_agree >= cuts.min_agreeing_datasets,
        ),
    ]
    if cuts.require_baseline_period:
        steps.append(
            ("period refined over a multi-year baseline", catalog.period_rule == "baseline")
        )
    steps += [
        ("not sine-like in any dataset", catalog.sine_like == 0),
        ("no wide eclipses in any dataset", catalog.wide == 0),
        (
            f"{cuts.period_min_days} <= period <= {cuts.period_max_days} d",
            catalog.period_days.between(cuts.period_min_days, cuts.period_max_days),
        ),
        (f"magnitude <= {cuts.mag_max}", catalog.mag <= cuts.mag_max),
    ]
    for flag in cuts.exclude_flags:
        if flag not in catalog:
            raise KeyError(f"Unknown flag column {flag}")
        steps.append((f"not {flag}", ~catalog[flag].astype(bool)))
    steps.append(("not already searched", ~catalog.tic.isin(surveyed).fillna(False)))
    keep = pd.Series(True, index=catalog.index)
    flow = [dict(cut="input", remaining=int(keep.sum()))]
    for label, mask in steps:
        keep &= mask.fillna(False).astype(bool)
        flow.append(dict(cut=label, remaining=int(keep.sum())))
    return catalog[keep].reset_index(drop=True), flow


def surveyed_tics(paths: list[Path]) -> set[int]:
    """TICs already searched in earlier selections."""
    tics: set[int] = set()
    for path in paths:
        values = pd.read_csv(path, usecols=["tic"]).tic.dropna()
        tics |= set(values.astype(int))
    return tics


def write_selection(
    raw: pd.DataFrame,
    config: Path,
    out_dir: Path,
    multiple: set[int],
    contact: set[int],
    surveyed_catalogs: list[Path],
    sources: dict,
) -> Path:
    """Write the catalog, the selected Quicklook rows, the cut-flow and a snapshot."""
    out_dir = Path(out_dir)
    cuts = Selection.from_yaml(config)
    catalog = build_catalog(raw, multiple, contact)
    selected, flow = select(catalog, cuts, surveyed_tics(surveyed_catalogs))
    out_dir.mkdir(parents=True, exist_ok=True)
    catalog.to_csv(out_dir / CATALOG_FILE, index=False, float_format="%.10g")
    rows = quicklook_rows(selected)
    rows = rows.join(selected[[c for c in EXTRA_COLUMNS if c in selected]])
    output = out_dir / f"selected_{cuts.name}.csv"
    rows.to_csv(output, index=False, float_format="%.10g")
    record = dict(
        selection=cuts.name,
        config=Path(config).name,
        config_text=Path(config).read_text(),
        surveyed_catalogs=[str(p) for p in surveyed_catalogs],
        cutflow=flow,
        selected=len(selected),
    )
    (out_dir / f"cutflow_{cuts.name}.json").write_text(json.dumps(record, indent=2))
    snapshot = dict(
        built_utc=datetime.now(timezone.utc).isoformat(),
        code_revision=code_revision(),
        rows=len(catalog),
        period_rule={str(k): int(v) for k, v in catalog.period_rule.value_counts().items()},
        n_period_agree={
            int(k): int(v) for k, v in catalog.n_period_agree.value_counts().sort_index().items()
        },
        flags={c: int(catalog[c].sum()) for c in catalog.columns if c.startswith("flag_")},
        sources=sources,
    )
    (out_dir / "snapshot.json").write_text(
        json.dumps(snapshot, indent=2, sort_keys=True, default=str)
    )
    return output
