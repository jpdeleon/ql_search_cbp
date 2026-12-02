"""Apply versioned selection cuts and export Quicklook ``--eb-catalog`` rows."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import yaml

# Columns Quicklook's ``catalog_row`` reads as numeric binary priors.
QUICKLOOK_PRIORS = (
    "period_days",
    "epoch_bjd",
    "secondary_phase",
    "radius_sum_over_a",
    "radius_ratio",
    "mass_ratio",
    "inclination_deg",
    "eccentricity",
    "omega_deg",
    "flux_ratio",
)
IDENTIFIERS = ("target", "mission", "tic", "kic", "ra_deg", "dec_deg", "mag", "morphology")


@dataclass(frozen=True)
class Selection:
    name: str
    mission: str
    morphology_max: float
    period_min_days: float
    period_max_days: float
    mag_max: float
    max_catalog_signals: int = 1
    exclude_flags: tuple[str, ...] = ()
    exclude_period_checks: tuple[str, ...] = ("double", "conflict")
    description: str = ""

    @classmethod
    def from_yaml(cls, path: Path) -> Selection:
        data = yaml.safe_load(Path(path).read_text())
        if not isinstance(data, dict):
            raise ValueError(f"{path}: expected a mapping")
        known = set(cls.__dataclass_fields__)
        unknown = set(data) - known
        if unknown:
            raise ValueError(f"{path}: unknown selection keys {sorted(unknown)}")
        for key in ("exclude_flags", "exclude_period_checks"):
            if key in data:
                data[key] = tuple(data[key])
        return cls(**data)


def apply_cuts(catalog: pd.DataFrame, cuts: Selection) -> tuple[pd.DataFrame, list[dict]]:
    """Return selected rows and an ordered cut-flow (rows remaining after each cut)."""
    steps = [
        ("mission", catalog.mission == cuts.mission),
        ("finite ephemeris", catalog.period_days.notna() & catalog.epoch_bjd.notna()),
        ("epoch not suspect", ~catalog.epoch_suspect.astype(bool)),
        (f"morphology <= {cuts.morphology_max}", catalog.morphology <= cuts.morphology_max),
        (
            f"{cuts.period_min_days} <= period <= {cuts.period_max_days} d",
            catalog.period_days.between(cuts.period_min_days, cuts.period_max_days),
        ),
        (f"magnitude <= {cuts.mag_max}", catalog.mag <= cuts.mag_max),
        (
            f"catalog signals <= {cuts.max_catalog_signals}",
            catalog.n_catalog_signals <= cuts.max_catalog_signals,
        ),
    ]
    for flag in cuts.exclude_flags:
        if flag not in catalog:
            raise KeyError(f"Unknown flag column {flag}")
        steps.append((f"not {flag}", ~catalog[flag].astype(bool)))
    check = catalog.get("period_check_ijspeert2024", pd.Series(None, index=catalog.index))
    steps.append(
        (
            "period agrees with IJspeert 2024 where listed",
            ~check.isin(cuts.exclude_period_checks),
        )
    )
    keep = pd.Series(True, index=catalog.index)
    flow = [dict(cut="input", remaining=int(keep.sum()))]
    for label, mask in steps:
        keep &= mask.fillna(False).astype(bool)
        flow.append(dict(cut=label, remaining=int(keep.sum())))
    return catalog[keep].reset_index(drop=True), flow


def quicklook_rows(selected: pd.DataFrame) -> pd.DataFrame:
    """Columns accepted by ``ql run --circumbinary-search --eb-catalog``.

    Provenance columns travel with the priors so each run records them.
    """
    sources = [f"{c}_source" for c in QUICKLOOK_PRIORS if f"{c}_source" in selected]
    columns = [*IDENTIFIERS, *QUICKLOOK_PRIORS, *sources]
    return selected[[c for c in columns if c in selected]].copy()
