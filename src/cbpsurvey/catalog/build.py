"""Merge the normalized catalogs into one versioned EB target table."""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord

from . import normalize

log = logging.getLogger(__name__)

# Fractional tolerance when comparing two catalog periods.
PERIOD_TOLERANCE = 1e-3
# Kepler and TESS input catalog positions of the same star (arcsec).
CROSS_MISSION_RADIUS = 4.0
# Bright literature binaries may lack proper-motion-corrected positions (arcsec).
LITERATURE_RADIUS = 15.0

ENRICHED = (
    "secondary_phase",
    "eccentricity",
    "omega_deg",
    "ecosw",
    "esinw",
    "inclination_deg",
    "radius_sum_over_a",
    "radius_ratio",
    "flux_ratio",
    "flux_ratio_v",
    "mass_ratio",
)
UNCERTAINTIES = ("eccentricity_err", "omega_deg_err", "inclination_deg_err", "mass_ratio_err")


def period_relation(p1: float, p2: float, tol: float = PERIOD_TOLERANCE) -> str | None:
    """Classify ``p2`` relative to ``p1`` as match, half, double or conflict."""
    if not (np.isfinite(p1) and np.isfinite(p2)) or p1 <= 0 or p2 <= 0:
        return None
    for label, factor in (("match", 1.0), ("half", 0.5), ("double", 2.0)):
        if abs(p2 / (p1 * factor) - 1) < tol:
            return label
    return "conflict"


def deduplicate(base: pd.DataFrame) -> pd.DataFrame:
    """Keep one row per target, counting extra catalog signals explicitly."""
    counts = base.groupby("target").target.transform("size")
    ordered = base.assign(n_catalog_signals=counts).sort_values(["target", "signal_id"])
    return ordered.drop_duplicates("target", keep="first").reset_index(drop=True)


def _sky_match(
    left: pd.DataFrame, right: pd.DataFrame, radius_arcsec: float
) -> tuple[np.ndarray, np.ndarray]:
    """Return index pairs (into ``left``, ``right``) of nearest matches within radius."""
    lgood = left.ra_deg.notna() & left.dec_deg.notna()
    rgood = right.ra_deg.notna() & right.dec_deg.notna()
    if not lgood.any() or not rgood.any():
        return np.array([], int), np.array([], int)
    lpos = np.flatnonzero(lgood.to_numpy())
    rpos = np.flatnonzero(rgood.to_numpy())
    lc = SkyCoord(left.ra_deg.to_numpy()[lpos] * u.deg, left.dec_deg.to_numpy()[lpos] * u.deg)
    rc = SkyCoord(right.ra_deg.to_numpy()[rpos] * u.deg, right.dec_deg.to_numpy()[rpos] * u.deg)
    idx, sep, _ = lc.match_to_catalog_sky(rc)
    close = sep.arcsec < radius_arcsec
    return lpos[close], rpos[idx[close]]


def link_missions(catalog: pd.DataFrame) -> pd.DataFrame:
    """Cross-identify Kepler and TESS rows for the same binary."""
    out = catalog.copy()
    out["cross_mission_target"] = None
    tess = out.index[out.mission == "TESS"]
    kepler = out.index[out.mission == "Kepler"]
    li, ri = _sky_match(out.loc[tess], out.loc[kepler], CROSS_MISSION_RADIUS)
    for t_row, k_row in zip(tess[li], kepler[ri], strict=True):
        relation = period_relation(out.at[k_row, "period_days"], out.at[t_row, "period_days"])
        if relation not in ("match", "half", "double"):
            continue
        out.at[t_row, "kic"] = out.at[k_row, "kic"]
        out.at[k_row, "tic"] = out.at[t_row, "tic"]
        out.at[t_row, "cross_mission_target"] = out.at[k_row, "target"]
        out.at[k_row, "cross_mission_target"] = out.at[t_row, "target"]
    return out


def adopt(
    catalog: pd.DataFrame,
    values: pd.DataFrame,
    source: str,
    rows: np.ndarray,
    positions: np.ndarray,
) -> pd.DataFrame:
    """Fill missing parameters for ``rows`` from ``values`` rows ``positions``.

    Values are only taken when the two periods agree, and already-set
    parameters keep their earlier (higher-priority) source.
    """
    out = catalog.copy()
    columns = [c for c in (*ENRICHED, *UNCERTAINTIES) if c in values.columns]
    for row, pos in zip(rows, positions, strict=True):
        relation = period_relation(out.at[row, "period_days"], values.period_days.iloc[pos])
        if relation != "match":
            if relation is not None:
                out.at[row, "flags_period_conflict"] = _append(
                    out.at[row, "flags_period_conflict"], source
                )
            continue
        for column in columns:
            value = values[column].iloc[pos]
            if pd.isna(value) or pd.notna(out.at[row, column]):
                continue
            out.at[row, column] = value
            if column in ENRICHED:
                out.at[row, f"{column}_source"] = source
    return out


def _append(existing: object, item: str) -> str:
    if existing is None or (isinstance(existing, float) and np.isnan(existing)) or existing == "":
        return item
    return f"{existing};{item}"


def enrich_by_tic(catalog: pd.DataFrame, values: pd.DataFrame, source: str) -> pd.DataFrame:
    lookup = {tic: i for i, tic in enumerate(values.tic) if pd.notna(tic)}
    pairs = [
        (row, lookup[tic]) for row, tic in catalog.tic.items() if pd.notna(tic) and tic in lookup
    ]
    if not pairs:
        return catalog
    rows, positions = map(np.array, zip(*pairs, strict=True))
    return adopt(catalog, values, source, rows, positions)


def enrich_by_position(catalog: pd.DataFrame, values: pd.DataFrame, source: str) -> pd.DataFrame:
    rows, positions = _sky_match(catalog, values, LITERATURE_RADIUS)
    return adopt(catalog, values, source, catalog.index[rows].to_numpy(), positions)


def alias_check(catalog: pd.DataFrame, reference: pd.DataFrame) -> pd.Series:
    """Compare adopted periods with an independent catalog by TIC."""
    lookup = reference.dropna(subset=["tic"]).drop_duplicates("tic").set_index("tic").period_days
    relation = [
        period_relation(p, lookup.get(tic, np.nan)) if pd.notna(tic) else None
        for tic, p in zip(catalog.tic, catalog.period_days, strict=True)
    ]
    return pd.Series(relation, index=catalog.index, dtype=object)


def build_catalog(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Return the merged catalog with provenance and quality flags."""
    base = pd.concat(
        [normalize.prsa2022(tables["prsa2022"]), normalize.kirk2016(tables["kirk2016"])],
        ignore_index=True,
    )
    catalog = link_missions(deduplicate(base))
    for column in ENRICHED:
        if column not in catalog:
            catalog[column] = np.nan
        source = f"{column}_source"
        if source not in catalog:
            catalog[source] = None
    for column in UNCERTAINTIES:
        catalog[column] = np.nan
    catalog["flags_period_conflict"] = None

    graczyk = normalize.graczyk2019(tables["graczyk2019"])
    debcat = normalize.southworth2015(tables["southworth2015"])
    justesen = normalize.justesen2021(tables["justesen2021_t2"], tables["justesen2021_t3"])
    catalog = enrich_by_position(catalog, graczyk, "graczyk2019")
    catalog = enrich_by_tic(catalog, justesen, "justesen2021")
    catalog = enrich_by_position(catalog, debcat, "southworth2015")

    ijspeert = normalize.ijspeert2024(tables["ijspeert2024"])
    catalog["period_check_ijspeert2024"] = alias_check(catalog, ijspeert)
    multiple = normalize.tic_set(tables["zasche2022_double"]) | normalize.tic_set(
        tables["zasche2022_quad"]
    )
    contact_tic = normalize.tic_set(tables["ding2024"])
    contact_kic = normalize.pesta2023_contact(tables["pesta2023"])
    catalog["flag_multiply_eclipsing"] = catalog.tic.isin(multiple).fillna(False).astype(bool)
    catalog["flag_contact_candidate"] = (
        catalog.tic.isin(contact_tic).fillna(False) | catalog.kic.isin(contact_kic).fillna(False)
    ).astype(bool)
    catalog["flag_shi2022_ea"] = (
        catalog.tic.isin(normalize.tic_set(tables["shi2022"])).fillna(False).astype(bool)
    )
    catalog["period_days_source"] = catalog.base_source
    catalog["epoch_bjd_source"] = catalog.base_source
    catalog["time_system"] = "BJD_TDB"
    return catalog.sort_values(["mission", "target"]).reset_index(drop=True)
