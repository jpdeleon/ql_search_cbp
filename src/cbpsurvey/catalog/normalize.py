"""Convert each input catalog to the survey's standard column names and units.

All epochs are returned as full BJD in the TDB scale. Every function is pure:
it takes the raw string table and returns a new numeric DataFrame.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

TESS_BJD_OFFSET = 2457000.0
KEPLER_MJD_OFFSET = 2400000.0
# Kepler BJD0 values below this (BJD - 2400000) are outside the mission baseline.
KEPLER_MIN_EPOCH = 54900.0
# A primary position this far from phase zero means BJD0 may not mark the primary.
EPOCH_PHASE_TOLERANCE = 0.02
# Secondary phases this close to the primary are unusable as a prior.
MIN_SECONDARY_SEPARATION = 0.02


def _num(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def _int(series: pd.Series) -> pd.Series:
    return _num(series).astype("Int64")


def _wrap(phase: pd.Series) -> pd.Series:
    """Map phase differences to [-0.5, 0.5)."""
    return (phase + 0.5) % 1 - 0.5


def secondary_phase(prim: pd.Series, sec: pd.Series) -> pd.Series:
    phase = (sec - prim) % 1
    unusable = _wrap(phase).abs() < MIN_SECONDARY_SEPARATION
    return phase.mask(unusable)


def prsa2022(raw: pd.DataFrame) -> pd.DataFrame:
    """Prša et al. (2022) TESS EB catalog from the MAST HLSP CSV.

    ``bjd0`` is in BTJD (BJD - 2457000, TDB). Eclipse positions are in phase;
    the two-Gaussian (2g) model is preferred over the polyfit (pf) model.
    """
    tic = _int(raw.tess_id)
    signal = _int(raw.signal_id)
    out = pd.DataFrame(
        {
            "target": "TIC " + tic.astype(str),
            "mission": "TESS",
            "tic": tic,
            "kic": pd.array([pd.NA] * len(raw), dtype="Int64"),
            "signal_id": signal,
            "ra_deg": _num(raw.ra),
            "dec_deg": _num(raw.dec),
            "mag": _num(raw.Tmag),
            "mag_band": "TESS",
            "morphology": _num(raw.morph_coeff),
            "period_days": _num(raw.period),
            "period_err_days": _num(raw.period_uncert),
            "epoch_bjd": _num(raw.bjd0) + TESS_BJD_OFFSET,
            "epoch_err_days": _num(raw.bjd0_uncert),
            "segments": raw.sectors.fillna("").astype(str),
        }
    )
    sec = {}
    for model in ("2g", "pf"):
        sec[model] = secondary_phase(_num(raw[f"prim_pos_{model}"]), _num(raw[f"sec_pos_{model}"]))
    use_2g = sec["2g"].notna()
    out["secondary_phase"] = sec["2g"].where(use_2g, sec["pf"])
    model = np.where(use_2g, "2g", "pf")
    for kind in ("depth", "width"):
        for which, label in (("prim", "primary"), ("sec", "secondary")):
            values = {m: _num(raw[f"{which}_{kind}_{m}"]) for m in ("2g", "pf")}
            name = f"{label}_{kind}" if kind == "depth" else f"{label}_width_phase"
            out[name] = values["2g"].where(model == "2g", values["pf"])
    has_sec = out.secondary_phase.notna()
    out["secondary_phase_source"] = np.where(has_sec, "prsa2022_" + model, None)
    offset = _wrap(_num(raw.prim_pos_pf))
    out["epoch_phase_offset"] = offset
    out["epoch_suspect"] = offset.abs() > EPOCH_PHASE_TOLERANCE
    out["base_source"] = "prsa2022"
    return out


def kirk2016(raw: pd.DataFrame) -> pd.DataFrame:
    """Kirk et al. (2016) Kepler EB catalog; ``BJD0`` is BJD - 2400000."""
    kic = _int(raw.KIC)
    epoch = _num(raw.BJD0)
    out = pd.DataFrame(
        {
            "target": "KIC " + kic.astype(str),
            "mission": "Kepler",
            "tic": pd.array([pd.NA] * len(raw), dtype="Int64"),
            "kic": kic,
            "signal_id": pd.array([1] * len(raw), dtype="Int64"),
            "ra_deg": _num(raw._RAJ2000),
            "dec_deg": _num(raw._DEJ2000),
            "mag": _num(raw.Kpmag),
            "mag_band": "Kepler",
            "morphology": _num(raw.Morph),
            "period_days": _num(raw.Per),
            "period_err_days": _num(raw.e_Per),
            "epoch_bjd": epoch + KEPLER_MJD_OFFSET,
            "epoch_err_days": _num(raw.e_BJD0),
            "segments": np.where(raw.SC.str.lower() == "true", "SC,LC", "LC"),
        }
    )
    for name in (
        "secondary_phase",
        "primary_depth",
        "primary_width_phase",
        "secondary_depth",
        "secondary_width_phase",
        "epoch_phase_offset",
    ):
        out[name] = np.nan
    out["secondary_phase_source"] = None
    out["epoch_suspect"] = ~(epoch >= KEPLER_MIN_EPOCH)
    out["base_source"] = "kirk2016"
    return out


def ijspeert2024(raw: pd.DataFrame) -> pd.DataFrame:
    """Independent TESS period/epoch from the first SPOC or QLP year available.

    ``PerXXX`` may be half the orbital period for near-equal eclipses, so
    these values only feed the alias check, never the adopted ephemeris.
    """
    period = pd.Series(np.nan, index=raw.index)
    epoch = pd.Series(np.nan, index=raw.index)
    for pipeline in ("SPOC", "QLP"):
        for year in (1, 2, 3, 4):
            p = _num(raw.get(f"Per{pipeline}y{year}", pd.Series(index=raw.index)))
            t = _num(raw.get(f"t0{pipeline}y{year}", pd.Series(index=raw.index)))
            fill = period.isna() & p.notna()
            period = period.where(~fill, p)
            epoch = epoch.where(~fill, t + TESS_BJD_OFFSET)
    return pd.DataFrame({"tic": _int(raw.TIC), "period_days": period, "epoch_bjd": epoch})


def justesen2021(table2: pd.DataFrame, table3: pd.DataFrame) -> pd.DataFrame:
    """Justesen & Albrecht (2021) orbital fits, one row per TIC.

    Table 3 ``ecosw``/``esinw`` are kept in the catalog's own convention and
    also converted to ``eccentricity`` and ``omega_deg``.
    """
    t3 = pd.DataFrame(
        {
            "tic": _int(table3.TIC),
            "period_days": _num(table3.Per),
            "ecosw": _num(table3.ecosw),
            "esinw": _num(table3.esinw),
            "inclination_deg": _num(table3.inc),
            "radius_ratio": _num(table3.rp),
            "a_over_r1": _num(table3["a/R1"]),
            "flux_ratio": _num(table3.fp),
        }
    )
    t3["eccentricity"] = np.hypot(t3.ecosw, t3.esinw)
    t3["omega_deg"] = np.degrees(np.arctan2(t3.esinw, t3.ecosw)) % 360
    t3["radius_sum_over_a"] = (1 + t3.radius_ratio) / t3.a_over_r1
    t2 = pd.DataFrame(
        {
            "tic": _int(table2.TIC),
            "period_t2": _num(table2.Per),
            "t1": _num(table2.t1),
            "t2": _num(table2.t2),
        }
    )
    t2["secondary_phase"] = ((t2.t2 - t2.t1) / t2.period_t2) % 1
    out = t3.drop(columns="a_over_r1").merge(
        t2[["tic", "period_t2", "secondary_phase"]], on="tic", how="outer"
    )
    out["period_days"] = out.period_days.fillna(out.period_t2)
    return out.drop(columns="period_t2").drop_duplicates("tic")


def graczyk2019(raw: pd.DataFrame) -> pd.DataFrame:
    """Graczyk et al. (2019) detached binaries; ``w`` is in radians."""
    r1, r2 = _num(raw.r1), _num(raw.r2)
    return pd.DataFrame(
        {
            "name": raw.Name,
            "ra_deg": _num(raw._RAJ2000),
            "dec_deg": _num(raw._DEJ2000),
            "period_days": _num(raw.Per),
            "eccentricity": _num(raw.e),
            "eccentricity_err": _num(raw.e_e),
            "omega_deg": np.degrees(_num(raw.w)) % 360,
            "omega_deg_err": np.degrees(_num(raw.e_w)),
            "inclination_deg": _num(raw.i),
            "inclination_deg_err": _num(raw.e_i),
            "radius_sum_over_a": r1 + r2,
            "radius_ratio": r2 / r1,
            "mass_ratio": _num(raw.q),
            "flux_ratio_v": _num(raw.L21V),
        }
    )


def southworth2015(raw: pd.DataFrame) -> pd.DataFrame:
    """DEBCat: mass ratio from log masses, with propagated uncertainty."""
    log_m1, log_m2 = _num(raw.logM1), _num(raw.logM2)
    q = 10 ** (log_m2 - log_m1)
    err = q * np.log(10) * np.hypot(_num(raw.e_logM1), _num(raw.e_logM2))
    return pd.DataFrame(
        {
            "name": raw.Name,
            "ra_deg": _num(raw._RAJ2000),
            "dec_deg": _num(raw._DEJ2000),
            "period_days": _num(raw.Per),
            "mass_ratio": q,
            "mass_ratio_err": err,
        }
    )


# Pesta & Pejcha list every Kepler EB with a probability of being a contact binary.
CONTACT_PROBABILITY_MIN = 0.5


def tic_set(raw: pd.DataFrame, column: str = "TIC") -> set[int]:
    """Integer identifiers from a column that may carry a ``TIC``/``KIC`` prefix."""
    digits = raw[column].astype("string").str.extract(r"(\d+)", expand=False)
    return set(_int(digits).dropna().astype(int))


def pesta2023_contact(raw: pd.DataFrame) -> set[int]:
    probability = np.fmax(_num(raw.ProbLate), _num(raw.ProbEarly))
    return tic_set(raw[probability >= CONTACT_PROBABILITY_MIN], "KIC/EPIC")
