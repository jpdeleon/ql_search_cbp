"""Novelty checks: host aliases and event epochs against published systems (step 5).

Every check records its source and the retrieval time of the reference table.
"""

from __future__ import annotations

import json
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd

from ..catalog.fetch import fetch_all, http_get, load_tables
from ..catalog.sources import Source

ARCHIVE_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query="
CBP_QUERY = (
    "select pl_name,hostname,tic_id,ra,dec,pl_orbper,pl_tranmid,disc_facility "
    "from pscomppars where cb_flag=1"
)
NOVELTY_SOURCES = (
    Source(
        "nasa_cbp",
        "url",
        ARCHIVE_TAP + quote(CBP_QUERY),
        "NASA Exoplanet Archive pscomppars, cb_flag=1",
        "confirmed circumbinary planets and hosts",
    ),
    Source(
        "exofop_toi",
        "url",
        "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv",
        "ExoFOP-TESS TOI list",
        "TESS objects of interest with ephemerides",
    ),
    Source(
        "exofop_ctoi",
        "url",
        "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv",
        "ExoFOP-TESS community TOI list",
        "community objects of interest with ephemerides",
    ),
)
PRIOR_EVENTS = Path(__file__).resolve().parents[3] / "references" / "prior_survey_events.csv"
# Position match for hosts listed without a TIC (arcsec).
HOST_RADIUS_ARCSEC = 5.0
# Extra slack when comparing an event with a published ephemeris (days).
EPHEMERIS_SLACK_DAYS = 0.1


def fetch_references(directory: Path, refresh: bool = False, get=http_get) -> dict:
    return fetch_all(directory, NOVELTY_SOURCES, get=get, refresh=refresh)


def _tic(values: pd.Series) -> pd.Series:
    digits = values.astype("string").str.extract(r"(\d+)", expand=False)
    return pd.to_numeric(digits, errors="coerce").astype("Int64")


def _num(values: pd.Series) -> pd.Series:
    return pd.to_numeric(values, errors="coerce")


def load_references(directory: Path) -> dict[str, pd.DataFrame | dict]:
    tables = load_tables(directory, NOVELTY_SOURCES)
    manifest = json.loads((Path(directory) / "manifest.json").read_text())
    cbp = tables["nasa_cbp"]
    toi = tables["exofop_toi"]
    ctoi = tables["exofop_ctoi"]
    return dict(
        cbp=pd.DataFrame(
            dict(
                name=cbp.pl_name,
                host=cbp.hostname,
                tic=_tic(cbp.tic_id),
                ra=_num(cbp.ra),
                dec=_num(cbp.dec),
            )
        ),
        ephemerides=pd.concat(
            [
                pd.DataFrame(
                    dict(
                        label="TOI " + toi.TOI.astype(str),
                        tic=_tic(toi["TIC ID"]),
                        epoch=_num(toi["Epoch (BJD)"]),
                        period=_num(toi["Period (days)"]),
                        duration_hours=_num(toi["Duration (hours)"]),
                        disposition=toi["TFOPWG Disposition"].fillna(toi["TESS Disposition"]),
                    )
                ),
                pd.DataFrame(
                    dict(
                        label="CTOI " + ctoi.CTOI.astype(str),
                        tic=_tic(ctoi["TIC ID"]),
                        epoch=_num(ctoi["Transit Epoch (BJD)"]),
                        period=_num(ctoi["Period (days)"]),
                        duration_hours=_num(ctoi["Duration (hrs)"]),
                        disposition=ctoi["User Disposition"],
                    )
                ),
            ],
            ignore_index=True,
        ),
        prior=pd.read_csv(PRIOR_EVENTS).assign(tic=lambda f: _tic(f.target)),
        manifest=manifest,
    )


def on_ephemeris(t0: float, epoch: float, period: float, window_days: float) -> bool:
    """True when ``t0`` lies within ``window_days`` of a predicted transit."""
    if not np.isfinite(epoch):
        return False
    if not np.isfinite(period) or period <= 0:
        return abs(t0 - epoch) <= window_days
    phase = (t0 - epoch) / period
    return bool(abs(phase - np.rint(phase)) * period <= window_days)


def classify_event(event: dict, host: dict, refs: dict) -> dict:
    """Novelty status and notes for one event on one host."""
    tic = host.get("tic")
    notes, status = [], "new"
    cbp = refs["cbp"]
    near = (
        np.hypot(
            (cbp.ra - host.get("ra_deg", np.nan)) * np.cos(np.radians(host.get("dec_deg", 0.0))),
            cbp.dec - host.get("dec_deg", np.nan),
        )
        * 3600
        < HOST_RADIUS_ARCSEC
    )
    known_host = cbp[(cbp.tic == tic) | near] if pd.notna(tic) else cbp[near]
    if len(known_host):
        status = "known_cbp_host"
        notes.append("confirmed CBP host: " + ", ".join(known_host.name.astype(str)))
    eph = refs["ephemerides"]
    for row in eph[eph.tic == tic].itertuples() if pd.notna(tic) else []:
        hours = row.duration_hours if np.isfinite(row.duration_hours) else 6.0
        window = hours / 48 + event.get("duration", 0) / 2 + EPHEMERIS_SLACK_DAYS
        if on_ephemeris(event["t0"], row.epoch, row.period, window):
            status = "known_toi_event" if status == "new" else status
            notes.append(f"matches {row.label} ephemeris ({row.disposition})")
        else:
            status = "toi_host" if status == "new" else status
            notes.append(f"host has {row.label} ({row.disposition}); epoch does not match")
    prior = refs["prior"]
    for row in prior[prior.tic == tic].itertuples() if pd.notna(tic) else []:
        if abs(event["t0"] - row.t0_bjd) <= row.t0_tolerance_days:
            status = "prior_survey_event"
            notes.append(f"same epoch as {row.survey} candidate")
        else:
            status = "prior_survey_host" if status in ("new", "toi_host") else status
            notes.append(f"host reported by {row.survey}; different epoch")
    checked = {k: v.get("retrieved_utc", "")[:10] for k, v in refs["manifest"].items()}
    notes.append("checked " + ", ".join(f"{k} ({d})" for k, d in sorted(checked.items())))
    notes.append("prior surveys: " + ", ".join(sorted(prior.survey.unique())))
    return dict(novelty=status, novelty_notes="; ".join(notes))
