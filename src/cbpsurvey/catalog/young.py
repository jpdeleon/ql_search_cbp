"""Eclipsing binaries in young open clusters, drawn from a Quicklook TLS gallery.

The Perren et al. (2023) gallery holds one Quicklook TLS result per cluster
member and sector. Its root HDF5 attributes record the TLS period, epoch,
depth, SDE and odd/even depths. This module reads only those scalars, flags
members whose signal looks like a stellar eclipse, attaches the cluster age
and writes Quicklook ``--eb-catalog`` rows, so the survey search runs on
young EBs unchanged.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

from .select import QUICKLOOK_PRIORS

TESS_BJD_OFFSET = 2457000.0
SKIP_ATTRS = {"CLASS", "TITLE", "VERSION", "PYTABLES_FORMAT_VERSION", "DEEPDISH_IO_VERSION"}
TUPLE_KEYS = ("depth_mean_odd", "depth_mean_even")
ID_KEYS = ("ticid", "gaiaid")
# Directories holding a whole sample, with one sub-folder per cluster.
SAMPLE_DIRS = ("young100_qlp_notch", "young100_qlp_notch_single")
# Gallery folder name -> UCC ``name`` when the folder uses another alias.
CLUSTER_ALIASES = {
    "melotte102": "ic2602",
    "melotte22": "pleiades",
    "melotte25": "hyades",
    "taurusmovingcluster": "hyades",
    "ngc2451a": "ngc2451",
}

# EB-like signal: a repeating dip deeper than planets of young stars usually
# give, or clearly alternating odd/even depths (true period twice TLS's).
DEEP_SDE_MIN = 10.0
DEEP_SNR_MIN = 10.0
DEEP_DEPTH_PPT_MIN = 10.0
DEEP_MIN_TRANSITS = 2
ODDEVEN_SDE_MIN = 9.0
ODDEVEN_SIGMA_MIN = 5.0
ODDEVEN_DEPTH_PPT_MIN = 3.0
ODDEVEN_MIN_TRANSITS = 3
SIMBAD_EB = r"EclBin|Eclipsing"
# Odd/even depths differing by more than this many sigma double the TLS period.
DOUBLE_SIGMA_MIN = 3.0


def cluster_from_path(relative: str | Path) -> str | None:
    parts = Path(relative).parts
    if len(parts) < 2:
        return None
    if parts[0] in SAMPLE_DIRS and len(parts) >= 3:
        return parts[1]
    return parts[0]


def _scalar(value):
    if isinstance(value, bytes | np.bytes_):
        return value.decode()
    return value.item() if hasattr(value, "item") else value


def _pair(group) -> tuple[float | None, float | None]:
    """deepdish stores a tuple as a group with items in attributes ``i0``, ``i1``."""
    values = [float(group.attrs[k]) for k in ("i0", "i1") if k in group.attrs]
    if not values:
        values = [float(group[k][()]) for k in sorted(group.keys())]
    return tuple((values + [None, None])[:2])


def read_tls_summary(path: str | Path, root: str | Path) -> dict:
    """Scalar TLS results of one gallery file; failures are recorded, not raised."""
    import h5py

    path, root = Path(path), Path(root)
    relative = path.relative_to(root)
    match = re.search(r"_s(\d+|all)_(.+)_tls\.h5$", path.name)
    row = dict(
        filename=str(relative),
        cluster=cluster_from_path(relative),
        product=match.group(2) if match else None,
    )
    try:
        with h5py.File(path, "r") as f:
            for key, value in f.attrs.items():
                if key not in SKIP_ATTRS:
                    row[key] = _scalar(value)
            for key in TUPLE_KEYS:
                if key in f:
                    row[key], row[f"{key}_err"] = _pair(f[key])
    except Exception as exc:  # noqa: BLE001 - one bad file must not stop a scan
        row["error"] = repr(exc)[:200]
    for key in ID_KEYS:
        if row.get(key) is not None:
            row[key] = str(row[key])
    return row


def scan_gallery(root: str | Path, workers: int = 4) -> pd.DataFrame:
    root = Path(root)
    paths = sorted(p for p in root.rglob("*_tls.h5") if "temp" not in p.parts)
    reader = partial(read_tls_summary, root=root)
    if workers <= 1:
        rows = [reader(p) for p in paths]
    else:
        with ProcessPoolExecutor(workers) as pool:
            rows = list(pool.map(reader, paths, chunksize=64))
    return pd.DataFrame(rows)


def attach_ages(
    tls: pd.DataFrame, ucc: pd.DataFrame, aliases: Mapping[str, str] = CLUSTER_ALIASES
) -> pd.DataFrame:
    ages = ucc[["name", "Age_[Myr]"]].rename(columns={"name": "ucc_name", "Age_[Myr]": "age_myr"})
    out = tls.assign(ucc_name=tls.cluster.map(lambda c: aliases.get(c, c)))
    return out.merge(ages, on="ucc_name", how="left")


def flag_eb_like(tls: pd.DataFrame, catalog_tics: Iterable[int] = ()) -> pd.DataFrame:
    """Add depth, odd/even significance and the EB-like selection flags."""
    out = tls[tls.ticid.notna() & (tls.ticid.astype(str) != "nan")].copy()
    for key in (
        "depth",
        "SDE",
        "snr",
        "period",
        "T0",
        "distinct_transit_count",
        "depth_mean_odd",
        "depth_mean_even",
        "depth_mean_odd_err",
        "depth_mean_even_err",
    ):
        out[key] = pd.to_numeric(out[key], errors="coerce")
    out["tic"] = out.ticid.astype(str).str.replace(r"\.0$", "", regex=True).astype(np.int64)
    out["depth_ppt"] = (1 - out.depth) * 1e3
    out["oddeven_sigma"] = (out.depth_mean_odd - out.depth_mean_even).abs() / np.hypot(
        out.depth_mean_odd_err, out.depth_mean_even_err
    )
    out["sel_deep"] = (
        (out.SDE >= DEEP_SDE_MIN)
        & (out.snr >= DEEP_SNR_MIN)
        & (out.depth_ppt >= DEEP_DEPTH_PPT_MIN)
        & (out.distinct_transit_count >= DEEP_MIN_TRANSITS)
    )
    out["sel_oddeven"] = (
        (out.SDE >= ODDEVEN_SDE_MIN)
        & (out.oddeven_sigma >= ODDEVEN_SIGMA_MIN)
        & (out.depth_ppt >= ODDEVEN_DEPTH_PPT_MIN)
        & (out.distinct_transit_count >= ODDEVEN_MIN_TRANSITS)
    )
    simbad = out.get("simbad_obj", pd.Series("", index=out.index)).fillna("").astype(str)
    out["sel_simbad"] = simbad.str.contains(SIMBAD_EB, case=False)
    out["sel_catalog"] = out.tic.isin(set(catalog_tics))
    out["eb_like"] = out[["sel_deep", "sel_oddeven", "sel_simbad", "sel_catalog"]].any(axis=1)
    return out


def seed_ephemeris(row: pd.Series) -> tuple[float, float, str]:
    """Binary period and full BJD epoch from one TLS result.

    Alternating depths mean TLS caught both eclipses: the binary period is
    twice TLS's, with the primary on the deeper set (TLS numbers transits from
    one, so ``T0`` is odd). Equal depths are ambiguous, so the period is left
    empty and Quicklook compares the P and 2P two-star fits itself.
    """
    sigma = row.get("oddeven_sigma", np.nan)
    if np.isfinite(sigma) and sigma >= DOUBLE_SIGMA_MIN:
        epoch = row.T0 + (row.period if row.depth_mean_even < row.depth_mean_odd else 0.0)
        return 2 * row.period, TESS_BJD_OFFSET + epoch, "tls_double"
    return np.nan, np.nan, "quicklook_alias"


def _strongest(rows: pd.DataFrame) -> pd.DataFrame:
    flagged = rows[rows.eb_like]
    order = flagged.sort_values("SDE", ascending=False, na_position="last")
    return order.drop_duplicates("tic").set_index("tic")


def build_targets(
    tls: pd.DataFrame,
    members: pd.DataFrame,
    catalog: pd.DataFrame,
    max_age_myr: float,
    catalog_label: str = "prsa2022",
) -> pd.DataFrame:
    """One Quicklook catalog row per EB-like member of a cluster at most ``max_age_myr`` old.

    ``tls`` must already carry ``age_myr`` (``attach_ages``). Cataloged EBs keep
    their catalog ephemeris and priors; the others are seeded from TLS.
    """
    catalog = catalog[catalog.mission == "TESS"] if "mission" in catalog else catalog
    flagged = flag_eb_like(tls, catalog.tic)
    sel = flagged[flagged.age_myr <= max_age_myr]
    best = _strongest(sel)
    reasons = (
        sel[sel.eb_like]
        .groupby("tic")[["sel_deep", "sel_oddeven", "sel_simbad", "sel_catalog"]]
        .any()
    )
    sectors = (
        sel[sel.eb_like]
        .groupby("tic")
        .sector.apply(lambda s: " ".join(str(int(x)) for x in sorted(set(s.dropna()))))
    )
    member = members.assign(gaiaid=members.Source.astype(str)).drop_duplicates("gaiaid")
    member = member.set_index("gaiaid")
    by_tic = catalog.drop_duplicates("tic").set_index("tic")
    rows = []
    for tic, b in best.iterrows():
        period, epoch, rule = seed_ephemeris(b)
        m = member.loc[b.gaiaid] if b.gaiaid in member.index else None
        row = dict(
            target=f"TIC {tic}",
            mission="TESS",
            tic=int(tic),
            gaia_dr3=b.gaiaid,
            ra_deg=None if m is None else m.RA_ICRS,
            dec_deg=None if m is None else m.DE_ICRS,
            mag=None if m is None else m.Gmag,
            mag_band="Gaia_G",
            membership_prob=None if m is None else m.probs,
            cluster=b.ucc_name,
            age_myr=b.age_myr,
            period_days=period,
            epoch_bjd=epoch,
            period_days_source="tls_gallery" if rule == "tls_double" else None,
            epoch_bjd_source="tls_gallery" if rule == "tls_double" else None,
            ephemeris_rule=rule,
            tls_period_days=b.period,
            tls_epoch_bjd=TESS_BJD_OFFSET + b.T0,
            tls_depth_ppt=b.depth_ppt,
            tls_sde=b.SDE,
            tls_oddeven_sigma=b.oddeven_sigma,
            tls_product=b["product"],
            sector_best=int(b.sector) if pd.notna(b.sector) else None,
            sectors_eb_like=sectors.get(tic, ""),
            simbad_obj=b.get("simbad_obj"),
            tls_file=b.filename,
            **{k: bool(reasons.loc[tic, k]) for k in reasons.columns},
        )
        if tic in by_tic.index:
            c = by_tic.loc[tic]
            for key in QUICKLOOK_PRIORS:
                if key in c and pd.notna(c[key]):
                    row[key] = c[key]
                    row[f"{key}_source"] = c.get(f"{key}_source", catalog_label)
                    if pd.isna(row[f"{key}_source"]):
                        row[f"{key}_source"] = catalog_label
            row["ephemeris_rule"] = "catalog"
            for key in ("mag", "morphology"):
                if key in c and pd.notna(c[key]):
                    row[key] = c[key]
                    if key == "mag":
                        row["mag_band"] = "TESS"
        rows.append(row)
    return pd.DataFrame(rows).sort_values("tic").reset_index(drop=True)


def write_young_selection(
    gallery: Path,
    ucc_catalog: Path,
    ucc_members: Path,
    eb_catalog: Path,
    out_dir: Path,
    max_age_myr: float,
    workers: int = 4,
) -> Path:
    """Scan the gallery (cached), select young EB-like members, write catalog rows."""
    import json
    from datetime import datetime, timezone

    from .release import code_revision

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    scan_path = out_dir / "gallery_tls_summary.csv.gz"
    if scan_path.exists():
        tls = pd.read_csv(scan_path, dtype={"ticid": str, "gaiaid": str}, low_memory=False)
    else:
        tls = scan_gallery(gallery, workers)
        tls.to_csv(scan_path, index=False)
    ucc = pd.read_csv(ucc_catalog)
    members = pd.read_parquet(
        ucc_members, columns=["Source", "RA_ICRS", "DE_ICRS", "Gmag", "probs"]
    )
    catalog = pd.read_csv(eb_catalog)
    rows = attach_ages(tls, ucc)
    targets = build_targets(rows, members, catalog, max_age_myr)
    path = out_dir / "selected_young_ebs.csv"
    targets.to_csv(path, index=False)
    flags = ["sel_deep", "sel_oddeven", "sel_simbad", "sel_catalog"]
    snapshot = dict(
        built_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        code_revision=code_revision(),
        gallery=str(gallery),
        ucc_catalog=str(ucc_catalog),
        eb_catalog=str(eb_catalog),
        max_age_myr=max_age_myr,
        tls_files=int(len(tls)),
        tls_errors=int(tls["error"].notna().sum()) if "error" in tls else 0,
        unmatched_clusters=sorted(rows.loc[rows.age_myr.isna(), "cluster"].dropna().unique()),
        targets=int(len(targets)),
        by_flag={k: int(targets[k].sum()) for k in flags},
        by_ephemeris_rule=targets.ephemeris_rule.value_counts().to_dict(),
        criteria=dict(
            deep=dict(
                sde_min=DEEP_SDE_MIN,
                snr_min=DEEP_SNR_MIN,
                depth_ppt_min=DEEP_DEPTH_PPT_MIN,
                min_transits=DEEP_MIN_TRANSITS,
            ),
            oddeven=dict(
                sde_min=ODDEVEN_SDE_MIN,
                sigma_min=ODDEVEN_SIGMA_MIN,
                depth_ppt_min=ODDEVEN_DEPTH_PPT_MIN,
                min_transits=ODDEVEN_MIN_TRANSITS,
            ),
            simbad=SIMBAD_EB,
            double_period_sigma_min=DOUBLE_SIGMA_MIN,
        ),
    )
    (out_dir / "snapshot.json").write_text(json.dumps(snapshot, indent=2, default=str))
    return path


def with_tls_seed(targets: pd.DataFrame, names: Iterable[str], factor: int) -> pd.DataFrame:
    """Rows for ``names`` with an explicit TLS ephemeris at ``factor`` x the TLS period.

    Used when Quicklook's own seed fits neither period alias: rerun with the
    gallery's TLS period (factor 1), then twice it (factor 2).
    """
    if factor not in (1, 2):
        raise ValueError("factor must be 1 or 2")
    rows = targets[targets.target.isin(set(names))]
    return rows.assign(
        period_days=factor * rows.tls_period_days,
        epoch_bjd=rows.tls_epoch_bjd,
        period_days_source="tls_gallery",
        epoch_bjd_source="tls_gallery",
        ephemeris_rule=f"tls_x{factor}",
    ).reset_index(drop=True)
