"""Stage TGLC light curves from a Quicklook TLS gallery for the circumbinary search.

Faint cluster members have no SPOC or TESS-SPOC light curve, but the gallery
already holds the TGLC photometry Quicklook searched (``time_raw``,
``flux_raw`` in each ``*_tls.h5``). Each sector is rewritten as a FITS file
in the SPOC column layout, so Quicklook's reader and the survey search run
unchanged. The gallery stores no usable flux uncertainties, so each sector
gets a constant error: the robust (MAD) scatter of its normalized flux.
"""

from __future__ import annotations

import json
from collections.abc import Iterable
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from .lightcurves import GALLERY_TGLC, MANIFEST, safe_name

PRODUCT = GALLERY_TGLC
TESS_BJD_REF = 2457000
MIN_CADENCES = 50
MAD_TO_SIGMA = 1.4826
# Prefer the FFI light curve when a sector has several TGLC products.
PRODUCT_ORDER = ("tglc_lc", "tglc_sc")


def h5_to_fits(h5_path: Path, out_path: Path, tic: int, sector: int) -> Path:
    """Write one gallery sector as a SPOC-layout FITS light curve."""
    import h5py

    with h5py.File(h5_path, "r") as f:
        time = np.asarray(f["time_raw"][()], float)
        flux = np.asarray(f["flux_raw"][()], float)
    good = np.isfinite(time) & np.isfinite(flux)
    if good.sum() < MIN_CADENCES:
        raise ValueError(f"{Path(h5_path).name}: only {good.sum()} finite cadences")
    if np.any(flux[good] <= 0):
        raise ValueError(f"{Path(h5_path).name}: non-positive flux (noise-dominated photometry)")
    time, flux = time[good], flux[good]
    norm = flux / np.median(flux)
    sigma = MAD_TO_SIGMA * np.median(np.abs(norm - np.median(norm)))
    if not np.isfinite(sigma) or sigma <= 0:
        raise ValueError(f"{Path(h5_path).name}: zero scatter")
    columns = [
        fits.Column("TIME", "D", array=time),
        fits.Column("PDCSAP_FLUX", "E", array=norm),
        fits.Column("PDCSAP_FLUX_ERR", "E", array=np.full(len(norm), sigma)),
        fits.Column("SAP_FLUX", "E", array=norm),
        fits.Column("SAP_FLUX_ERR", "E", array=np.full(len(norm), sigma)),
        fits.Column("QUALITY", "J", array=np.zeros(len(norm), np.int32)),
    ]
    primary = fits.PrimaryHDU()
    primary.header.update(
        OBJECT=f"TIC {tic}",
        TICID=int(tic),
        SECTOR=int(sector),
        ORIGIN="TGLC via Quicklook gallery",
        TELESCOP="TESS",
        GALSRC=Path(h5_path).name[:68],
    )
    table = fits.BinTableHDU.from_columns(columns)
    table.header.update(
        TIMESYS="TDB",
        BJDREFI=TESS_BJD_REF,
        BJDREFF=0.0,
        TIMEDEL=float(np.median(np.diff(time))),
        TIMEUNIT="d",
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([primary, table]).writeto(out_path, overwrite=True)
    return out_path


def _sector_files(summary: pd.DataFrame, tic: int) -> pd.DataFrame:
    tics = summary.ticid.astype(str).str.replace(r"\.0$", "", regex=True)
    rows = summary[(tics == str(tic)) & summary["product"].isin(PRODUCT_ORDER)].copy()
    rows["rank"] = rows["product"].map({p: i for i, p in enumerate(PRODUCT_ORDER)})
    rows = rows.sort_values(["sector", "rank", "filename"])
    return rows.drop_duplicates("sector")


def stage_target(target: str, summary: pd.DataFrame, root: Path, cache_dir: Path) -> dict:
    tic = int(target.split()[-1])
    directory = Path(cache_dir) / safe_name(target)
    files, skipped = [], []
    for _, row in _sector_files(summary, tic).iterrows():
        sector = int(row.sector)
        out = directory / f"tic{tic}_s{sector:04d}_tglc_gallery_lc.fits"
        try:
            h5_to_fits(Path(root) / row.filename, out, tic, sector)
        except (OSError, ValueError, KeyError) as exc:
            skipped.append(f"s{sector:02d}: {exc}")
            continue
        files.append(dict(name=out.name, segment=sector, source=row.filename))
    if not files:
        return dict(
            target=target,
            status="failed",
            files=0,
            skipped=skipped,
            error="no usable gallery TGLC sector",
        )
    manifest = dict(product=PRODUCT.author, files=files)
    (directory / MANIFEST).write_text(json.dumps(manifest, indent=1))
    return dict(target=target, status="ok", files=len(files), skipped=skipped)


def stage(targets: Iterable[str], summary: pd.DataFrame, root: Path, cache_dir: Path) -> list[dict]:
    """Stage every target; failures are recorded per target, never raised."""
    return [stage_target(t, summary, root, cache_dir) for t in targets]
