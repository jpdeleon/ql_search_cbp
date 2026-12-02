"""Locate and cache mission light-curve FITS files for one target."""

from __future__ import annotations

import logging
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

log = logging.getLogger(__name__)

# Archive matches farther than this are neighbors, not the target (arcsec).
MAX_MATCH_DISTANCE = 1.0


@dataclass(frozen=True)
class Product:
    """One archive light-curve product family to try, in order of preference."""

    author: str
    mission: str
    exptime: float | None
    segment_key: str


TESS_PRODUCTS = (
    Product("SPOC", "TESS", 120, "sector"),
    Product("TESS-SPOC", "TESS", None, "sector"),
)
KEPLER_PRODUCTS = (Product("Kepler", "Kepler", 1800, "quarter"),)
PRODUCTS = {"TESS": TESS_PRODUCTS, "Kepler": KEPLER_PRODUCTS}


def safe_name(target: str) -> str:
    return target.replace(" ", "_")


def _segments(table, key: str) -> np.ndarray:
    if key in table.colnames:
        return np.asarray(table[key], dtype=int)
    return np.asarray(table["sequence_number"], dtype=int)


def _search(target: str, product: Product):
    import lightkurve as lk

    return lk.search_lightcurve(
        target, author=product.author, mission=product.mission, exptime=product.exptime
    )


def _download(rows: Iterable, directory: Path) -> list[Path]:
    from astroquery.mast import Observations

    paths = []
    for row in rows:
        path = directory / Path(row["productFilename"]).name
        if not path.exists():
            status, message, _ = Observations.download_file(row["dataURI"], local_path=str(path))
            if status != "COMPLETE":
                raise OSError(f"Could not download {path.name}: {message}")
        paths.append(path)
    return paths


def fetch_lightcurves(
    target: str,
    mission: str,
    cache_dir: Path,
    segments: Sequence[int] | None = None,
    search=_search,
    download=_download,
) -> tuple[Product, list[Path]]:
    """Return the first product family with data, downloading into a per-target cache.

    One family is used per target so cadences never overlap. ``segments``
    restricts sectors or quarters (e.g. Kepler Q4-Q8 for a benchmark).
    """
    if mission not in PRODUCTS:
        raise ValueError(f"Unsupported mission {mission}")
    directory = Path(cache_dir) / safe_name(target)
    tried = []
    for product in PRODUCTS[mission]:
        result = search(target, product)
        if not len(result):
            tried.append(product.author)
            continue
        table = result.table
        if np.any(np.asarray(table["distance"], float) > MAX_MATCH_DISTANCE):
            raise ValueError(f"{target}: archive search returned neighboring stars")
        segment = _segments(table, product.segment_key)
        keep = np.ones(len(table), bool)
        if segments is not None:
            keep &= np.isin(segment, list(segments))
        # One product per segment: duplicates would give overlapping cadences.
        _, first = np.unique(segment[keep], return_index=True)
        rows = [table[i] for i in np.flatnonzero(keep)[first]]
        if not rows:
            tried.append(f"{product.author} (no requested segments)")
            continue
        directory.mkdir(parents=True, exist_ok=True)
        return product, download(rows, directory)
    raise ValueError(f"{target}: no light curves from " + ", ".join(tried))
