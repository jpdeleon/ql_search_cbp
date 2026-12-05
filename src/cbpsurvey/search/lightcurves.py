"""Locate and cache mission light-curve FITS files for one target."""

from __future__ import annotations

import json
import logging
import re
import time
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

log = logging.getLogger(__name__)

# Archive matches farther than this are neighbors, not the target (arcsec).
MAX_MATCH_DISTANCE = 1.0
MANIFEST = "manifest.json"
# MAST throttles bursts (HTTP 429): back off exponentially and keep fetch threads few.
RETRY_ATTEMPTS = 6
RETRY_DELAY_SECONDS = 10.0
PREFETCH_THREADS = 4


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
# Staged locally (never searched on the archive): TGLC light curves taken from
# a Quicklook TLS gallery, converted to the SPOC column layout (``search.gallery``).
GALLERY_TGLC = Product("TGLC-gallery", "TESS", None, "sector")
CACHE_ONLY_PRODUCTS = {"TESS": (GALLERY_TGLC,), "Kepler": ()}


def safe_name(target: str) -> str:
    return target.replace(" ", "_")


def _segment_label(sequence, mission) -> int:
    """Sector or quarter number; Kepler rows leave sequence_number empty."""
    if sequence is not None and not np.ma.is_masked(sequence) and str(sequence).strip():
        return int(sequence)
    match = re.search(r"(\d+)\s*$", str(mission))
    if match is None:
        raise ValueError(f"No sector/quarter in archive row: {mission!r}")
    return int(match.group(1))


def _segments(table, key: str) -> np.ndarray:
    if key in table.colnames:
        return np.asarray(table[key], dtype=int)
    missions = table["mission"] if "mission" in table.colnames else [None] * len(table)
    return np.array(
        [_segment_label(s, m) for s, m in zip(table["sequence_number"], missions, strict=True)],
        dtype=int,
    )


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


def is_transient(exc: BaseException) -> bool:
    """Archive throttling, server errors and dropped connections are worth retrying."""
    text = str(exc)
    return any(code in text for code in ("429", "500", "502", "503", "504")) or isinstance(
        exc, (ConnectionError, TimeoutError)
    )


def with_retries(fn, *args, attempts: int = RETRY_ATTEMPTS, delay: float = RETRY_DELAY_SECONDS):
    for attempt in range(attempts):
        try:
            return fn(*args)
        except Exception as exc:
            if attempt == attempts - 1 or not is_transient(exc):
                raise
            wait = delay * 2**attempt
            log.warning("Transient archive error (%s); retrying in %.0f s", exc, wait)
            time.sleep(wait)
    raise AssertionError("unreachable")


def manifest_path(cache_dir: Path, target: str) -> Path:
    return Path(cache_dir) / safe_name(target) / MANIFEST


def cached_lightcurves(
    target: str, mission: str, cache_dir: Path, segments: Sequence[int] | None
) -> tuple[Product, list[Path]] | None:
    """Files from a complete earlier fetch, without touching the archive."""
    path = manifest_path(cache_dir, target)
    if not path.exists():
        return None
    manifest = json.loads(path.read_text())
    known = PRODUCTS[mission] + CACHE_ONLY_PRODUCTS.get(mission, ())
    product = next((p for p in known if p.author == manifest["product"]), None)
    files = [
        (path.parent / f["name"], f["segment"])
        for f in manifest["files"]
        if segments is None or f["segment"] in segments
    ]
    if product is None or not files or not all(p.exists() for p, _ in files):
        return None
    return product, [p for p, _ in files]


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
    restricts sectors or quarters (e.g. Kepler Q4-Q8 for a benchmark). A
    complete earlier fetch is reused from its manifest with no archive query.
    """
    if mission not in PRODUCTS:
        raise ValueError(f"Unsupported mission {mission}")
    cached = cached_lightcurves(target, mission, cache_dir, segments)
    if cached is not None:
        return cached
    directory = Path(cache_dir) / safe_name(target)
    tried = []
    for product in PRODUCTS[mission]:
        result = with_retries(search, target, product)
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
        paths = with_retries(download, rows, directory)
        if segments is None:
            labels = segment[keep][first]
            manifest = dict(
                product=product.author,
                files=[
                    dict(name=p.name, segment=int(s)) for p, s in zip(paths, labels, strict=True)
                ],
            )
            (directory / MANIFEST).write_text(json.dumps(manifest, indent=1))
        return product, paths
    raise ValueError(f"{target}: no light curves from " + ", ".join(tried))


def prefetch(
    targets: Sequence[tuple[str, str]], cache_dir: Path, threads: int = PREFETCH_THREADS
) -> list[dict]:
    """Download light curves for many targets with a few polite archive threads."""
    from concurrent.futures import ThreadPoolExecutor

    def one(job: tuple[str, str]) -> dict:
        target, mission = job
        try:
            product, paths = fetch_lightcurves(target, mission, cache_dir)
        except Exception as exc:  # noqa: BLE001 - reported per target
            return dict(target=target, status="failed", error=str(exc)[:300])
        return dict(target=target, status="ok", product=product.author, files=len(paths))

    with ThreadPoolExecutor(max(1, min(threads, PREFETCH_THREADS))) as pool:
        records = []
        for i, record in enumerate(pool.map(one, targets), 1):
            records.append(record)
            if i % 50 == 0 or i == len(targets):
                log.info("Fetched %d/%d", i, len(targets))
    return records
