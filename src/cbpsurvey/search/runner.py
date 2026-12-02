"""Run Quicklook's circumbinary search over a selected catalog (survey steps 2-3).

Each target gets one Quicklook results archive and one status record, so a
batch can be interrupted and resumed, and failures are counted, not lost.
"""

from __future__ import annotations

import json
import logging
import multiprocessing
import os
import re
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from pathlib import Path

import pandas as pd

from ..catalog.release import code_revision
from .lightcurves import fetch_lightcurves, safe_name

log = logging.getLogger(__name__)

# Never use more than this many worker processes for Quicklook runs.
MAX_WORKERS = 50
THREAD_ENV = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)


@dataclass(frozen=True)
class RunConfig:
    catalog: Path
    out_dir: Path
    cache_dir: Path
    quality_bitmask: str = "default"
    fluxtype: str = "pdcsap"
    segments: tuple[int, ...] | None = None
    overwrite: bool = False


def clamp_workers(requested: int) -> int:
    if requested < 1:
        raise ValueError("workers must be at least 1")
    if requested > MAX_WORKERS:
        log.warning("Capping workers at %d (requested %d)", MAX_WORKERS, requested)
    return min(requested, MAX_WORKERS)


def status_path(out_dir: Path, target: str) -> Path:
    return Path(out_dir) / "status" / f"{safe_name(target)}.json"


def archive_path(out_dir: Path, target: str) -> Path:
    return Path(out_dir) / "archives" / f"{safe_name(target)}_circumbinary.zip"


def quicklook_version() -> str:
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("quicklook-package")
    except PackageNotFoundError:
        return "unknown"


def _check_identity(target: str, sources: list[dict]) -> None:
    from quicklook.circumbinary_io import identifier

    source = sources[0]
    prefix = {"TESS": "tic", "Kepler": "kic", "K2": "epic"}[source["mission"]]
    if re.fullmatch(r"(tic|kic|epic)\d+", identifier(target)) and identifier(target) not in {
        identifier(source["target"]),
        prefix + source["archive_id"].lstrip("0"),
        prefix + source["archive_id"],
    }:
        raise ValueError(f"FITS target {source['target']} differs from {target}")


def search_target(target: str, mission: str, config: RunConfig) -> dict:
    """Download, search, link and archive one target; return summary fields."""
    from quicklook.circumbinary import save_results, search
    from quicklook.circumbinary_io import catalog_row, read_curves
    from quicklook.circumbinary_orbits import link_events

    prior = catalog_row(config.catalog, target)
    product, paths = fetch_lightcurves(target, mission, config.cache_dir, config.segments)
    frame, sources = read_curves(paths, config.quality_bitmask, config.fluxtype)
    _check_identity(target, sources)
    fit, events = search(frame, sources, prior)
    orbits = link_events(frame, fit, events, prior)
    output = archive_path(config.out_dir, target)
    save_results(output, target, frame, sources, prior, fit, events, True, orbits=orbits)
    return dict(
        product=product.author,
        segments=sorted({s["segment"] for s in sources}),
        cadences=int(len(frame)),
        binary_period_days=float(fit["period_days"]),
        n_events=len(events),
        n_orbit_hypotheses=len(orbits["hypotheses"]),
        archive=str(output.relative_to(config.out_dir)),
    )


def run_one(target: str, mission: str, config: RunConfig) -> dict:
    """Never raises: failures are recorded in the status file."""
    start = time.monotonic()
    record = dict(target=target, mission=mission, quicklook=quicklook_version())
    try:
        record.update(status="ok", **search_target(target, mission, config))
    except Exception as exc:  # noqa: BLE001 - every failure must be counted per target
        record.update(
            status="failed",
            error_type=type(exc).__name__,
            error=str(exc)[:500],
            traceback=traceback.format_exc(limit=4),
        )
    record["elapsed_s"] = round(time.monotonic() - start, 1)
    path = status_path(config.out_dir, target)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=2, default=str))
    return record


def pending_targets(config: RunConfig, targets: list[str] | None = None) -> pd.DataFrame:
    rows = pd.read_csv(config.catalog, dtype={"target": str}, usecols=["target", "mission"])
    if targets:
        missing = set(targets) - set(rows.target)
        if missing:
            raise ValueError(f"Targets not in {config.catalog}: {sorted(missing)}")
        rows = rows[rows.target.isin(targets)]
    if not config.overwrite:
        done = [status_path(config.out_dir, t).exists() for t in rows.target]
        rows = rows[[not d for d in done]]
    return rows.reset_index(drop=True)


def _limit_threads() -> None:
    for name in THREAD_ENV:
        os.environ[name] = "1"


def run_batch(
    config: RunConfig,
    workers: int = 1,
    limit: int | None = None,
    targets: list[str] | None = None,
) -> list[dict]:
    """Search pending targets in parallel (at most ``MAX_WORKERS`` processes)."""
    workers = clamp_workers(workers)
    todo = pending_targets(config, targets)
    if limit is not None:
        todo = todo.head(limit)
    Path(config.out_dir).mkdir(parents=True, exist_ok=True)
    (Path(config.out_dir) / "run_config.json").write_text(
        json.dumps(
            dict(
                asdict(config),
                workers=workers,
                code_revision=code_revision(),
                quicklook=quicklook_version(),
            ),
            indent=2,
            default=str,
        )
    )
    log.info("%d targets to search with %d workers", len(todo), workers)
    if workers == 1:
        return [run_one(t, m, config) for t, m in zip(todo.target, todo.mission, strict=True)]
    # Spawned workers read the single-thread BLAS settings at import time, so the
    # pool uses at most `workers` cores.
    _limit_threads()
    context = multiprocessing.get_context("spawn")
    records = []
    with ProcessPoolExecutor(workers, mp_context=context, initializer=_limit_threads) as pool:
        futures = {
            pool.submit(run_one, t, m, config): t
            for t, m in zip(todo.target, todo.mission, strict=True)
        }
        for i, future in enumerate(as_completed(futures), 1):
            record = future.result()
            records.append(record)
            log.info(
                "[%d/%d] %s %s %s",
                i,
                len(futures),
                record["target"],
                record["status"],
                record.get("n_events", record.get("error_type", "")),
            )
    return records
