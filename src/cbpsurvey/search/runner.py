"""Run Quicklook's circumbinary search over a selected catalog (survey steps 2-3).

Each target gets one Quicklook results archive and one status record, so a
batch can be interrupted and resumed, and failures are counted, not lost.
"""

from __future__ import annotations

import json
import logging
import re
import time
import traceback
from dataclasses import asdict, dataclass
from pathlib import Path

import pandas as pd

from ..catalog.release import code_revision
from .edges import EDGE_CUTOFF_DAYS, search_with_cutoff
from .lightcurves import fetch_lightcurves, safe_name
from .pool import MAX_WORKERS, clamp_workers, run_parallel, time_limit
from .prewhiten import prewhitened
from .rednoise import RED_SCALE_RULE

log = logging.getLogger(__name__)

__all__ = ["MAX_WORKERS", "RunConfig", "run_batch", "run_one"]


@dataclass(frozen=True)
class RunConfig:
    catalog: Path
    out_dir: Path
    cache_dir: Path
    quality_bitmask: str = "default"
    fluxtype: str = "pdcsap"
    segments: tuple[int, ...] | None = None
    overwrite: bool = False
    edge_cutoff_days: float = EDGE_CUTOFF_DAYS
    red_scale_rule: str = RED_SCALE_RULE
    # Wall-clock limit per target (s); a target that runs longer is recorded as failed.
    time_limit_s: float | None = None
    # Remove sinusoids before searching (strongly variable targets).
    prewhiten: bool = False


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
    from quicklook.circumbinary import save_results
    from quicklook.circumbinary_io import catalog_row, read_curves
    from quicklook.circumbinary_orbits import link_events

    prior = catalog_row(config.catalog, target)
    product, paths = fetch_lightcurves(target, mission, config.cache_dir, config.segments)
    frame, sources = read_curves(paths, config.quality_bitmask, config.fluxtype)
    _check_identity(target, sources)
    search = search_with_cutoff(config.edge_cutoff_days)
    if config.prewhiten:
        search = prewhitened(search)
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
        with time_limit(config.time_limit_s):
            result = search_target(target, mission, config)
        record.update(status="ok", **result)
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


def _needs_run(config: RunConfig, target: str, retry_failed: bool) -> bool:
    path = status_path(config.out_dir, target)
    if config.overwrite or not path.exists():
        return True
    return retry_failed and json.loads(path.read_text()).get("status") != "ok"


def pending_targets(
    config: RunConfig, targets: list[str] | None = None, retry_failed: bool = False
) -> pd.DataFrame:
    rows = pd.read_csv(config.catalog, dtype={"target": str}, usecols=["target", "mission"])
    if targets:
        missing = set(targets) - set(rows.target)
        if missing:
            raise ValueError(f"Targets not in {config.catalog}: {sorted(missing)}")
        rows = rows[rows.target.isin(targets)]
    keep = [_needs_run(config, t, retry_failed) for t in rows.target]
    return rows[keep].reset_index(drop=True)


def run_batch(
    config: RunConfig,
    workers: int = 1,
    limit: int | None = None,
    targets: list[str] | None = None,
    retry_failed: bool = False,
) -> list[dict]:
    """Search pending targets in parallel (at most ``MAX_WORKERS`` processes)."""
    workers = clamp_workers(workers)
    todo = pending_targets(config, targets, retry_failed)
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
    jobs = [(t, m, config) for t, m in zip(todo.target, todo.mission, strict=True)]
    return run_parallel(run_one, jobs, workers)
