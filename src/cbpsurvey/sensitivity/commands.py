"""Orchestration behind ``cbps sensitivity`` (step 4)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from ..catalog.release import CATALOG_FILE, code_revision
from ..catalog.select import quicklook_rows
from ..search import runner
from ..search.edges import EDGE_CUTOFF_DAYS
from ..search.pool import run_parallel
from . import inject, known, thresholds


def write_benchmark_catalog(snapshot: Path, output: Path) -> Path:
    """Binary-only Quicklook rows for the positive controls (no planet information)."""
    catalog = pd.read_csv(Path(snapshot) / CATALOG_FILE, low_memory=False)
    rows = catalog[catalog.target.isin(known.BENCHMARKS)]
    missing = set(known.BENCHMARKS) - set(rows.target)
    if missing:
        raise ValueError(f"Benchmarks missing from snapshot: {sorted(missing)}")
    output.parent.mkdir(parents=True, exist_ok=True)
    quicklook_rows(rows).to_csv(output, index=False, float_format="%.10g")
    return output


def run_known(
    catalog: Path,
    out_dir: Path,
    cache: Path,
    workers: int,
    overwrite: bool,
    edge_cutoff_days: float = EDGE_CUTOFF_DAYS,
) -> Path:
    jobs = []
    for target, (mission, segments) in known.BENCHMARKS.items():
        config = runner.RunConfig(
            catalog=catalog,
            out_dir=out_dir,
            cache_dir=cache,
            segments=segments,
            overwrite=overwrite,
            edge_cutoff_days=edge_cutoff_days,
        )
        if overwrite or not runner.status_path(out_dir, target).exists():
            jobs.append((target, mission, config))
    run_parallel(runner.run_one, jobs, min(workers, max(1, len(jobs))))
    return out_dir


def score_known(run_dir: Path, criteria_path: Path | None) -> list[Path]:
    criteria = thresholds.load_criteria(criteria_path) if criteria_path else None
    windows, summary = known.score_run(run_dir, criteria=criteria)
    paths = [Path(run_dir) / "known_windows.csv", Path(run_dir) / "known_summary.json"]
    windows.to_csv(paths[0], index=False)
    record = dict(
        criteria=str(criteria_path) if criteria_path else None,
        code_revision=code_revision(),
        targets=summary,
    )
    paths[1].write_text(json.dumps(record, indent=2, default=str))
    return paths


def run_injections(
    catalog: Path,
    out_dir: Path,
    cache: Path,
    size: int,
    workers: int,
    seed: int,
    edge_cutoff_days: float = EDGE_CUTOFF_DAYS,
    time_limit_s: float | None = None,
    prewhiten: bool = False,
    n_nulls: int = inject.InjectionConfig.n_nulls,
) -> Path:
    config = inject.InjectionConfig(
        catalog=catalog,
        out_dir=out_dir,
        cache_dir=cache,
        seed=seed,
        edge_cutoff_days=edge_cutoff_days,
        time_limit_s=time_limit_s,
        prewhiten=prewhiten,
        n_nulls=n_nulls,
    )
    sample = inject.draw_sample(catalog, size, seed)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "sample.json").write_text(
        json.dumps(dict(seed=seed, size=size, targets=[t for t, _ in sample]), indent=1)
    )
    jobs = [(t, m, config) for t, m in sample if not inject.result_path(out_dir, t).exists()]
    run_parallel(inject.run_target, jobs, workers)
    return out_dir


def rerun_nulls(run_dir: Path, workers: int) -> list[dict]:
    """Re-simulate nulls of every completed record with the current null model."""
    paths = sorted((Path(run_dir) / "injections").glob("*.json"))
    targets = [json.loads(p.read_text())["target"] for p in paths]
    return run_parallel(inject.rerun_nulls, [(Path(run_dir), t) for t in targets], workers)
