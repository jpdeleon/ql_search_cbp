"""Process pool for Quicklook work, hard-capped at 50 single-threaded workers."""

from __future__ import annotations

import logging
import multiprocessing
import os
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed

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


def clamp_workers(requested: int) -> int:
    if requested < 1:
        raise ValueError("workers must be at least 1")
    if requested > MAX_WORKERS:
        log.warning("Capping workers at %d (requested %d)", MAX_WORKERS, requested)
    return min(requested, MAX_WORKERS)


def limit_threads() -> None:
    for name in THREAD_ENV:
        os.environ[name] = "1"


def run_parallel(fn: Callable[..., dict], jobs: Sequence[tuple], workers: int) -> list[dict]:
    """Apply ``fn(*job)`` to every job; ``fn`` must record its own failures.

    Spawned workers read the single-thread BLAS settings at import time, so
    the pool never uses more cores than workers.
    """
    workers = clamp_workers(workers)
    if workers == 1:
        return [fn(*job) for job in jobs]
    limit_threads()
    context = multiprocessing.get_context("spawn")
    records = []
    with ProcessPoolExecutor(workers, mp_context=context, initializer=limit_threads) as pool:
        futures = [pool.submit(fn, *job) for job in jobs]
        for i, future in enumerate(as_completed(futures), 1):
            record = future.result()
            records.append(record)
            log.info("[%d/%d] %s %s", i, len(futures), record.get("target"), record.get("status"))
    return records
