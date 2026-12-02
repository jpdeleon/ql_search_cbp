"""Process pool for Quicklook work on a shared server.

Workers are single-threaded, run at low priority, are hard-capped at 50,
and are further limited to the cores and memory that are actually free.
"""

from __future__ import annotations

import logging
import multiprocessing
import os
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed

from .. import THREAD_ENV

log = logging.getLogger(__name__)

# Never use more than this many worker processes for Quicklook runs.
MAX_WORKERS = 50
# Shared machine: leave this fraction of cores for other users.
RESERVED_CORE_FRACTION = 0.25
# Peak resident memory of one Quicklook search (generous), and the share of
# currently available memory the pool may use.
WORKER_MEMORY_GB = 2.0
MEMORY_FRACTION = 0.5
WORKER_NICE = 10


def available_memory_gb() -> float:
    try:
        with open("/proc/meminfo") as handle:
            for line in handle:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1024**2
    except OSError:
        pass
    return float("inf")


def free_cores() -> float:
    """Idle cores machine-wide after the reserve, capped by this job's CPU set."""
    machine = os.cpu_count() or 1
    pinned = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else machine
    idle = machine * (1 - RESERVED_CORE_FRACTION) - os.getloadavg()[0]
    return float(min(pinned, idle))


def safe_workers(requested: int) -> int:
    """Workers allowed now: the 50 cap, free cores and available memory."""
    workers = clamp_workers(requested)
    by_cores = int(free_cores())
    by_memory = int(available_memory_gb() * MEMORY_FRACTION / WORKER_MEMORY_GB)
    allowed = max(1, min(workers, by_cores, by_memory))
    if allowed < workers:
        log.warning(
            "Using %d workers (requested %d; free cores %d, memory allows %d)",
            allowed,
            workers,
            by_cores,
            by_memory,
        )
    return allowed


def clamp_workers(requested: int) -> int:
    if requested < 1:
        raise ValueError("workers must be at least 1")
    if requested > MAX_WORKERS:
        log.warning("Capping workers at %d (requested %d)", MAX_WORKERS, requested)
    return min(requested, MAX_WORKERS)


def limit_threads() -> None:
    for name in THREAD_ENV:
        os.environ[name] = "1"


def init_worker() -> None:
    """Single BLAS thread and low CPU priority for every spawned worker."""
    limit_threads()
    try:
        os.nice(WORKER_NICE)
    except OSError:
        log.warning("Could not lower worker priority")


def run_parallel(fn: Callable[..., dict], jobs: Sequence[tuple], workers: int) -> list[dict]:
    """Apply ``fn(*job)`` to every job; ``fn`` must record its own failures.

    Spawned workers read the single-thread BLAS settings at import time, so
    the pool never uses more cores than workers.
    """
    workers = safe_workers(workers)
    if workers == 1:
        return [fn(*job) for job in jobs]
    limit_threads()
    context = multiprocessing.get_context("spawn")
    records = []
    with ProcessPoolExecutor(workers, mp_context=context, initializer=init_worker) as pool:
        futures = [pool.submit(fn, *job) for job in jobs]
        for i, future in enumerate(as_completed(futures), 1):
            record = future.result()
            records.append(record)
            log.info("[%d/%d] %s %s", i, len(futures), record.get("target"), record.get("status"))
    return records
