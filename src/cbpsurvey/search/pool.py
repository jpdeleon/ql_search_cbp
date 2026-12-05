"""Process pool for Quicklook work on a shared server.

Follows the shared-server rule in AGENTS.md: workers are single-threaded,
run at niceness 18, are hard-capped at 50, and are further limited to the
job's CPU affinity (``scripts/limits.sh`` pins jobs to N CPUs) and the cores
and memory that are actually free.
"""

from __future__ import annotations

import logging
import multiprocessing
import os
import signal
import threading
from collections.abc import Callable, Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager

from .. import THREAD_ENV

log = logging.getLogger(__name__)

# Never use more than this many worker processes (AGENTS.md: at most 50 cores).
MAX_WORKERS = 50
# Shared machine: leave this fraction of cores for other users.
RESERVED_CORE_FRACTION = 0.25
# Peak resident memory of one Quicklook search (generous: 0.38 GB measured over
# the survey's TESS light curves), and the share of available memory the pool may use.
WORKER_MEMORY_GB = 1.0
MEMORY_FRACTION = 0.5
# Workers run at exactly this niceness (AGENTS.md).
NICENESS = 18


class TimeLimitExceeded(TimeoutError):
    """A target ran past its wall-clock limit; recorded as a failure, never retried silently."""


@contextmanager
def time_limit(seconds: float | None) -> Iterator[None]:
    """Raise TimeLimitExceeded if the block runs longer than ``seconds``.

    Uses SIGALRM, so it only works in a process's main thread (true for pool
    workers and serial runs). Elsewhere, or with ``seconds=None``, no limit.
    A long C call is interrupted only once it returns to Python.
    """
    if seconds is None or threading.current_thread() is not threading.main_thread():
        yield
        return

    def expire(signum, frame):
        raise TimeLimitExceeded(f"exceeded the {seconds:g} s time limit")

    previous = signal.signal(signal.SIGALRM, expire)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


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
    """Workers allowed now: the 50 cap, the CPU set, free cores and available memory."""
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
    """Single library thread and niceness 18 for every spawned worker."""
    limit_threads()
    try:
        current = os.nice(0)
        if current < NICENESS:
            os.nice(NICENESS - current)
    except OSError:
        log.warning("Could not lower worker priority")
    try:
        import torch
    except ImportError:  # optional: not a dependency of this package
        return
    torch.set_num_threads(1)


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
