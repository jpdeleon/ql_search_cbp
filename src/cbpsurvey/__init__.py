"""Survey tooling for circumbinary planet searches in cataloged eclipsing binaries."""

import os

# One BLAS/OpenMP thread per process, set before numpy can be imported. Shared
# servers often export OMP_NUM_THREADS=<all cores>; OpenBLAS then starts ~100
# threads in every worker and a 27-worker pool loads ~80 cores. This module is
# imported first by the CLI and by every spawned worker that unpickles a task.
# Set CBPS_ALLOW_THREADS=1 to keep the caller's settings.
THREAD_ENV = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NUMEXPR_MAX_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMBA_NUM_THREADS",
)
if os.environ.get("CBPS_ALLOW_THREADS") != "1":
    for _name in THREAD_ENV:
        os.environ[_name] = "1"

__version__ = "0.1.0"
