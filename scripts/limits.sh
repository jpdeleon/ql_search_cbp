# Shared-server limits, sourced by the run scripts.
# - one BLAS/OpenMP thread per process (the login environment sets OMP_NUM_THREADS=100)
# - low CPU and I/O priority
# - `pinned N cmd...` confines a job to N CPUs, so it can never use more than N cores
for var in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS \
    NUMEXPR_MAX_THREADS VECLIB_MAXIMUM_THREADS NUMBA_NUM_THREADS; do
    export "$var"=1
done
MAX_CORES=50

pinned() {
    local cores=$1
    shift
    if [ "$cores" -gt "$MAX_CORES" ]; then cores=$MAX_CORES; fi
    nice -n 10 ionice -c 3 taskset -c "0-$((cores - 1))" "$@"
}

polite() {
    nice -n 10 ionice -c 3 "$@"
}
