# Shared-server limits (AGENTS.md), sourced by the run scripts.
# - one library thread per process (the login environment sets OMP_NUM_THREADS=100)
# - niceness exactly 18, idle I/O priority
# - `capped N cmd...` pins a job to the N least-busy logical CPUs (at most 50):
#   a hard cap on all its processes and threads. Memory is hard-capped at
#   MEMORY_PER_CPU_GB x N (default 2 GB per CPU) with systemd-run when available.
#   A systemd CPUQuota is not used: this server does not delegate the cgroup cpu
#   controller to users, so it would be silently ignored.
# - `polite cmd...` only lowers priority (for light, I/O-bound steps).
for var in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS \
    NUMEXPR_MAX_THREADS VECLIB_MAXIMUM_THREADS NUMBA_NUM_THREADS; do
    export "$var"=1
done
MAX_CORES=50
NICENESS=18

_nice_increment() {
    # `nice -n` adds to the current niceness; make the result exactly NICENESS.
    local increment=$((NICENESS - $(nice)))
    if [ "$increment" -lt 0 ]; then increment=0; fi
    echo "$increment"
}

_idle_cpus() {
    # The N least-busy logical CPUs over a 1 s sample, as a taskset list.
    python3 - "$1" <<'EOF'
import sys
import time


def sample():
    out = {}
    with open("/proc/stat") as stat:
        for line in stat:
            name, *values = line.split()
            if name.startswith("cpu") and name[3:].isdigit():
                ticks = list(map(int, values))
                out[int(name[3:])] = (sum(ticks), ticks[3] + ticks[4])  # total, idle + iowait
    return out


before = sample()
time.sleep(1)
after = sample()


def busy(cpu):
    total = after[cpu][0] - before[cpu][0]
    return 1 - (after[cpu][1] - before[cpu][1]) / max(total, 1)


chosen = sorted(sorted(after, key=busy)[: int(sys.argv[1])])
print(",".join(map(str, chosen)))
EOF
}

capped() {
    local cores=$1
    shift
    if [ "$cores" -gt "$MAX_CORES" ]; then cores=$MAX_CORES; fi
    if [ "$cores" -lt 1 ]; then cores=1; fi
    local cpus
    cpus=$(_idle_cpus "$cores")
    local run=(nice -n "$(_nice_increment)" ionice -c 3 taskset -c "$cpus" "$@")
    echo "limits.sh: $cores CPUs ($cpus), niceness $NICENESS" >&2
    if systemd-run --user --scope --quiet true 2>/dev/null; then
        systemd-run --user --scope --quiet -p MemoryMax="$((cores * ${MEMORY_PER_CPU_GB:-2}))G" \
            "${run[@]}"
    else
        "${run[@]}"
    fi
}

polite() {
    nice -n "$(_nice_increment)" ionice -c 3 "$@"
}
