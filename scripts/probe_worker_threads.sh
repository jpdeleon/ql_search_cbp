#!/usr/bin/env bash
# Run one Quicklook search and sample its CPU use and threads every 5 s.
# Usage: scripts/probe_worker_threads.sh <target> [seconds]
# Used to check that a search worker stays on one core on shared servers.
set -uo pipefail

target=${1:?target, e.g. "TIC 260128333"}
seconds=${2:-60}
out=$(mktemp -d)

printf 'target,mission\n%s,TESS\n' "$target" > "$out/one.csv"
uv run --extra search cbps search run "$out/one.csv" --out "$out/run" --workers 1 \
    > "$out/log" 2>&1 &
sleep 8
for _ in $(seq 1 $((seconds / 5))); do
    pid=$(pgrep -n -u "$USER" -f "[c]bps search run $out")
    [ -z "$pid" ] && break
    threads=$(grep Threads "/proc/$pid/status" | awk '{print $2}')
    cpu=$(ps -o pcpu= -p "$pid")
    echo "pid=$pid threads=$threads cpu=${cpu}%"
    sleep 5
done
pkill -u "$USER" -f "[c]bps search run $out"
grep -E 'THREADS' "/proc/self/environ" 2>/dev/null | tr '\0' '\n' | grep THREADS
echo "log: $out/log"
