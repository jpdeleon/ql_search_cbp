#!/usr/bin/env bash
# Run the blind circumbinary search over a catalog selection, then aggregate.
# Usage: scripts/run_survey.sh catalog/v20261202/selected_tess_detached.csv runs/tess_v20261202 [workers]
# Workers are capped at 50 (pinned to the least-busy CPUs by limits.sh); one library thread each.
set -euo pipefail
source "$(dirname "$0")/limits.sh"

catalog=${1:?selected catalog CSV}
out=${2:?run directory}
workers=${3:-50}

mkdir -p "$out"
# Download first with a few archive threads: 50 concurrent MAST queries get HTTP 429.
polite uv run --extra search cbps search fetch "$catalog" --threads 4 \
    2>&1 | grep -v -E "^Downloading URL|UserWarning|warnings.warn" | tee -a "$out/run.log"
capped "$workers" uv run --extra search cbps search run "$catalog" --out "$out" --workers "$workers" --retry-failed \
    2>&1 | grep -v -E "^Downloading URL|UserWarning|warnings.warn" | tee -a "$out/run.log"
uv run --extra search cbps search aggregate "$out" | tee -a "$out/run.log"
