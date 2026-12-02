#!/usr/bin/env bash
# Run the blind circumbinary search over a catalog selection, then aggregate.
# Usage: scripts/run_survey.sh catalog/v20261202/selected_tess_detached.csv runs/tess_v20261202 [workers]
# Workers are capped at 50 by the runner; each worker is pinned to one BLAS thread.
set -euo pipefail

catalog=${1:?selected catalog CSV}
out=${2:?run directory}
workers=${3:-50}

mkdir -p "$out"
uv run --extra search cbps search run "$catalog" --out "$out" --workers "$workers" \
    2>&1 | grep -v -E "^Downloading URL|UserWarning|warnings.warn" | tee -a "$out/run.log"
uv run --extra search cbps search aggregate "$out" | tee -a "$out/run.log"
