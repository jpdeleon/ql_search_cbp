#!/usr/bin/env bash
# Re-simulate only the null light curves of an injection run with the current
# null model, then freeze thresholds. Injected trials are kept.
# Usage: scripts/run_renull.sh <run_dir> [workers]
set -euo pipefail
source "$(dirname "$0")/limits.sh"

run=${1:?injection run directory}
workers=${2:-24}

pinned "$workers" uv run --extra search cbps sensitivity renull "$run" --workers "$workers" \
    2>&1 | grep --line-buffered -v -E "^Downloading URL|UserWarning|warnings.warn" | tee -a "$run/run.log"
uv run cbps sensitivity freeze "$run" --output config/thresholds.yaml 2>&1 | tee -a "$run/run.log"
