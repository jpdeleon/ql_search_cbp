#!/usr/bin/env bash
# Step 4 validation: prefetch the seeded injection sample, then run injections and nulls.
# Usage: scripts/run_injections.sh <selected.csv> <run_dir> [size] [workers] [seed]
# Quicklook processes are capped at 50 by the runner; keep workers + any other
# concurrent Quicklook jobs at or below 50 cores.
set -euo pipefail
source "$(dirname "$0")/limits.sh"

catalog=${1:?selected catalog CSV}
out=${2:?run directory}
size=${3:-50}
workers=${4:-24}
seed=${5:-80081}

mkdir -p "$out"
sample="$out/sample_targets.csv"
uv run python - "$catalog" "$size" "$seed" "$sample" <<'EOF'
import sys

import pandas as pd

from cbpsurvey.sensitivity.inject import draw_sample

catalog, size, seed, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
pd.DataFrame(draw_sample(catalog, size, seed), columns=["target", "mission"]).to_csv(out, index=False)
EOF
# Download with few archive threads so the workers never query MAST in a burst.
polite uv run --extra search cbps search fetch "$sample" --threads 2 \
    2>&1 | grep -v -E "^Downloading URL|UserWarning|warnings.warn" | tee -a "$out/run.log"
pinned "$workers" uv run --extra search cbps sensitivity inject "$catalog" --out "$out" --size "$size" \
    --workers "$workers" --seed "$seed" \
    2>&1 | grep -v -E "^Downloading URL|UserWarning|warnings.warn" | tee -a "$out/run.log"
uv run cbps sensitivity freeze "$out" --output config/thresholds.yaml | tee -a "$out/run.log"
