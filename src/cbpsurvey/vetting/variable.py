"""Select the strongly variable targets of a run, for a pre-whitened second pass."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ..search.runner import archive_path
from .shortlist import STRONG_VARIABILITY_RATIO, variability_ratio


def variable_selection(run_dir: Path, catalog: Path, out: Path) -> int:
    """Write the selection rows whose searched light curve is strongly variable."""
    rows = pd.read_csv(catalog, dtype={"target": str})
    ratios = np.array([variability_ratio(archive_path(run_dir, t)) for t in rows.target])
    flagged = rows[ratios > STRONG_VARIABILITY_RATIO]
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    flagged.to_csv(out, index=False, float_format="%.10g")
    return len(flagged)
