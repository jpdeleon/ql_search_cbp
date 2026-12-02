"""Test whether null light curves pick up edge artifacts from double detrending.

Quicklook divides each chunk by a centered 3-day rolling median (min_periods=1),
so near data edges the trend T lags the data. A null built as T * (model + noise)
is detrended again, leaving T / rollmed(T) - 1: a smooth bias that grows at edges.
This script reproduces Quicklook's trend step and reports that bias at the
null false-alarm times and versus distance from the nearest edge.

Usage: uv run --extra search python scripts/diagnose_null_edges.py <run_dir> <target> [t0 ...]
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from cbpsurvey.sensitivity.inject import InjectionConfig, load_frame

GAP_DAYS = 0.5  # Quicklook splits chunks at gaps longer than this
WINDOW_DAYS = 3.0  # Quicklook rolling-median window


def rolling_trend(values: np.ndarray, exposure_days: float) -> np.ndarray:
    window = max(5, round(WINDOW_DAYS / exposure_days))
    return pd.Series(values).rolling(window, center=True, min_periods=1).median().to_numpy()


def chunk_indices(frame: pd.DataFrame) -> list[np.ndarray]:
    time = frame.time.to_numpy()
    chunks = []
    for _, group in frame.groupby("source"):
        idx = group.index.to_numpy()
        for part in np.split(idx, np.where(np.diff(time[idx]) > GAP_DAYS)[0] + 1):
            if len(part) >= 20:
                chunks.append(part)
    return chunks


def double_detrend_bias(frame: pd.DataFrame, sources: list[dict]) -> pd.DataFrame:
    """Per cadence: bias T/rollmed(T) - 1 and distance to the chunk edge (days)."""
    time, flux = frame.time.to_numpy(), frame.flux.to_numpy()
    exposure = np.array([s["exposure_days"] for s in sources])[frame.source]
    bias = np.full(len(time), np.nan)
    edge = np.full(len(time), np.nan)
    for idx in chunk_indices(frame):
        trend = rolling_trend(flux[idx], exposure[idx[0]])
        bias[idx] = trend / rolling_trend(trend, exposure[idx[0]]) - 1
        edge[idx] = np.minimum(time[idx] - time[idx[0]], time[idx[-1]] - time[idx])
    return pd.DataFrame(dict(time=time, bias_ppt=bias * 1e3, edge_days=edge))


def main(run_dir: str, target: str, *t0s: str) -> None:
    record = json.loads(Path(run_dir, "injections", f"{target.replace(' ', '_')}.json").read_text())
    config = InjectionConfig(**{**record["config"], "catalog": Path(record["config"]["catalog"])})
    _, frame, sources = load_frame(target, record["mission"], config)
    table = double_detrend_bias(frame.reset_index(drop=True), sources)
    near = table.edge_days < 1.0
    print(f"{target}: {len(table)} cadences")
    for label, rows in (("within 1 d of edge", table[near]), ("interior", table[~near])):
        print(
            f"  {label:>18}: |bias| median {rows.bias_ppt.abs().median():.3f} ppt, "
            f"99th pct {rows.bias_ppt.abs().quantile(0.99):.3f} ppt, "
            f"min {rows.bias_ppt.min():.3f} ppt"
        )
    for value in map(float, t0s):
        window = table[(table.time - value).abs() < 0.25]
        if len(window):
            print(
                f"  t0={value:.3f}: mean bias {window.bias_ppt.mean():+.3f} ppt, "
                f"edge distance {window.edge_days.min():.2f} d"
            )


if __name__ == "__main__":
    main(*sys.argv[1:])
