"""Compare real out-of-eclipse residual noise with the null's AR(1) noise across timescales.

null_flux draws lag-one correlated noise with the real residual's robust scatter
and lag-one correlation. If the real scatter is dominated by slow variability,
the AR(1) model moves that power to transit (hour) timescales. This prints the
robust RMS of both after binning to several timescales.

Usage:
  uv run --extra search python scripts/compare_null_noise.py <run_dir> <target> [<target> ...]
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from cbpsurvey.sensitivity.inject import (
    InjectionConfig,
    fast_noise,
    load_frame,
    slow_component,
)

BIN_HOURS = (0.5, 2.0, 6.0)
HIGH_PASS_DAYS = 1.0  # remove structure slower than this before comparing


def high_pass(time: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Subtract a running median over HIGH_PASS_DAYS (what a smooth trend model absorbs)."""
    cadence = np.median(np.diff(time))
    window = max(5, int(round(HIGH_PASS_DAYS / cadence)))
    smooth = pd.Series(values).rolling(window, center=True, min_periods=1).median().to_numpy()
    return values - smooth


def robust_rms(values: np.ndarray) -> float:
    values = values[np.isfinite(values)]
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def binned_rms(time: np.ndarray, values: np.ndarray, hours: float) -> float:
    keys = np.floor(time / (hours / 24)).astype(np.int64)
    order = np.argsort(keys)
    keys, values = keys[order], values[order]
    starts = np.flatnonzero(np.r_[True, np.diff(keys) != 0])
    means = np.add.reduceat(values, starts) / np.diff(np.r_[starts, len(values)])
    return robust_rms(means)


def ar1_noise(time: np.ndarray, scatter: float, rho: float, rng) -> np.ndarray:
    cadence = np.median(np.diff(time))
    noise = rng.normal(0, scatter, len(time))
    gaps = np.r_[True, np.diff(time) >= 1.5 * cadence]
    for i in range(1, len(time)):
        if not gaps[i]:
            noise[i] = rho * noise[i - 1] + np.sqrt(1 - rho**2) * noise[i]
    return noise


def compare(run_dir: str, target: str) -> None:
    from quicklook.circumbinary import search

    path = Path(run_dir, "injections", f"{target.replace(' ', '_')}.json")
    record = json.loads(path.read_text())
    config = InjectionConfig(**{**record["config"], "catalog": Path(record["config"]["catalog"])})
    prior, frame, sources = load_frame(target, record["mission"], config)
    base = frame.copy()
    search(base, sources, prior)
    time = base.time.to_numpy()
    residual = (base.normalized_input - base.binary_model).to_numpy()
    outside = np.isfinite(residual) & ~base.eclipse_mask.to_numpy()
    scatter = robust_rms(residual[outside])
    cadence = np.median(np.diff(time))
    pairs = outside[1:] & outside[:-1] & (np.diff(time) < 1.5 * cadence)
    clipped = np.clip(residual, -4 * scatter, 4 * scatter)
    rho = float(np.clip(np.corrcoef(clipped[:-1][pairs], clipped[1:][pairs])[0, 1], -0.95, 0.95))
    old = ar1_noise(time, scatter, rho, np.random.default_rng(0))
    slow = slow_component(time, residual, outside)
    fast = np.where(np.isfinite(residual), residual - slow, 0.0)
    new = slow + fast_noise(time, fast, outside, np.random.default_rng(0))
    print(f"\n{target}: total scatter {scatter * 1e3:.3f} ppt (rho {rho:.3f})")
    for label, noise in (("single-scale null", old), ("two-scale null", new)):
        report(label, time[outside], residual[outside], noise[outside])


def report(label: str, t: np.ndarray, real_all: np.ndarray, null_all: np.ndarray) -> None:
    print(f"  {label}")
    real_hp, null_hp = high_pass(t, real_all), high_pass(t, null_all)
    print("   bin     real_ppt  null_ppt  null/real | high-passed: real_ppt  null_ppt  null/real")
    for hours in BIN_HOURS:
        real = binned_rms(t, real_all, hours) * 1e3
        null = binned_rms(t, null_all, hours) * 1e3
        rhp = binned_rms(t, real_hp, hours) * 1e3
        nhp = binned_rms(t, null_hp, hours) * 1e3
        print(
            f"   {hours:>4.1f} h  {real:8.3f}  {null:8.3f}  {null / real:8.2f} |"
            f"              {rhp:8.3f}  {nhp:8.3f}  {nhp / rhp:8.2f}"
        )


def main(run_dir: str, *targets: str) -> None:
    for target in targets:
        compare(run_dir, target)


if __name__ == "__main__":
    main(*sys.argv[1:])
