"""Regression checks on the experimental detector's sparse and variable-noise limits."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest


def test_local_noise_retains_guard_and_white_floor():
    se = pytest.importorskip("quicklook.single_event")
    spec = importlib.util.spec_from_file_location(
        "experiment_detector",
        Path(__file__).resolve().parents[1] / "benchmarks/detector_validation/detector.py",
    )
    detector = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(detector)
    time = np.arange(600) / 100
    rng = np.random.default_rng(8321)
    flux = 1 + rng.normal(0, 0.002, len(time))
    cs = np.r_[0.0, np.cumsum(flux)]
    grid = np.array([2.7, 3.0, 3.4])
    # The white floor bounds the absolute score at every testable center.
    d, weight = se._box_depth(time, cs, grid, 0.12, 0.01)
    score = detector.local_snr(time, cs, grid, 0.12, 0.01, 0.002)
    assert np.isfinite(score).all()
    assert np.all(abs(score) <= abs(d) / (0.002 * np.sqrt(weight)) + 1e-10)
    sparse = detector.local_snr(time, cs, grid, 1.6, 0.01, 0.002)
    assert np.nanmax(abs(sparse)) == 0
