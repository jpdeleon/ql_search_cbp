"""Remove coherent sinusoids before searching a strongly variable light curve.

Quicklook fits only the eclipses and then applies a 3-day biweight, which
leaves pulsations, spots and ellipsoidal variations faster than a few days in
the residuals. On such stars the red-noise scale is so large that no transit
passes. Here a first search provides the eclipse mask and binary period, a sum
of sinusoids is fitted to the out-of-eclipse points of each sector and removed,
and the search is repeated. The raw aperture flux gets its own fit, so a dip
made by the pipeline correction still shows as absent from the raw data.

Use it only on targets flagged as variable: on quiet stars it gains nothing.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

MAX_TERMS = 10
MIN_AMPLITUDE_SNR = 8.0
CLIP_SIGMA = 3.0
# Periods from 2 hours to 6 days, in cycles per day.
FREQUENCY_MIN, FREQUENCY_MAX = 1 / 6.0, 12.0
BINARY_HARMONICS = (1, 2, 3, 4)
MIN_POINTS = 500
# Frequency grid step as a fraction of 1 / time span.
GRID_STEP = 0.2


def _design(time: np.ndarray, frequencies: list[float]) -> np.ndarray:
    """Offset, slope and one sine and cosine per frequency."""
    columns = [np.ones_like(time), time]
    for frequency in frequencies:
        phase = 2 * np.pi * frequency * time
        columns += [np.sin(phase), np.cos(phase)]
    return np.array(columns).T


def _fit(time, values, keep, frequencies) -> np.ndarray:
    return np.linalg.lstsq(_design(time[keep], frequencies), values[keep], rcond=None)[0]


def _unclipped(residual: np.ndarray, use: np.ndarray) -> np.ndarray:
    """Points to fit: dips are clipped harder than brightenings, to spare transits."""
    sigma = 1.4826 * np.median(np.abs(residual[use] - np.median(residual[use])))
    return use & (residual > -CLIP_SIGMA * sigma) & (residual < 2 * CLIP_SIGMA * sigma)


def _next_frequency(time: np.ndarray, residual: np.ndarray) -> float | None:
    """Strongest periodogram peak if it stands well above the typical amplitude."""
    grid = np.arange(FREQUENCY_MIN, FREQUENCY_MAX, GRID_STEP / np.ptp(time))
    power = LombScargle(time, residual, normalization="psd").power(grid)
    amplitude = 2 * np.sqrt(np.abs(power) / time.size)
    best = int(np.argmax(amplitude))
    if amplitude[best] < MIN_AMPLITUDE_SNR * np.median(amplitude):
        return None
    return float(grid[best])


def sine_model(
    time: np.ndarray, flux: np.ndarray, outside: np.ndarray, binary_period: float
) -> np.ndarray:
    """Sinusoidal part, in relative flux, of one sector.

    Fitted on the finite ``outside``-eclipse points. Binary harmonics are
    always included; further frequencies are added strongest first. Offset and
    slope are fitted but not returned, so they stay for the search to detrend.
    """
    time, flux = np.asarray(time, dtype=float), np.asarray(flux, dtype=float)
    use = np.asarray(outside, dtype=bool) & np.isfinite(flux)
    if use.sum() < MIN_POINTS:
        return np.zeros(time.size)
    centered = time - time[use].mean()
    values = flux / np.median(flux[use]) - 1
    frequencies = [
        k / binary_period
        for k in BINARY_HARMONICS
        if FREQUENCY_MIN <= k / binary_period <= FREQUENCY_MAX
    ]
    keep = use
    for _ in range(MAX_TERMS):
        residual = values - _design(centered, frequencies) @ _fit(
            centered, values, keep, frequencies
        )
        keep = _unclipped(residual, use)
        found = _next_frequency(centered[keep], residual[keep])
        if found is None:
            break
        frequencies = [*frequencies, found]
    coefficients = _fit(centered, values, keep, frequencies)
    return _design(centered, frequencies)[:, 2:] @ coefficients[2:]


def remove_sinusoids(
    frame: pd.DataFrame, outside: np.ndarray, binary_period: float
) -> dict[str, np.ndarray]:
    """New ``flux`` and ``raw_flux`` columns, and the model removed from ``flux``."""
    time = frame.time.to_numpy(float)
    source = frame.source.to_numpy()
    outside = np.asarray(outside, dtype=bool)
    columns = {name: frame[name].to_numpy(float).copy() for name in ("flux", "raw_flux")}
    removed = np.zeros(time.size)
    for label in np.unique(source):
        idx = np.flatnonzero(source == label)
        for name, values in columns.items():
            model = sine_model(time[idx], values[idx], outside[idx], binary_period)
            values[idx] -= model * np.nanmedian(values[idx])
            if name == "flux":
                removed[idx] = model
    return dict(columns, sine_model=removed)


def prewhitened(search: Callable) -> Callable:
    """Wrap a Quicklook ``search`` so it runs again with sinusoids removed.

    Like ``search`` itself it writes its columns into ``frame``; ``flux`` and
    ``raw_flux`` are the whitened values and ``sine_model`` what was removed.
    """

    def run(frame, sources, prior):
        first = frame.copy()
        first_fit, _ = search(first, sources, prior)
        outside = ~first.eclipse_mask.to_numpy(bool)
        for name, values in remove_sinusoids(frame, outside, first_fit["period_days"]).items():
            frame[name] = values
        fit, events = search(frame, sources, prior)
        return dict(fit, first_pass_period_days=first_fit["period_days"]), events

    return run
