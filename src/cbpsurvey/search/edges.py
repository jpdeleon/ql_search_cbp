"""Exclude data near segment edges from Quicklook's search reductions.

Scattered-light and thermal ramps at the start and end of TESS orbits survive
Quicklook's 3-day biweight and dominate the null false alarms. wotan's own
``edge_cutoff`` does not help through Quicklook: its ``detrend`` interpolates
the trend back over the cut region, holding it constant to the ends, which
makes ramps worse. Instead the flattened flux is blanked within ``cutoff``
days of each segment edge (segments split as wotan splits them, at gaps
longer than half the window), so no event can be detected there.

The pinned Quicklook commit is not modified; the wrapper is applied only for
the duration of a search and recorded in every run configuration.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import contextmanager

import numpy as np

from .rednoise import fail_closed

# Data within this many days of a segment edge are not searched.
EDGE_CUTOFF_DAYS = 0.5


def edge_mask(time: np.ndarray, cutoff: float, gap: float) -> np.ndarray:
    """True within ``cutoff`` days of the start or end of each segment."""
    time = np.asarray(time, dtype=float)
    near = np.zeros(time.size, dtype=bool)
    if cutoff <= 0 or time.size == 0:
        return near
    finite = np.flatnonzero(np.isfinite(time))
    if finite.size == 0:
        return near
    t = time[finite]
    breaks = np.flatnonzero(np.diff(t) > gap) + 1
    for segment in np.split(np.arange(t.size), breaks):
        start, end = t[segment[0]], t[segment[-1]]
        close = (t[segment] - start < cutoff) | (end - t[segment] < cutoff)
        near[finite[segment]] = close
    return near


def trimmed_detrend(detrend: Callable, cutoff: float) -> Callable:
    """Wrap Quicklook's ``detrend`` so edge cadences come back as NaN."""

    def wrapped(time, flux, window: float, mask=None, edge_cutoff: float = 0.0):
        flat, trend = detrend(time, flux, window, mask=mask, edge_cutoff=0.0)
        near = edge_mask(time, cutoff, gap=window / 2)
        flat, trend = np.array(flat, dtype=float), np.array(trend, dtype=float)
        flat[near] = np.nan
        trend[near] = np.nan
        return flat, trend

    return wrapped


@contextmanager
def edge_cutoff(cutoff: float = EDGE_CUTOFF_DAYS) -> Iterator[None]:
    """Apply the edge cutoff to ``quicklook.circumbinary`` searches in this block."""
    import quicklook.circumbinary as circumbinary

    if cutoff <= 0:
        yield
        return
    original = circumbinary.detrend
    circumbinary.detrend = trimmed_detrend(original, cutoff)
    try:
        yield
    finally:
        circumbinary.detrend = original


def search_with_cutoff(cutoff: float) -> Callable:
    """Quicklook ``search`` with the edge cutoff and fail-closed red noise on every call."""
    import quicklook.circumbinary as circumbinary

    def search(frame, sources, prior):
        with edge_cutoff(cutoff), fail_closed():
            return circumbinary.search(frame, sources, prior)

    return search
