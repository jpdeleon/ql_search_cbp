"""Make Quicklook's red-noise scale fail closed.

``quicklook.single_event._box_snr`` divides each box depth by the larger of the
white-noise expectation and ``_red_scale``, the robust scatter of box depths at
that duration across the chunk. When fewer than 10 boxes fit (a long trial
duration in a short chunk), the pinned ``_red_scale`` returns 0.0 and the S/N
silently falls back to white noise, which on variable stars is tens of times
too small: 0.6-0.8 d noise dips then pass at S/N 40-70.

Here that case returns infinity instead, so the duration is not testable in
that chunk (S/N 0). The pinned Quicklook commit is not modified; the patch is
applied only for the duration of a search and recorded in every run.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import contextmanager
from types import ModuleType

import numpy as np

# Recorded in run and injection configs.
RED_SCALE_RULE = "fail-closed"
# Quicklook's own minimum number of box depths for a red-noise estimate.
MIN_BOXES = 10
MAD_TO_SIGMA = 1.4826


def fail_closed_red_scale(single_event: ModuleType) -> Callable:
    """``_red_scale`` that returns infinity when it cannot be measured."""

    def red_scale(time, csum, dur, cadence) -> float:
        full = np.arange(time[0], time[-1], max(dur / 2, cadence))
        depth, _ = single_event._box_depth(time, csum, full, dur, cadence)
        depth = depth[np.isfinite(depth)]
        if depth.size < MIN_BOXES:
            return np.inf
        return float(MAD_TO_SIGMA * np.median(np.abs(depth - np.median(depth))))

    return red_scale


@contextmanager
def fail_closed() -> Iterator[None]:
    """Apply the fail-closed red-noise scale to Quicklook searches in this block."""
    import quicklook.single_event as single_event

    original = single_event._red_scale
    single_event._red_scale = fail_closed_red_scale(single_event)
    try:
        yield
    finally:
        single_event._red_scale = original
