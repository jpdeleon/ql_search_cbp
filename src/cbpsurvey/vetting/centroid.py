"""Flux-weighted centroid motion during an event (target-pixel proxy, step 5).

A dip on a blended neighbor moves the photocenter during the event. Using
the mission light-curve centroid columns, the in-event centroid is compared
with a linear fit to the adjacent baseline.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits

# Shift significance above which the source of the dip is in doubt.
CENTROID_SIGMA_LIMIT = 3.0
MIN_POINTS = 5


def read_centroids(path: Path) -> dict:
    with fits.open(path, memmap=False) as hdus:
        header = hdus[0].header.copy()
        header.update(hdus[1].header)
        data = hdus[1].data
        reference = header.get("BJDREFI", 2454833) + header.get("BJDREFF", 0.0)
        return dict(
            time=np.asarray(data["TIME"], float) + reference,
            x=np.asarray(data["MOM_CENTR1"], float),
            y=np.asarray(data["MOM_CENTR2"], float),
            quality=np.asarray(data["QUALITY"], int),
            crowdsap=header.get("CROWDSAP"),
        )


def centroid_shift(curve: dict, t0: float, duration: float) -> dict | None:
    """Return the shift (pixels) and its significance, or None without coverage."""
    t = curve["time"]
    good = np.isfinite(t + curve["x"] + curve["y"]) & (curve["quality"] == 0)
    dt = t - t0
    inside = good & (np.abs(dt) <= duration / 2)
    flank = good & (np.abs(dt) > duration / 2) & (np.abs(dt) <= 1.5 * duration)
    if inside.sum() < MIN_POINTS or flank.sum() < 2 * MIN_POINTS:
        return None
    shifts, sigmas = [], []
    for axis in ("x", "y"):
        values = curve[axis]
        coeff = np.polyfit(dt[flank], values[flank], 1)
        residual = values[flank] - np.polyval(coeff, dt[flank])
        scatter = 1.4826 * np.median(np.abs(residual - np.median(residual)))
        shift = np.mean(values[inside] - np.polyval(coeff, dt[inside]))
        shifts.append(shift)
        sigmas.append(max(scatter, 1e-6) / np.sqrt(inside.sum()))
    significance = float(np.hypot(shifts[0] / sigmas[0], shifts[1] / sigmas[1]))
    return dict(
        centroid_shift_pix=float(np.hypot(*shifts)),
        centroid_sigma=significance,
        centroid_ok=significance < CENTROID_SIGMA_LIMIT,
        crowdsap=curve["crowdsap"],
    )


def event_centroid(files: list[Path], t0: float, duration: float) -> dict:
    for path in files:
        result = centroid_shift(read_centroids(path), t0, duration)
        if result is not None:
            return result
    return dict(centroid_shift_pix=None, centroid_sigma=None, centroid_ok=None, crowdsap=None)
