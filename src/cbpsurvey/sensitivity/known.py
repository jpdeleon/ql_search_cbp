"""Blind recovery of published circumbinary transits (step 4, positive controls).

The search runs with binary information only. Afterwards its events are
compared with published transit windows: a window is *covered* when the
light curve has cadences on both sides of the published center, and
*recovered* when an event center falls within half the event (or published)
duration plus the timing uncertainty.
"""

from __future__ import annotations

import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from ..search.runner import archive_path

REFERENCE = Path(__file__).resolve().parents[3] / "benchmarks" / "published_transits.csv"
# A window counts as covered with this many cadences within COVER_HALF_WIDTH on each side.
COVER_MIN_CADENCES = 3
COVER_HALF_WIDTH_DAYS = 0.15
# Matching slack added to half the duration (days): timing rounding and TTV-free offsets.
MATCH_SLACK_DAYS = 0.05
DEFAULT_DURATION_HOURS = 6.0

BENCHMARKS = {
    # target: (mission, segments) - Kepler limited to the published Q4-Q8 analysis span.
    "KIC 8572936": ("Kepler", (4, 5, 6, 7, 8)),
    "KIC 9837578": ("Kepler", (4, 5, 6, 7, 8)),
    "TIC 260128333": ("TESS", None),
}


def load_reference(path: Path = REFERENCE) -> pd.DataFrame:
    table = pd.read_csv(path)
    required = {"system", "target", "star", "t0_bjd", "t0_err_days", "duration_hours"}
    missing = required - set(table.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    return table


def covered(time: np.ndarray, center: float) -> bool:
    before = np.sum((time >= center - COVER_HALF_WIDTH_DAYS) & (time < center))
    after = np.sum((time > center) & (time <= center + COVER_HALF_WIDTH_DAYS))
    return min(before, after) >= COVER_MIN_CADENCES


def score_target(
    reference: pd.DataFrame, events: list[dict], time: np.ndarray, criteria=None
) -> dict:
    """Match one target's events to its published windows.

    With frozen ``criteria`` the matched event must also pass them for
    ``recovered_passing``, and extra events are counted after the cut.
    """
    rows, used = [], set()
    for ref in reference.itertuples():
        hours = ref.duration_hours if pd.notna(ref.duration_hours) else DEFAULT_DURATION_HOURS
        is_covered = covered(time, ref.t0_bjd)
        best = None
        for i, event in enumerate(events):
            half = max(event["duration"], hours / 24) / 2
            offset = abs(event["t0"] - ref.t0_bjd)
            if offset <= half + ref.t0_err_days + MATCH_SLACK_DAYS and (
                best is None or offset < best[1]
            ):
                best = (i, offset)
        if best is not None:
            used.add(best[0])
        rows.append(
            dict(
                system=ref.system,
                target=ref.target,
                star=ref.star,
                t0_bjd=ref.t0_bjd,
                covered=is_covered,
                recovered=best is not None,
                offset_hours=None if best is None else round(best[1] * 24, 2),
                event_snr=None if best is None else events[best[0]]["snr"],
                passes_criteria=(
                    None if best is None or criteria is None else criteria.passes(events[best[0]])
                ),
            )
        )
    extras = [e for i, e in enumerate(events) if i not in used]
    windows = pd.DataFrame(rows)
    return dict(
        windows=windows,
        covered=int(windows.covered.sum()),
        recovered=int((windows.covered & windows.recovered).sum()),
        extra_events=len(extras),
        extra_in_eclipse=sum(bool(e.get("eclipse_overlap")) for e in extras),
        recovered_passing=(
            None
            if criteria is None
            else int((windows.covered & windows.passes_criteria.eq(True)).sum())
        ),
        extra_passing=None if criteria is None else sum(criteria.passes(e) for e in extras),
    )


def read_run_target(run_dir: Path, target: str) -> tuple[list[dict], np.ndarray]:
    import json

    with zipfile.ZipFile(archive_path(run_dir, target)) as archive:
        result = json.loads(archive.read("search.json"))
        curve = pd.read_csv(io.BytesIO(archive.read("lightcurve.csv")), usecols=["time"])
    return result["events"], curve.time.to_numpy()


def score_run(
    run_dir: Path, reference: pd.DataFrame | None = None, criteria=None
) -> tuple[pd.DataFrame, list]:
    """Score every benchmark target present in ``run_dir``."""
    reference = load_reference() if reference is None else reference
    windows, summary = [], []
    for target, group in reference.groupby("target"):
        if not archive_path(run_dir, target).exists():
            continue
        events, time = read_run_target(run_dir, target)
        result = score_target(group, events, time, criteria)
        windows.append(result.pop("windows"))
        summary.append(dict(target=target, system=group.system.iloc[0], **result))
    if not windows:
        raise ValueError(f"No benchmark archives in {run_dir}")
    return pd.concat(windows, ignore_index=True), summary
