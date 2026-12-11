"""Collect per-target Quicklook results into survey tables with survey-level flags."""

from __future__ import annotations

import json
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

# Events in this many distinct targets at the same time suggest a spacecraft systematic.
COMMON_TIME_MIN_TARGETS = 3
# Minimum phase window (fraction of the binary period) for repeated-phase matching.
MIN_PHASE_WINDOW = 0.005

EVENT_FIELDS = (
    "t0",
    "duration",
    "depth",
    "snr",
    "delta_bic_null",
    "delta_bic_systematics",
    "dist_to_gap",
    "n_in",
    "primary_pass",
    "raw_depth",
    "comparison_depth",
    "comparison_points",
    "binary_phase",
    "eclipse_overlap",
    "recurrent_contact",
    "exposure_days",
)
FIT_FIELDS = (
    "period_days",
    "epoch_bjd",
    "secondary_phase",
    "eccentricity",
    "omega_deg",
    "radius_sum_over_a",
    "radius_ratio",
    "inclination_deg",
    "flux_ratio",
)


def read_status(run_dir: Path) -> pd.DataFrame:
    records = [json.loads(p.read_text()) for p in sorted((run_dir / "status").glob("*.json"))]
    if not records:
        raise ValueError(f"No status files in {run_dir / 'status'}")
    return pd.DataFrame(records).drop(columns=["traceback"], errors="ignore")


def read_archive(path: Path) -> dict:
    with zipfile.ZipFile(path) as archive:
        return json.loads(archive.read("search.json"))


def event_rows(result: dict) -> list[dict]:
    fit = result["binary_fit"]
    rows = []
    for i, event in enumerate(result["events"], 1):
        local = event.get("local_fit") or {}
        source = result["sources"][event["source"]]
        rows.append(
            dict(
                target=result["target"],
                event_id=f"{result['target']}#{i}",
                **{k: event.get(k) for k in EVENT_FIELDS},
                t0_local=local.get("t0"),
                t0_err=local.get("t0_err"),
                duration_err=local.get("duration_err"),
                depth_err=local.get("depth_err"),
                masked_confirmed=event.get("masked_detection") is not None
                or event.get("primary_pass") == "masked",
                mission=source["mission"],
                segment=source["segment"],
                binary_period_days=fit["period_days"],
            )
        )
    return rows


def flag_repeated_phase(events: pd.DataFrame, *, shorter_duration: bool = False) -> pd.Series:
    """True where another event of the same target sits at the same binary phase.

    A real planet transit should not recur at a fixed binary phase in
    different binary cycles; eclipse-model residuals do.
    """
    flags = pd.Series(False, index=events.index)
    for _, group in events.groupby("target"):
        if len(group) < 2:
            continue
        phase = group.binary_phase.to_numpy()
        period = group.binary_period_days.to_numpy()
        cycle = np.floor((group.t0.to_numpy() - group.t0.min()) / period + phase)
        window = np.maximum(group.duration.to_numpy() / period, MIN_PHASE_WINDOW)
        dphase = np.abs((phase[:, None] - phase[None, :] + 0.5) % 1 - 0.5)
        combine = np.minimum if shorter_duration else np.maximum
        close = (dphase < combine(window[:, None], window[None, :])) & (
            cycle[:, None] != cycle[None, :]
        )
        flags.loc[group.index] = close.any(axis=1)
    return flags


def count_common_time(events: pd.DataFrame) -> pd.Series:
    """Number of other targets with an event overlapping each event in time."""
    t0 = events.t0.to_numpy()
    half = events.duration.to_numpy() / 2
    target = events.target.to_numpy()
    order = np.argsort(t0)
    counts = np.zeros(len(events), int)
    max_half = half.max() if len(half) else 0.0
    for rank, i in enumerate(order):
        others = set()
        for j in order[rank + 1 :]:
            if t0[j] - t0[i] > half[i] + max_half:
                break
            if abs(t0[j] - t0[i]) <= half[i] + half[j] and target[j] != target[i]:
                others.add(target[j])
        for j in order[:rank][::-1]:
            if t0[i] - t0[j] > half[i] + max_half:
                break
            if abs(t0[j] - t0[i]) <= half[i] + half[j] and target[j] != target[i]:
                others.add(target[j])
        counts[i] = len(others)
    return pd.Series(counts, index=events.index)


def collect(run_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (targets, events) tables for a run directory."""
    run_dir = Path(run_dir)
    targets = read_status(run_dir)
    fits, events = [], []
    for row in targets[targets.status == "ok"].itertuples():
        result = read_archive(run_dir / row.archive)
        fit = result["binary_fit"]
        fits.append(dict(target=row.target, **{f"fit_{k}": fit.get(k) for k in FIT_FIELDS}))
        events.extend(event_rows(result))
    if fits:
        targets = targets.merge(pd.DataFrame(fits), on="target", how="left")
    events = pd.DataFrame(events)
    if events.empty:
        return targets, events
    events["repeated_phase"] = flag_repeated_phase(events)
    events["common_time_targets"] = count_common_time(events)
    events["common_time"] = events.common_time_targets >= COMMON_TIME_MIN_TARGETS - 1
    events["depth_ratio_masked"] = events.comparison_depth / events.depth
    events["clean"] = ~(
        events.eclipse_overlap.astype(bool)
        | events.recurrent_contact.astype(bool)
        | events.repeated_phase
        | events.common_time
    )
    return targets, events


def summarize(run_dir: Path, targets: pd.DataFrame, events: pd.DataFrame) -> dict:
    config_path = Path(run_dir) / "run_config.json"
    failed = targets[targets.status != "ok"]
    summary = dict(
        run_config=json.loads(config_path.read_text()) if config_path.exists() else None,
        quicklook=sorted(targets.quicklook.dropna().unique().tolist()),
        targets_attempted=int(len(targets)),
        targets_searched=int((targets.status == "ok").sum()),
        failures_by_error=dict(Counter(failed.get("error", pd.Series(dtype=str)).fillna(""))),
        events_total=int(len(events)),
    )
    if not events.empty:
        summary.update(
            events_masked_confirmed=int(events.masked_confirmed.sum()),
            events_eclipse_overlap=int(events.eclipse_overlap.astype(bool).sum()),
            events_repeated_phase=int(events.repeated_phase.sum()),
            events_common_time=int(events.common_time.sum()),
            events_clean=int(events.clean.sum()),
            targets_with_clean_events=int(events[events.clean].target.nunique()),
        )
    return summary


def write_tables(run_dir: Path) -> list[Path]:
    run_dir = Path(run_dir)
    targets, events = collect(run_dir)
    paths = [run_dir / "targets.csv", run_dir / "events.csv", run_dir / "summary.json"]
    targets.to_csv(paths[0], index=False)
    events.to_csv(paths[1], index=False)
    paths[2].write_text(json.dumps(summarize(run_dir, targets, events), indent=2, default=str))
    return paths
