"""Evaluate candidate criteria on the validation sample and freeze them (step 4).

Criteria are chosen from injections and simulated nulls only, before the
survey event list is inspected, and written to ``config/thresholds.yaml``.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

SNR_GRID = (7.0, 8.0, 9.0, 10.0, 12.0, 15.0)
DBIC_GRID = (10.0, 20.0, 40.0)
# Poisson 95% upper limit on the mean when zero events are observed.
ZERO_EVENT_UPPER_95 = 3.0


@dataclass(frozen=True)
class Criteria:
    snr_min: float
    delta_bic_min: float
    require_masked: bool
    exclude_eclipse_overlap: bool = True
    exclude_recurrent_contact: bool = True
    exclude_repeated_phase: bool = True
    # Reject a box that runs into a data gap: one side has no baseline.
    exclude_gap_overlap: bool = True

    def passes(self, event: dict) -> bool:
        if (event.get("snr") or 0) < self.snr_min:
            return False
        if (event.get("delta_bic_systematics") or 0) < self.delta_bic_min:
            return False
        if self.exclude_eclipse_overlap and event.get("eclipse_overlap"):
            return False
        if self.exclude_recurrent_contact and event.get("recurrent_contact"):
            return False
        if self.exclude_repeated_phase and event.get("repeated_phase"):
            return False
        if self.exclude_gap_overlap and overlaps_gap(event):
            return False
        masked = event.get("masked_detection") is not None or event.get("primary_pass") == "masked"
        return masked or not self.require_masked


def overlaps_gap(event: dict) -> bool:
    """The event's box reaches a data gap or edge (``dist_to_gap`` < half the duration)."""
    gap, duration = event.get("dist_to_gap"), event.get("duration")
    return gap is not None and duration is not None and gap < duration / 2


def require_gap_distances(trials: pd.DataFrame, nulls: list[dict]) -> None:
    """Fail closed: the gap-overlap veto cannot be validated on events without it."""
    events = [e for m in trials.get("matched", []) for e in m]
    events += [e for curve in nulls for e in curve["events"]]
    if any("dist_to_gap" not in e for e in events):
        raise ValueError(
            "Injection results predate the gap-overlap veto (events lack dist_to_gap); "
            "rerun the injections"
        )


def repeated_phase_flags(
    events: list[dict], period: float, reference: list[dict] = ()
) -> list[bool]:
    """Survey repeated-phase flag for ``events``, compared with each other and ``reference``.

    The same test as the survey funnel (``aggregate.flag_repeated_phase``), so
    null and injected events face the identical rejection chain.
    """
    from ..search.aggregate import flag_repeated_phase

    if not events or not np.isfinite(period):
        return [False] * len(events)
    pool = [*events, *reference]
    frame = pd.DataFrame(
        dict(
            target="x",
            t0=[e["t0"] for e in pool],
            binary_phase=[e["binary_phase"] for e in pool],
            duration=[e["duration"] for e in pool],
            binary_period_days=period,
        )
    )
    return flag_repeated_phase(frame).iloc[: len(events)].tolist()


def _tag(events: list[dict], period: float, reference: list[dict] = ()) -> list[dict]:
    flags = repeated_phase_flags(events, period, reference)
    return [dict(e, repeated_phase=bool(f)) for e, f in zip(events, flags, strict=True)]


def load_results(directory: Path) -> tuple[pd.DataFrame, list[dict], dict]:
    """Return (trials, null curves, metadata) from an injection run directory."""
    trials, nulls, failed, files, models = [], [], [], [], set()
    for path in sorted((Path(directory) / "injections").glob("*.json")):
        files.append(path)
        record = json.loads(path.read_text())
        if record["status"] != "ok":
            failed.append(record["target"])
            continue
        models.add(record.get("null_model", "single-scale-ar1"))
        days = record.get("baseline_days", np.nan)
        period = record.get("binary_period_days", np.nan)
        control = record.get("sham_events", [])
        for trial in record["trials"]:
            matched = _tag(trial["matched"], period, control)
            trials.append(dict(target=record["target"], **dict(trial, matched=matched)))
        for events in record["null_events"]:
            nulls.append(
                dict(target=record["target"], events=_tag(events, period), baseline_days=days)
            )
    if not files:
        raise ValueError(f"No injection results in {directory}")
    digest = hashlib.sha256(b"".join(p.read_bytes() for p in files)).hexdigest()
    if len(models) > 1:
        raise ValueError(f"Mixed null models in {directory}: {sorted(models)}; run renull")
    meta = dict(
        targets=len(files),
        failed=failed,
        results_sha256=digest,
        null_model=next(iter(models), None),
    )
    return pd.DataFrame(trials), nulls, meta


def evaluate(trials: pd.DataFrame, nulls: list[dict], criteria: Criteria) -> dict:
    eligible = trials[~trials.sham_match.astype(bool)]
    recovered = eligible.matched.map(lambda events: any(criteria.passes(e) for e in events))
    clear = ~eligible.edge.astype(bool)
    null_pass = sum(sum(criteria.passes(e) for e in curve["events"]) for curve in nulls)
    by_depth = (
        eligible.assign(recovered=recovered)
        .groupby(["duration_hours", "edge", "depth_ppt"])
        .recovered.mean()
        .round(3)
    )
    return dict(
        **asdict(criteria),
        trials=int(len(eligible)),
        recovery=float(recovered.mean()) if len(eligible) else 0.0,
        recovery_clear=float(recovered[clear].mean()) if clear.any() else 0.0,
        recovery_edge=float(recovered[~clear].mean()) if (~clear).any() else 0.0,
        null_curves=len(nulls),
        null_events_passing=int(null_pass),
        recovery_by_class={f"{d}h edge={e} {p}ppt": v for (d, e, p), v in by_depth.items()},
    )


def grid(trials: pd.DataFrame, nulls: list[dict]) -> list[dict]:
    return [
        evaluate(trials, nulls, Criteria(s, b, m))
        for s, b, m in product(SNR_GRID, DBIC_GRID, (False, True))
    ]


def choose(table: list[dict], max_null_events: int = 0) -> dict:
    """Highest clear-placement recovery with at most ``max_null_events`` null passes.

    Ties go to the stricter criteria (higher S/N, then higher BIC, then masked).
    """
    allowed = [row for row in table if row["null_events_passing"] <= max_null_events]
    if not allowed:
        raise ValueError("No criteria meet the null false-alarm limit")
    return max(
        allowed,
        key=lambda r: (
            round(r["recovery_clear"], 6),
            r["snr_min"],
            r["delta_bic_min"],
            r["require_masked"],
        ),
    )


def freeze(directory: Path, output: Path, max_null_events: int = 0) -> dict:
    trials, nulls, meta = load_results(directory)
    if trials.empty:
        raise ValueError("No completed injection trials")
    require_gap_distances(trials, nulls)
    table = grid(trials, nulls)
    (Path(directory) / "criteria_grid.json").write_text(json.dumps(table, indent=1))
    best = choose(table, max_null_events)
    curves = len(nulls)
    frozen = dict(
        criteria={k: best[k] for k in Criteria.__dataclass_fields__},
        rule=f"max clear-injection recovery with <= {max_null_events} passing null events",
        validation=dict(
            run=str(directory),
            **meta,
            trials=best["trials"],
            null_curves=curves,
            recovery=best["recovery"],
            recovery_clear=best["recovery_clear"],
            recovery_edge=best["recovery_edge"],
            null_events_passing=best["null_events_passing"],
            false_alarms_per_curve_upper95=(
                ZERO_EVENT_UPPER_95 / curves
                if best["null_events_passing"] == 0
                else best["null_events_passing"] / curves
            ),
            recovery_by_class=best["recovery_by_class"],
        ),
    )
    Path(output).write_text(yaml.safe_dump(frozen, sort_keys=False))
    return frozen


def load_criteria(path: Path) -> Criteria:
    data = yaml.safe_load(Path(path).read_text())
    return Criteria(**data["criteria"])
