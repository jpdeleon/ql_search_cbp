"""Apply frozen criteria, vet survivors and rank the candidate shortlist (step 5)."""

from __future__ import annotations

import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from ..search.lightcurves import cached_lightcurves
from ..search.runner import archive_path
from ..sensitivity.thresholds import Criteria
from .centroid import event_centroid
from .novelty import classify_event

KNOWN = {"known_cbp_host", "known_toi_event", "prior_survey_event"}
# Masked/residual depth ratios outside this range indicate detrending dependence.
DEPTH_RATIO_RANGE = (0.5, 2.0)
SHORTLIST_COLUMNS = (
    "rank",
    "priority",
    "score",
    "target",
    "tic",
    "kic",
    "ra_deg",
    "dec_deg",
    "mag",
    "event_id",
    "t0",
    "t0_err",
    "depth",
    "depth_err",
    "duration",
    "duration_err",
    "snr",
    "delta_bic_systematics",
    "binary_period_days",
    "binary_phase",
    "segment",
    "masked_confirmed",
    "depth_ratio_masked",
    "centroid_sigma",
    "crowdsap",
    "distinct_conjunctions",
    "period_min_days",
    "period_max_days",
    "orbit_hypothesis_periods",
    "novelty",
    "novelty_notes",
    "vetting_notes",
    "figures",
)


def funnel(events: pd.DataFrame, criteria: Criteria) -> tuple[pd.DataFrame, list[dict]]:
    """Return surviving events and the ordered rejection counts."""
    steps = [
        ("overlaps a stellar eclipse", events.eclipse_overlap.astype(bool)),
        ("contact-recurrent residual", events.recurrent_contact.astype(bool)),
        ("repeats at a fixed binary phase", events.repeated_phase.astype(bool)),
        ("coincides with events on other targets", events.common_time.astype(bool)),
        (f"S/N < {criteria.snr_min}", events.snr < criteria.snr_min),
        (
            f"delta-BIC < {criteria.delta_bic_min}",
            events.delta_bic_systematics < criteria.delta_bic_min,
        ),
    ]
    if criteria.exclude_gap_overlap:
        steps.append(("box runs into a data gap", events.dist_to_gap < events.duration / 2))
    if criteria.require_masked:
        steps.append(
            ("absent from eclipse-masked reduction", ~events.masked_confirmed.astype(bool))
        )
    keep = pd.Series(True, index=events.index)
    counts = [dict(step="all events", remaining=int(len(events)), rejected=0)]
    for label, reject in steps:
        rejected = keep & reject.fillna(False)
        keep &= ~rejected
        counts.append(dict(step=label, remaining=int(keep.sum()), rejected=int(rejected.sum())))
    return events[keep].copy(), counts


def distinct_conjunctions(times: np.ndarray, binary_period: float) -> int:
    """Events closer than one binary period belong to one planet conjunction."""
    if len(times) == 0:
        return 0
    ordered = np.sort(times)
    return int(1 + np.sum(np.diff(ordered) > binary_period))


def orbit_constraints(result: dict, event_index: int) -> dict:
    orbits = result.get("orbit_search", {})
    bounds = orbits.get("period_bounds_days") or [None, None]
    periods = sorted(
        round(h["period_days"], 2)
        for h in orbits.get("hypotheses", [])
        if any(m.get("event") == event_index for m in h.get("matches", []))
    )
    return dict(
        period_min_days=bounds[0],
        period_max_days=bounds[1],
        orbit_hypothesis_periods=";".join(map(str, periods[:5])),
    )


def score_event(row: dict) -> tuple[float, str, list[str]]:
    """Evidence score and follow-up priority, with the reasons behind them."""
    notes, score = [], float(row["snr"])
    if row["masked_confirmed"]:
        score *= 1.5
        notes.append("seen in both reductions")
    else:
        notes.append("residual reduction only")
    ratio = row.get("depth_ratio_masked")
    robust = (
        ratio is not None
        and np.isfinite(ratio)
        and (DEPTH_RATIO_RANGE[0] <= ratio <= DEPTH_RATIO_RANGE[1])
    )
    notes.append("depth robust to detrending" if robust else "depth depends on detrending")
    if row["distinct_conjunctions"] >= 2:
        score *= 1.3
        notes.append(f"{row['distinct_conjunctions']} distinct conjunctions")
    centroid_ok = row.get("centroid_ok")
    if centroid_ok is False:
        score *= 0.3
        notes.append(f"centroid shift {row['centroid_sigma']:.1f} sigma")
    elif centroid_ok is None:
        notes.append("no centroid coverage")
    if row.get("dist_to_gap", np.inf) < row["duration"]:
        score *= 0.7
        notes.append("within one duration of a data gap")
    checks = [row["masked_confirmed"], robust, centroid_ok is True]
    priority = "high" if all(checks) else ("medium" if sum(map(bool, checks)) >= 2 else "low")
    return round(score, 2), priority, notes


def extract_figures(archive: Path, event_index: int, out_dir: Path) -> str:
    out_dir.mkdir(parents=True, exist_ok=True)
    wanted = {
        f"events/{event_index + 1:04d}.png": "event.png",
        "eclipses.png": "eclipses.png",
        "lightcurve.png": "lightcurve.png",
    }
    written = []
    with zipfile.ZipFile(archive) as zf:
        for name, label in wanted.items():
            if name in zf.namelist():
                (out_dir / label).write_bytes(zf.read(name))
                written.append(str(out_dir / label))
    return ";".join(written)


def build_shortlist(
    run_dir: Path,
    criteria: Criteria,
    catalog: pd.DataFrame,
    refs: dict,
    cache_dir: Path,
    out_dir: Path,
) -> dict:
    run_dir, out_dir = Path(run_dir), Path(out_dir)
    events = pd.read_csv(run_dir / "events.csv")
    survivors, counts = funnel(events, criteria)
    hosts = catalog.set_index("target")
    rows = []
    for target, group in survivors.groupby("target"):
        host = hosts.loc[target].to_dict() if target in hosts.index else {}
        host["tic"] = host.get("tic")
        result = json.loads(zipfile.ZipFile(archive_path(run_dir, target)).read("search.json"))
        cached = cached_lightcurves(target, host.get("mission", "TESS"), cache_dir, None)
        files = cached[1] if cached else []
        n_conj = distinct_conjunctions(group.t0.to_numpy(), group.binary_period_days.iloc[0])
        for event in group.to_dict("records"):
            index = int(event["event_id"].rsplit("#", 1)[1]) - 1
            row = dict(
                event, **{k: host.get(k) for k in ("tic", "kic", "ra_deg", "dec_deg", "mag")}
            )
            row.update(distinct_conjunctions=n_conj)
            row.update(orbit_constraints(result, index))
            row.update(event_centroid(files, event["t0"], event["duration"]))
            row.update(classify_event(event, host, refs))
            row["score"], row["priority"], notes = score_event(row)
            row["vetting_notes"] = "; ".join(notes)
            figures = out_dir / "figures" / event["event_id"].replace(" ", "_").replace("#", "_")
            row["figures"] = extract_figures(archive_path(run_dir, target), index, figures)
            rows.append(row)
    table = pd.DataFrame(rows, columns=[*SHORTLIST_COLUMNS, "centroid_ok", "dist_to_gap"])
    known = table[table.novelty.isin(KNOWN)]
    new = table[~table.novelty.isin(KNOWN)].sort_values("score", ascending=False)
    new = new.assign(rank=np.arange(1, len(new) + 1))
    out_dir.mkdir(parents=True, exist_ok=True)
    new[list(SHORTLIST_COLUMNS)].to_csv(out_dir / "shortlist.csv", index=False)
    known[list(SHORTLIST_COLUMNS)].to_csv(out_dir / "known_recoveries.csv", index=False)
    summary = dict(
        criteria=criteria.__dict__,
        funnel=counts,
        candidates_after_criteria=int(len(table)),
        known_recoveries=int(len(known)),
        shortlist=int(len(new)),
        shortlist_by_priority=new.priority.value_counts().to_dict(),
        reference_tables={k: v for k, v in refs["manifest"].items()},
    )
    (out_dir / "shortlist_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    new[list(SHORTLIST_COLUMNS)].to_json(out_dir / "shortlist.json", orient="records", indent=1)
    return summary
