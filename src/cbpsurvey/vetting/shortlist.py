"""Apply frozen criteria, vet survivors and rank the candidate shortlist (step 5)."""

from __future__ import annotations

import json
import zipfile
from pathlib import Path
from typing import NamedTuple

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
# Deeper dips are implausible for a planet in the binary's combined light and
# go to a separate list of possible tertiary (stellar) eclipses.
MAX_PLANET_DEPTH = 0.030
# Strict periodicity: at least this many events, all within this many days of
# a linear ephemeris whose period is below the circumbinary stability limit.
MIN_PERIODIC_EVENTS = 3
PERIOD_TOLERANCE_DAYS = 0.05
PERIOD_SEARCH_FRACTION = 0.005
PERIOD_GRID_POINTS = 20001
# A "binary" period within this fraction of 1/2, 1 or 2 times a TOI period on
# the same star is a planet's transit period: the target is not an EB.
PLANET_PERIOD_TOLERANCE = 0.01
PLANET_PERIOD_RATIOS = (0.5, 1.0, 2.0)
# Only confirmed or known planets: candidate and false-positive TOIs on these
# targets are mostly the eclipsing binary itself, first flagged as a transit.
PLANET_DISPOSITIONS = ("CP", "KP")
# Events closer than this (or two durations) belong to one conjunction.
CONJUNCTION_MERGE_DAYS = 1.0
# A dip outside the fitted eclipses that is at least this fraction of the
# model's deepest eclipse, with a duration in ECLIPSE_DURATION_RATIO of it, is
# the binary's own eclipse left unmodeled (a wrong period, epoch or
# eccentricity): every event on that target is suspect, the dip itself included.
UNMODELED_ECLIPSE_FRACTION = 0.5
ECLIPSE_DURATION_RATIO = (1 / 3, 3.0)
# In-eclipse model cadences further apart than this belong to different eclipses.
ECLIPSE_GROUP_GAP_DAYS = 0.3
# Sub-threshold events within this depth ratio of a candidate join its
# strict-periodicity test (a secondary eclipse left by a wrong binary period).
SIMILAR_DEPTH_RANGE = (0.5, 2.0)
# Events within SIMILAR_DEPTH_RANGE and this duration ratio of a candidate are
# look-alikes: their train is tested even where they overlap the model eclipses
# (a blended binary, or a model whose eclipses sit at the wrong times).
SIMILAR_DURATION_RATIO = (2 / 3, 1.5)
# A dip whose raw-aperture depth is below this fraction of the detected depth
# was made by the light-curve correction or the detrending, not by the star.
MIN_RAW_DEPTH_FRACTION = 0.25
# Out-of-eclipse scatter after detrending, over the point-to-point noise: above
# this, pulsations, spots or phase-curve modulation survive into the search.
# A flag, not a rejection.
STRONG_VARIABILITY_RATIO = 5.0
# Cadences further apart than this are not used for the point-to-point noise.
MAX_NEIGHBOR_GAP_DAYS = 0.1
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
    "variability_ratio",
    "distinct_conjunctions",
    "period_min_days",
    "period_max_days",
    "orbit_hypothesis_periods",
    "novelty",
    "novelty_notes",
    "vetting_notes",
    "figures",
)


# Event columns the rejection funnel and ranking read.
EVENT_COLUMNS = (
    "target",
    "event_id",
    "t0",
    "duration",
    "depth",
    "snr",
    "delta_bic_systematics",
    "dist_to_gap",
    "eclipse_overlap",
    "recurrent_contact",
    "repeated_phase",
    "common_time",
    "masked_confirmed",
    "binary_period_days",
)


def read_events(path: Path) -> pd.DataFrame:
    """Events table; a run with no events at all has no header and gives an empty table."""
    try:
        return pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=list(EVENT_COLUMNS))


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
    ratio = row.get("variability_ratio", np.nan)
    if ratio > STRONG_VARIABILITY_RATIO:
        score *= 0.7
        notes.append(f"strong variability ({ratio:.0f}x point noise)")
        priority = "medium" if priority == "high" else priority
    return round(score, 2), priority, notes


def strict_period(times: np.ndarray, period_min: float, duration: float) -> float | None:
    """Period of a strictly periodic event train faster than ``period_min``, else None.

    A circumbinary planet cannot orbit faster than the stability limit, and its
    transits are not strictly periodic; a train that is both points to a
    background eclipsing binary. Events of one conjunction (closer than
    CONJUNCTION_MERGE_DAYS or two durations) are merged first, and the trial
    periods span the uncertainty of the shortest spacing.
    """
    t = np.sort(np.asarray(times, dtype=float))
    if t.size:
        t = t[np.r_[True, np.diff(t) > max(2 * duration, CONJUNCTION_MERGE_DAYS)]]
    if t.size < MIN_PERIODIC_EVENTS or not np.isfinite(period_min):
        return None
    shortest = float(np.min(np.diff(t)))
    if shortest >= period_min:
        return None
    trial = shortest * np.linspace(
        1 - PERIOD_SEARCH_FRACTION, 1 + PERIOD_SEARCH_FRACTION, PERIOD_GRID_POINTS
    )
    offsets = t - t[0]
    cycles = np.round(offsets[None, :] / trial[:, None])
    residual = offsets[None, :] - cycles * trial[:, None]
    residual -= residual.mean(axis=1, keepdims=True)
    worst = np.abs(residual).max(axis=1)
    best = int(np.argmin(worst))
    return float(trial[best]) if worst[best] < PERIOD_TOLERANCE_DAYS else None


class ModelEclipse(NamedTuple):
    """Depth and first-to-last-contact duration (days) of the model's deepest eclipse."""

    depth: float
    duration: float


def eclipse_like_event(events: pd.DataFrame, eclipse: ModelEclipse) -> str | None:
    """Reason if an event outside the fitted eclipses looks like the binary's eclipse.

    ``events`` are all of one target's events at any S/N, so a candidate can be
    its own evidence: a dip as deep and as long as the binary's eclipse, where
    the model predicts none, is that eclipse at a wrong ephemeris.
    """
    depth, duration = eclipse
    if events.empty or not (np.isfinite(depth) and depth > 0 and np.isfinite(duration)):
        return None
    outside = events[~events.eclipse_overlap.astype(bool)]
    ratio = outside.duration / duration
    like = outside[
        (outside.depth >= UNMODELED_ECLIPSE_FRACTION * depth)
        & ratio.between(*ECLIPSE_DURATION_RATIO)
    ]
    if like.empty:
        return None
    worst = like.loc[like.depth.idxmax()]
    return (
        f"binary model misses an eclipse: {worst.event_id} is {worst.depth * 1e3:.0f} ppt, "
        f"{worst.duration * 24:.1f} h outside the fitted eclipses "
        f"(model eclipse {depth * 1e3:.0f} ppt, {duration * 24:.1f} h)"
    )


def periodicity_times(group: pd.DataFrame, events: pd.DataFrame | None) -> np.ndarray:
    """Candidate times plus the target's other out-of-eclipse events of similar depth."""
    times = group.t0.to_numpy(dtype=float)
    if events is None or events.empty:
        return times
    target = events[(events.target == group.target.iloc[0]) & ~events.eclipse_overlap.astype(bool)]
    ratio = target.depth / float(group.depth.median())
    similar = target[ratio.between(*SIMILAR_DEPTH_RANGE)]
    return np.unique(np.r_[times, similar.t0.to_numpy(dtype=float)])


def lookalike_times(event: pd.Series, events: pd.DataFrame | None) -> np.ndarray:
    """Times of the target's events shaped like ``event``, in or out of model eclipses."""
    if events is None or events.empty:
        return np.array([float(event.t0)])
    target = events[events.target == event.target]
    like = target[
        (target.depth / float(event.depth)).between(*SIMILAR_DEPTH_RANGE)
        & (target.duration / float(event.duration)).between(*SIMILAR_DURATION_RATIO)
    ]
    return np.unique(np.r_[float(event.t0), like.t0.to_numpy(dtype=float)])


def periodic_reasons(table: pd.DataFrame, events: pd.DataFrame | None) -> pd.Series:
    """Reason per candidate on a strictly periodic train below the stability limit, else ""."""
    reasons = pd.Series("", index=table.index, dtype=object)
    for _, group in table.groupby("target"):
        period_min = float(group.period_min_days.iloc[0])
        shared = strict_period(
            periodicity_times(group, events), period_min, float(group.duration.max())
        )
        for index, event in group.iterrows():
            period = shared or strict_period(
                lookalike_times(event, events), period_min, float(event.duration)
            )
            if period is not None:
                reasons[index] = (
                    f"strictly periodic at {period:.4f} d, below the stability limit "
                    f"{period_min:.1f} d"
                )
    return reasons


def planet_host_period(tic, binary_period: float, toi: pd.DataFrame | None) -> str | None:
    """Label of a TOI on ``tic`` whose period explains the catalog's binary period."""
    if toi is None or tic is None or pd.isna(tic) or not np.isfinite(binary_period):
        return None
    rows = toi[
        (toi.tic == int(tic))
        & (toi.period > 0)  # skips single-transit TOIs
        & toi.disposition.isin(PLANET_DISPOSITIONS)
    ]
    for ref in rows.itertuples():
        ratios = binary_period / ref.period / np.array(PLANET_PERIOD_RATIOS)
        if np.any(np.abs(ratios - 1) < PLANET_PERIOD_TOLERANCE):
            return str(ref.label)
    return None


def apply_vetting(
    table: pd.DataFrame,
    toi: pd.DataFrame | None = None,
    events: pd.DataFrame | None = None,
    eclipses: dict[str, ModelEclipse] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, list[dict]]:
    """Split vetted candidates into (kept, tertiary-eclipse list, rejected, counts).

    In order:
    1. the catalog binary period is a known planet's transit period (a planet
       host misclassified as an eclipsing binary);
    2. an in-transit centroid shift above 3 sigma (off-target source);
    3. the binary model misses an eclipse: an event on the target, at any S/N
       and including the candidate itself, lies outside the fitted eclipses
       with the depth and duration of the model's eclipse (needs ``events``
       and ``eclipses``);
    4. a strictly periodic event train below the stability limit (background
       eclipsing binary, or a secondary eclipse at a wrong binary period).
       The train includes the target's sub-threshold events of similar depth
       when ``events`` (all events, before the funnel) is given. A second train
       of the target's look-alike events (similar depth and duration) also
       counts those overlapping the model eclipses;
    5. a dip absent from the raw aperture photometry;
    6. a depth above MAX_PLANET_DEPTH (possible stellar eclipse, kept in its
       own list).
    Missing centroid coverage is not a rejection.
    """
    status = pd.Series("", index=table.index, dtype=object)
    counts, remaining = [], pd.Series(True, index=table.index)

    def step(label: str, mask: pd.Series, reasons: pd.Series) -> None:
        hit = remaining & mask
        status[hit] = reasons[hit]
        remaining[hit] = False
        counts.append(dict(step=label, remaining=int(remaining.sum()), rejected=int(hit.sum())))

    tics = table.get("tic", pd.Series(None, index=table.index))
    planet = pd.Series(
        [
            planet_host_period(t, float(p), toi)
            for t, p in zip(tics, table.binary_period_days, strict=True)
        ]
        if "binary_period_days" in table
        else [None] * len(table),
        index=table.index,
        dtype=object,
    )
    step(
        "binary period is a known planet's (not an eclipsing binary)",
        planet.notna(),
        planet.map(lambda label: f"binary period matches {label}: planet host, not an EB"),
    )
    sigma = table.get("centroid_sigma", pd.Series(np.nan, index=table.index))
    centroid = table.centroid_ok.map(lambda v: v is False)
    step(
        "centroid shift > 3 sigma",
        centroid,
        sigma.map(lambda v: f"centroid shift {v:.1f} sigma" if pd.notna(v) else "centroid shift"),
    )
    misfit = pd.Series("", index=table.index, dtype=object)
    if events is not None and eclipses:
        unknown = ModelEclipse(np.nan, np.nan)
        for target, group in table.groupby("target"):
            reason = eclipse_like_event(
                events[events.target == target], eclipses.get(target, unknown)
            )
            if reason:
                misfit[group.index] = reason
    step("binary model misses an eclipse", misfit != "", misfit)
    periodic = periodic_reasons(table, events)
    step("strictly periodic below the stability limit", periodic != "", periodic)
    raw = table.get("raw_depth", pd.Series(np.nan, index=table.index)).astype(float)
    step(
        "dip absent from the raw aperture",
        raw < MIN_RAW_DEPTH_FRACTION * table.depth,  # a missing raw depth is not a rejection
        pd.Series(
            [
                f"absent from the raw aperture: {r * 1e3:.1f} ppt there, {d * 1e3:.1f} ppt detected"
                for r, d in zip(raw, table.depth, strict=True)
            ],
            index=table.index,
            dtype=object,
        ),
    )
    deep = table.depth > MAX_PLANET_DEPTH
    step(
        f"deeper than {MAX_PLANET_DEPTH * 1e3:.0f} ppt (to tertiary-eclipse list)",
        deep,
        table.depth.map(lambda d: f"depth {d * 1e3:.0f} ppt: possible stellar eclipse"),
    )
    table = table.assign(vetting_status=status.where(status != "", "kept"))
    stellar = table[deep & table.vetting_status.str.startswith("depth")]
    rejected = table[~remaining & ~table.index.isin(stellar.index)]
    return table[remaining], stellar, rejected, counts


def model_eclipse(archive: Path) -> ModelEclipse:
    """Depth and duration of the fitted binary model's deepest eclipse, from a search archive."""
    try:
        with zipfile.ZipFile(archive) as zf:
            model = pd.read_csv(zf.open("lightcurve.csv"), usecols=["time", "binary_model"])
    except (OSError, KeyError, ValueError, zipfile.BadZipFile):
        return ModelEclipse(np.nan, np.nan)
    time, flux = model.time.to_numpy(float), model.binary_model.to_numpy(float)
    inside = np.flatnonzero(flux < 1 - 1e-4)
    if inside.size == 0:
        return ModelEclipse(0.0, np.nan)
    groups = np.split(inside, np.flatnonzero(np.diff(time[inside]) > ECLIPSE_GROUP_GAP_DAYS) + 1)
    deepest = int(np.nanargmin(flux))
    group = next(g for g in groups if deepest in g)
    return ModelEclipse(float(1 - flux[deepest]), float(time[group[-1]] - time[group[0]]))


def variability_ratio(archive: Path) -> float:
    """Robust scatter over point-to-point noise of the out-of-eclipse residuals."""
    columns = ["time", "residual_flux", "eclipse_mask"]
    try:
        with zipfile.ZipFile(archive) as zf:
            frame = pd.read_csv(zf.open("lightcurve.csv"), usecols=columns)
    except (OSError, KeyError, ValueError, zipfile.BadZipFile):
        return np.nan
    return frame_variability_ratio(frame)


def frame_variability_ratio(frame: pd.DataFrame) -> float:
    """Variability statistic shared by archived and in-memory search results."""
    use = frame.residual_flux.notna() & ~frame.eclipse_mask.astype(bool)
    time, flux = frame.time[use].to_numpy(float), frame.residual_flux[use].to_numpy(float)
    steps = np.diff(flux)[np.diff(time) < MAX_NEIGHBOR_GAP_DAYS]
    if steps.size < 2:
        return np.nan
    # 1.4826 scales a median absolute deviation to sigma; a difference has sqrt(2) sigma.
    noise = 1.4826 * np.median(np.abs(steps - np.median(steps))) / np.sqrt(2)
    scatter = 1.4826 * np.median(np.abs(flux - np.median(flux)))
    return float(scatter / noise) if noise > 0 else np.nan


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
    events = read_events(run_dir / "events.csv")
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
        variability = variability_ratio(archive_path(run_dir, target))
        for event in group.to_dict("records"):
            index = int(event["event_id"].rsplit("#", 1)[1]) - 1
            row = dict(
                event, **{k: host.get(k) for k in ("tic", "kic", "ra_deg", "dec_deg", "mag")}
            )
            row.update(distinct_conjunctions=n_conj, variability_ratio=variability)
            row.update(orbit_constraints(result, index))
            row.update(event_centroid(files, event["t0"], event["duration"]))
            row.update(classify_event(event, host, refs))
            row["score"], row["priority"], notes = score_event(row)
            row["vetting_notes"] = "; ".join(notes)
            figures = out_dir / "figures" / event["event_id"].replace(" ", "_").replace("#", "_")
            row["figures"] = extract_figures(archive_path(run_dir, target), index, figures)
            rows.append(row)
    table = pd.DataFrame(
        rows, columns=[*SHORTLIST_COLUMNS, "centroid_ok", "dist_to_gap", "raw_depth"]
    )
    known = table[table.novelty.isin(KNOWN)]
    candidates = table[~table.novelty.isin(KNOWN)]
    eclipses = {t: model_eclipse(archive_path(run_dir, t)) for t in candidates.target.unique()}
    new, stellar, rejected, vetting = apply_vetting(
        candidates, refs.get("ephemerides"), events=events, eclipses=eclipses
    )
    new = new.sort_values("score", ascending=False)
    new = new.assign(rank=np.arange(1, len(new) + 1))
    out_dir.mkdir(parents=True, exist_ok=True)
    columns = list(SHORTLIST_COLUMNS)
    new[columns].to_csv(out_dir / "shortlist.csv", index=False)
    known[columns].to_csv(out_dir / "known_recoveries.csv", index=False)
    stellar[[*columns, "vetting_status"]].to_csv(out_dir / "tertiary_candidates.csv", index=False)
    rejected[[*columns, "vetting_status"]].to_csv(out_dir / "vetting_rejected.csv", index=False)
    summary = dict(
        criteria=criteria.__dict__,
        funnel=counts,
        candidates_after_criteria=int(len(table)),
        known_recoveries=int(len(known)),
        vetting=vetting,
        vetting_rejected=int(len(rejected)),
        tertiary_candidates=int(len(stellar)),
        shortlist=int(len(new)),
        shortlist_by_priority=new.priority.value_counts().to_dict(),
        reference_tables={k: v for k, v in refs["manifest"].items()},
    )
    (out_dir / "shortlist_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    new[list(SHORTLIST_COLUMNS)].to_json(out_dir / "shortlist.json", orient="records", indent=1)
    return summary
