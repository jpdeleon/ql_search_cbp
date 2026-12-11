"""Replay the production shortlist on cached blind CLI results and score withheld windows."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from cbpsurvey.search.aggregate import write_tables
from cbpsurvey.search.runner import archive_path
from cbpsurvey.sensitivity.known import load_reference, read_run_target, score_target
from cbpsurvey.sensitivity.thresholds import load_criteria, load_results, require_gap_distances
from cbpsurvey.vetting.novelty import load_references
from cbpsurvey.vetting.shortlist import build_shortlist, funnel, read_events

HERE = Path(__file__).resolve().parent


def audit(root, tmp, criteria):
    catalog = pd.read_csv(HERE / "binary_priors.csv")
    baseline = pd.read_csv(HERE / "results.csv")
    (tmp / "archives").mkdir()
    (tmp / "status").mkdir()
    for r in baseline.itertuples():
        dest = archive_path(tmp, r.target)
        rec = dict(target=r.target, status=r.status, quicklook="4ba01b97")
        if r.status == "ok":
            source = root / "runs/exoplanet_eu_tess/archives" / dest.name.replace("TIC_", "TIC")
            dest.symlink_to(source.resolve(strict=True))
            rec["archive"] = str(dest.relative_to(tmp))
        else:
            rec["error"] = r.failure_reason
        (tmp / "status" / (r.target + ".json")).write_text(json.dumps(rec))
    write_tables(tmp)
    events = read_events(tmp / "events.csv")
    # CLI archives use TIC123 while survey catalogs and archive_path use TIC 123.
    names = {target.replace(" ", ""): target for target in catalog.target}
    events["target"] = [names[t.replace(" ", "")] for t in events.target]
    events["event_id"] = events.target + "#" + events.event_id.str.rsplit("#", n=1).str[-1]
    events.to_csv(tmp / "events.csv", index=False)
    passed, _ = funnel(events, criteria)
    out = tmp / "shortlist"
    summary = build_shortlist(
        tmp,
        criteria,
        catalog,
        load_references(root / "data/raw/novelty"),
        root / "data/lightcurves",
        out,
    )
    pd.DataFrame(summary["funnel"]).to_csv(HERE / "survey_funnel.csv", index=False)
    stages = dict(
        raw=events,
        numeric_cut=events[
            (events.snr >= criteria.snr_min)
            & (events.delta_bic_systematics >= criteria.delta_bic_min)
        ],
        after_funnel=passed,
    )
    for stage in ("known_recoveries", "vetting_rejected", "tertiary_candidates", "shortlist"):
        stages[stage] = pd.read_csv(out / (stage + ".csv"))
    reference = load_reference(HERE / "observed_transits.csv")
    outcomes = []
    window_rows = []
    for target, refs in reference.groupby("target"):
        _, time = read_run_target(tmp, target)
        counts = dict(target=target, system=refs.system.iloc[0])
        for stage, table in stages.items():
            matches = score_target(refs, table[table.target == target].to_dict("records"), time)
            counts["covered"] = matches["covered"]
            counts[stage] = matches["recovered"]
        previous = baseline[baseline.target == target].iloc[0]
        if counts["raw"] != previous.recovered or counts["covered"] != previous.covered:
            raise ValueError(f"Raw recovery disagrees with the published baseline for {target}")
        for _, ref in refs.iterrows():
            one = refs.loc[[ref.name]]
            host_events = events[events.target == target]
            matched = [
                i
                for i, event in host_events.iterrows()
                if score_target(one, [event.to_dict()], time)["recovered"]
            ]
            if not score_target(one, [], time)["covered"]:
                continue
            surviving, steps = funnel(events.loc[matched], criteria)
            if not matched:
                loss = "no matching raw trigger"
            elif surviving.empty:
                loss = next(step["step"] for step in steps if not step["remaining"])
            else:
                loss = next(
                    stage
                    for stage in (
                        "known_recoveries",
                        "vetting_rejected",
                        "tertiary_candidates",
                        "shortlist",
                    )
                    if stages[stage].event_id.isin(surviving.event_id).any()
                )
            window_rows.append(
                dict(
                    target=target,
                    t0_bjd=ref.t0_bjd,
                    raw_matches=len(matched),
                    after_funnel=len(surviving),
                    outcome=loss,
                )
            )
        outcomes.append(counts)
    pd.DataFrame(window_rows).to_csv(HERE / "shortlist_windows.csv", index=False)
    pd.DataFrame(outcomes).to_csv(HERE / "shortlist_recovery.csv", index=False)


def calibration(root, criteria):
    rows = []
    for name in ["inject_v20261202_v4", "ijspeert2024_sines_inject"]:
        trials, nulls, meta = load_results(root / "runs" / name)
        require_gap_distances(trials, nulls)
        eligible = trials[~trials.sham_match]
        passing = [sum(criteria.passes(e) for e in curve["events"]) for curve in nulls]
        # Downstream stages only discard candidates, so zero entrants proves zero finalists.
        rows.append(
            dict(
                run=name,
                fitted_targets=meta["targets"] - len(meta["failed"]),
                eligible_injections=len(eligible),
                raw_matches=sum(eligible.matched.map(bool)),
                frozen_matches=sum(
                    eligible.matched.map(lambda ev: any(criteria.passes(e) for e in ev))
                ),
                null_target_realizations=len(nulls),
                passing_null_events=sum(passing),
                final_false_candidates_per_null_target=0 if not any(passing) else None,
                results_sha256=meta["results_sha256"],
            )
        )
    pd.DataFrame(rows).to_csv(HERE / "shortlist_controls.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Checkout with cached runs and photometry")
    root = parser.parse_args().root.resolve()
    criteria = load_criteria(HERE.parents[1] / "config/thresholds.yaml")
    with TemporaryDirectory() as tmp:
        audit(root, Path(tmp), criteria)
    calibration(root, criteria)
