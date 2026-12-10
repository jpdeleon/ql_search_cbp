"""Score completed TESS benchmark searches against withheld observed transit times."""

import argparse
import csv
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from cbpsurvey.sensitivity.known import load_reference, score_target

HERE = Path(__file__).resolve().parent
RUN = HERE.parents[1] / "runs/exoplanet_eu_tess"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--diagnostic", action="store_true", help="Score the literature-geometry retries"
    )
    args = parser.parse_args()
    prefix = "diagnostic_" if args.diagnostic else ""
    run = RUN / "diagnostic" if args.diagnostic else RUN
    refs = load_reference(HERE / "observed_transits.csv")
    observations = pd.read_csv(HERE / "observations.csv", dtype={"tic": str})
    with (
        HERE / ("diagnostic_priors.csv" if args.diagnostic else "binary_priors.csv")
    ).open() as stream:
        priors = list(csv.DictReader(stream))
    geometry = pd.read_csv(HERE / "binary_geometry_reference.csv").set_index("system")
    summary, windows, detections = [], [], []
    for prior in priors:
        tic, target = prior["tic"], prior["target"]
        selected = observations[observations.tic == tic]
        ref = refs[refs.target == target]
        row = dict(
            system=prior["system"],
            target=target,
            sectors=len(selected),
            published_binary_period_days=prior["period_days"],
            reference_windows=len(ref),
        )
        summary.append(row)
        path = run / "archives" / f"TIC{tic}_circumbinary.zip"
        if not path.exists():
            log = (run / "logs" / f"{tic}.log").read_text()
            clean = re.sub(r"\x1b\[[0-9;]*m", "", log)
            if "Invalid value:" not in clean:
                raise RuntimeError(
                    f"Incomplete search or unexpected failure for {target}; inspect its log"
                )
            row.update(
                status="failed",
                failure_reason=next(
                    (
                        line.split("Invalid value:")[-1].strip(" │")
                        for line in clean.splitlines()
                        if "Invalid value:" in line
                    ),
                    "See target run log",
                ),
            )
            continue
        with zipfile.ZipFile(path) as archive:
            result = json.loads(archive.read("search.json"))
            if len(ref):
                with archive.open("lightcurve.csv") as stream:
                    curve = pd.read_csv(stream, usecols=["time", "residual_flux"])
                    time = curve.time.to_numpy()
        fit, events, sources = result["binary_fit"], result["events"], result["sources"]
        assert {int(s["segment"]) for s in sources} == set(selected.sector)
        assert all(int(s["archive_id"]) == int(tic) for s in sources)
        p = float(prior["period_days"])
        delta = fit["period_days"] - p
        # Compare the nearest published primary epoch to the fitted primary epoch.
        phase = ((fit["epoch_bjd"] - float(prior["epoch_bjd"])) / p + 0.5) % 1 - 0.5
        reference_e = geometry.loc[prior["system"], "binary_eccentricity"]
        row.update(
            published_binary_eccentricity=reference_e,
            eccentricity_delta=fit["eccentricity"] - reference_e,
        )
        timings = fit["eclipse_timings"]
        row.update(
            status="ok",
            fitted_binary_period_days=fit["period_days"],
            period_delta_seconds=round(delta * 86400, 4),
            period_delta_ppm=round(1e6 * delta / p, 3),
            fitted_epoch_bjd=fit["epoch_bjd"],
            primary_phase_offset_cycles=round(phase, 5),
            primary_timings=sum(x["eclipse"] == "primary" for x in timings),
            secondary_timings=sum(x["eclipse"] == "secondary" for x in timings),
            fitted_secondary_phase=fit["secondary_phase"],
            fitted_eccentricity=fit["eccentricity"],
            fitted_inclination_deg=fit["inclination_deg"],
            usable_cadences=sum(s["cadences_used"] for s in sources),
            triggers=len(events),
            orbit_hypotheses=len(result["orbit_search"]["hypotheses"]),
        )
        for event in events:
            detections.append(
                dict(
                    system=prior["system"],
                    target=target,
                    sector=sources[event["source"]]["segment"],
                    **{
                        k: event.get(k)
                        for k in (
                            "t0",
                            "duration",
                            "depth",
                            "snr",
                            "delta_bic_systematics",
                            "eclipse_overlap",
                            "recurrent_contact",
                            "raw_depth",
                            "binary_phase",
                        )
                    },
                )
            )
        if ref.empty:
            continue
        score = score_target(ref, events, time)
        win = score["windows"].merge(
            ref[["target", "t0_bjd", "duration_hours", "segment", "source"]],
            on=["target", "t0_bjd"],
            validate="one_to_one",
        )
        win["outcome"] = np.select(
            [~win.covered, win.recovered], ["uncovered", "recovered"], default="missed"
        )
        residual = curve.residual_flux.to_numpy()
        for idx, event in win.iterrows():
            distance = np.abs(time - event.t0_bjd)
            duration = event.duration_hours / 24
            inside = (distance <= duration / 2) & np.isfinite(residual)
            shoulders = (
                (distance > duration / 2) & (distance <= 1.5 * duration) & np.isfinite(residual)
            )
            win.loc[idx, "in_window_cadences"] = inside.sum()
            if inside.any() and shoulders.any():
                win.loc[idx, "residual_depth_ppt"] = 1000 * (
                    np.median(residual[shoulders]) - np.median(residual[inside])
                )
        windows.extend(win.drop(columns="passes_criteria").to_dict("records"))
        row.update(
            covered=score["covered"],
            recovered=score["recovered"],
            extra_events=score["extra_events"],
        )
    pd.DataFrame(summary).to_csv(HERE / f"{prefix}results.csv", index=False)
    if windows:
        pd.DataFrame(windows).to_csv(HERE / f"{prefix}window_results.csv", index=False)
    pd.DataFrame(detections).to_csv(HERE / f"{prefix}events.csv", index=False)


if __name__ == "__main__":
    main()
