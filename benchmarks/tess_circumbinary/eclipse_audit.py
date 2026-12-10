"""Compare eclipse timing and subtraction in baseline and published-geometry runs."""

import argparse
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def audit(run):
    retries = pd.read_csv(HERE / "diagnostic_results.csv")
    baseline = pd.read_csv(HERE / "results.csv")
    rows = []
    for label, path, results in [
        ("baseline", run, baseline[baseline.target.isin(retries.target)]),
        ("published_geometry", run / "diagnostic", retries),
    ]:
        for host in results.itertuples():
            base = dict(system=host.system, target=host.target, run=label, status=host.status)
            if host.status != "ok":
                rows.append(dict(**base, failure_reason=host.failure_reason))
                continue
            archive = path / "archives" / (host.target.replace(" ", "") + "_circumbinary.zip")
            with zipfile.ZipFile(archive) as z:
                fit = json.loads(z.read("search.json"))["binary_fit"]
                with z.open("lightcurve.csv") as f:
                    data = pd.read_csv(f)
            masked = data[data.eclipse_mask]
            phase = ((masked.time - fit["epoch_bjd"]) / fit["period_days"]) % 1
            primary_dist = np.minimum(phase, 1 - phase)
            secondary_dist = abs((phase - fit["secondary_phase"] + 0.5) % 1 - 0.5)
            primary = primary_dist <= secondary_dist
            for name, frame in [("primary", masked[primary]), ("secondary", masked[~primary])]:
                oc = [
                    abs(t["oc_days"]) * 1440 for t in fit["eclipse_timings"] if t["eclipse"] == name
                ]
                rows.append(
                    dict(
                        **base,
                        eclipse=name,
                        masked_cadences=len(frame),
                        measured_timings=len(oc),
                        median_abs_oc_minutes=np.median(oc) if oc else None,
                        median_abs_fit_residual_ppt=1000
                        * (frame.normalized_input - frame.binary_model).abs().median(),
                    )
                )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    audit(parser.parse_args().run).to_csv(
        HERE / "eclipse_audit.csv", index=False, float_format="%.6f"
    )
