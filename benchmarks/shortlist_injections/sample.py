"""Draw the held-out pilot sample before generating or scoring any trial."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from cbpsurvey.search.lightcurves import cached_lightcurves
from cbpsurvey.vetting.centroid import read_centroids


def draw(root, size, seed):
    run = root / "runs"
    survey = pd.read_csv(run / "ijspeert2024_v20261207/targets.csv")
    variable = pd.read_csv(run / "ijspeert2024_sines/variable.csv")
    catalog = pd.read_csv(root / "catalog/ijspeert2024_v20261207/selected_ijspeert_detached.csv")
    excluded = set()
    for path in run.glob("*/sample.json"):
        excluded.update(json.loads(path.read_text())["targets"])
    excluded.update(
        p.stem.replace("_", " ") for p in (run / "ijspeert2024_sine_test").glob("TIC*.json")
    )
    for path in (root / "reviewed_vetting").glob("*/index.csv"):
        reviewed = pd.read_csv(path)
        if "event" in reviewed:
            excluded.update(reviewed.event.str.split("#").str[0])
    # Fixed pilot cost envelope, independent of event counts or recovery.
    pool = survey[
        (survey.status == "ok") & (survey.cadences <= 20000) & ~survey.target.isin(excluded)
    ].copy()
    pool["variable"] = pool.target.isin(variable.target)
    pool = pool.sample(frac=1, random_state=seed)
    pool["draw"] = pool.groupby(["product", "variable"]).cumcount()
    picked = pool.sort_values("draw", kind="stable").head(size).copy()
    if len(picked) != size:
        raise ValueError("Requested more targets than the eligible sample")
    for idx, row in picked.iterrows():
        _, paths = cached_lightcurves(row.target, row.mission, root / "data/lightcurves", None)
        curves = [read_centroids(path) for path in paths]
        picked.loc[idx, "cadence_minutes"] = min(
            np.nanmedian(np.diff(c["time"])) * 1440 for c in curves
        )
        picked.loc[idx, "centroid_samples"] = sum(
            np.isfinite(c["x"] + c["y"]).sum() for c in curves
        )
    return picked[
        ["target", "product", "variable", "cadences", "cadence_minutes", "centroid_samples"]
    ].merge(catalog, on="target", validate="one_to_one")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--size", type=int, default=8)
    parser.add_argument("--seed", type=int, default=61211)
    args = parser.parse_args()
    draw(Path("."), args.size, args.seed).to_csv(args.output, index=False)
