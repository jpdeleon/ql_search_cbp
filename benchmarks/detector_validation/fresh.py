"""Freeze an independent stratified draw, then generate cached trials before scoring."""

import argparse
import json
from pathlib import Path

import pandas as pd

from cbpsurvey.search.lightcurves import cached_lightcurves
from cbpsurvey.sensitivity.experiment import generate_sample

HERE = Path(__file__).resolve().parent
CATALOG = Path("catalog/ijspeert2024_v20261207/selected_ijspeert_detached.csv")
CACHE = Path("data/lightcurves")
SEED = 927431


def draw():
    fits = pd.read_csv("runs/ijspeert2024_v20261207/targets.csv")
    catalog = pd.read_csv(CATALOG)
    excluded = set(pd.read_csv(HERE.parent / "shortlist_injections/sample.csv").target)
    for p in Path("runs").glob("*/sample.json"):
        excluded.update(json.loads(p.read_text())["targets"])
    excluded.update(
        p.stem.replace("_", " ") for p in Path("runs/ijspeert2024_sine_test").glob("TIC*.json")
    )
    for p in Path("reviewed_vetting").glob("*/index.csv"):
        table = pd.read_csv(p)
        if "event" in table:
            excluded.update(table.event.str.split("#").str[0])
    variable = pd.read_csv("runs/ijspeert2024_sines/variable.csv")
    fits = fits[~fits.target.isin(excluded)].copy()
    fits["variable"] = fits.target.isin(variable.target)
    good = fits[(fits.status == "ok") & (fits.cadences <= 20000)]
    picked = good.groupby(["product", "variable"]).sample(n=4, random_state=SEED)
    bad = fits[fits.error.fillna("").str.contains("resolved binary eclipse")].sample(
        frac=1, random_state=SEED
    )
    keep = []
    for row in bad.itertuples():
        cached = cached_lightcurves(row.target, row.mission, CACHE, None)
        if cached and sum(p.stat().st_size for p in cached[1]) <= 16000000:
            keep.append(row.Index)
        if len(keep) == 4:
            break
    if len(keep) != 4:
        raise ValueError("Insufficient cached historical fit failures")
    sample = pd.concat([picked, bad.loc[keep]]).sample(frac=1, random_state=SEED)
    return catalog.merge(
        sample[["target", "status"]].rename(columns={"status": "previous_fit"}), on="target"
    ).sample(frac=1, random_state=SEED)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--workers", type=int, default=12)
    args = p.parse_args()
    path = HERE / "fresh_sample.csv"
    sample = draw()
    if path.exists():
        if pd.read_csv(path).target.tolist() != sample.target.tolist():
            raise ValueError("Frozen sample disagrees with source data")
    else:
        sample.to_csv(path, index=False)
    generate_sample(CATALOG, path, CACHE, args.out, args.workers, SEED, 0.5, 2)
