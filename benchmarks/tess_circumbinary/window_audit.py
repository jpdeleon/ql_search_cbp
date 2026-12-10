"""Measure the covered reference windows after the blind search."""

import argparse
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent


def audit(run):
    windows = pd.read_csv(HERE / "window_results.csv")
    threshold = yaml.safe_load((HERE.parents[1] / "config/thresholds.yaml").read_text())
    snr_min = threshold["criteria"]["snr_min"]
    rows = []
    for target, group in windows[windows.covered].groupby("target", sort=False):
        archive = run / "archives" / (target.replace(" ", "") + "_circumbinary.zip")
        with zipfile.ZipFile(archive) as z:
            sources = json.loads(z.read("search.json"))["sources"]
            with z.open("lightcurve.csv") as f:
                curve = pd.read_csv(f)
        for w in group.itertuples():
            sector = int(w.segment.removeprefix("S"))
            indices = [i for i, source in enumerate(sources) if int(source["segment"]) == sector]
            if not indices:
                raise ValueError(f"Missing sector {sector} for {target}")
            frame = curve[curve.source.isin(indices)]
            dt = abs(frame.time - w.t0_bjd) * 24 / w.duration_hours
            inside, flank = frame[dt <= 0.5], frame[(dt > 0.5) & (dt <= 1.5)]
            if inside.empty or flank.empty:
                raise ValueError(f"Insufficient diagnostic samples at {w.t0_bjd}")
            loss = "no matching raw trigger"
            if w.recovered:
                loss = (
                    "below frozen S/N" if w.event_snr < snr_min else "requires downstream vetting"
                )
            row = dict(
                system=w.system,
                sector=sector,
                t0_bjd=w.t0_bjd,
                duration_hours=w.duration_hours,
                in_window=len(inside),
                flank=len(flank),
                eclipse_masked=int(inside.eclipse_mask.sum()),
                event_snr=w.event_snr,
                snr_min=snr_min,
                observed_outcome=loss,
            )
            for column in ("raw_flux", "normalized_input", "residual_flux", "masked_flat_flux"):
                base = flank[column].median()
                row[column + "_depth_ppt"] = 1000 * (1 - inside[column].median() / base)
            residual = flank.residual_flux.dropna()
            row["flank_mad_ppt"] = 1000 * np.median(abs(residual - residual.median()))
            rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    audit(parser.parse_args().run).to_csv(
        HERE / "window_audit.csv", index=False, float_format="%.7f"
    )
