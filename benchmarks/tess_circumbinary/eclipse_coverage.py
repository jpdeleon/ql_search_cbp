"""Check stellar eclipse sampling independently of fit success."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from quicklook.circumbinary_io import read_curves

HERE = Path(__file__).resolve().parent


def audit(cache):
    baseline = pd.read_csv(HERE / "results.csv")
    retries = pd.read_csv(HERE / "diagnostic_priors.csv").set_index("target")
    priors = pd.read_csv(HERE / "binary_priors.csv").set_index("target")
    obs = pd.read_csv(HERE / "observations.csv")
    rows = []
    for host in baseline.itertuples():
        if host.status == "ok" and host.target not in retries.index:
            continue
        prior = (retries if host.target in retries.index else priors).loc[host.target]
        for entry in obs[obs.system == host.system].itertuples():
            path = cache / f"TIC_{entry.tic}" / entry.uri.split("/")[-1]
            frame, sources = read_curves([path], "default", "pdcsap")
            if int(sources[0]["archive_id"]) != entry.tic or sources[0]["segment"] != entry.sector:
                raise ValueError(path)
            time = np.sort(frame.time)
            p = prior.period_days
            half = min(1 / 24, 0.05 * p)
            for eclipse, phase in [("primary", 0.0), ("secondary", prior.secondary_phase)]:
                row = dict(
                    system=host.system,
                    baseline_status=host.status,
                    sector=entry.sector,
                    eclipse=eclipse,
                    phase=phase,
                    half_width_minutes=half * 1440,
                )
                if pd.notna(phase):
                    epoch = prior.epoch_bjd + p * phase
                    centers = (
                        epoch
                        + np.arange(
                            np.ceil((time[0] - epoch) / p), np.floor((time[-1] - epoch) / p) + 1
                        )
                        * p
                    )
                    before = time.searchsorted(centers) - time.searchsorted(centers - half)
                    after = time.searchsorted(centers + half, side="right") - time.searchsorted(
                        centers, side="right"
                    )
                    row.update(
                        expected_in_span=len(centers),
                        sampled_both_sides=int(((before > 0) & (after > 0)).sum()),
                    )
                rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    audit(parser.parse_args().cache).to_csv(HERE / "eclipse_coverage.csv", index=False)
