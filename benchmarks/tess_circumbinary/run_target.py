"""Run the pinned ql CLI offline for one TIC in the frozen observation manifest."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path

from astropy.io import fits

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tic")
    parser.add_argument("--priors", type=Path, default=HERE / "binary_priors.csv")
    parser.add_argument("--cache", type=Path, default=ROOT / "data/lightcurves")
    parser.add_argument("--out", type=Path, default=ROOT / "runs/exoplanet_eu_tess/archives")
    args = parser.parse_args()
    with (HERE / "observations.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["tic"] == args.tic]
    if not rows:
        parser.error("TIC absent from the observation manifest")
    args.out.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(Path(sys.executable).with_name("ql")),
        "run",
        "--circumbinary-search",
        "--name",
        f"TIC {args.tic}",
        "--eb-catalog",
        str(args.priors),
        "--save",
        "--outdir",
        str(args.out),
    ]
    for row in rows:
        path = args.cache / f"TIC_{args.tic}" / row["uri"].rsplit("/", 1)[1]
        header = fits.getheader(path)
        if str(header["TICID"]) != args.tic or int(header["SECTOR"]) != int(row["sector"]):
            raise ValueError(f"FITS identity or sector mismatch in {path}")
        cmd.extend(["--lc-file", str(path)])
    subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
