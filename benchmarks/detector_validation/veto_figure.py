"""Show candidate photometry alongside simultaneous stars and other binary cycles."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from veto import load

from cbpsurvey.search.lightcurves import safe_name
from cbpsurvey.search.runner import archive_path


def trace(ax, data, center, hours, column, color, label, alpha=1.0):
    delta = 24 * (data.time - center)
    use = abs(delta) <= hours
    baseline = data.loc[use & (abs(delta) >= hours / 2), column].median()
    if np.isfinite(baseline):
        ax.plot(
            delta[use],
            1000 * (data.loc[use, column] / baseline - 1),
            ".",
            ms=2,
            alpha=alpha,
            color=color,
            label=label,
        )


def figure(run, out):
    context = pd.read_csv(out / "coincidences.csv").query("epoch == 'plant'")
    fig, axes = plt.subplots(2, 2, figsize=(9, 5.5), sharex=True, layout="constrained")
    for ax, r in zip(axes.flat, context.itertuples(), strict=True):
        if r.target == "TIC 448313205":
            root = run / "trials" / safe_name(r.target)
            path = root / "plant-3-1/plain.zip"
            _, unchanged = load(root / "control/plain.zip")
            trace(ax, unchanged, r.center, 12, "residual_flux", "#7f8082", "Unchanged residual")
        else:
            path = archive_path(Path("runs/ijspeert2024_v20261207"), r.target)
        _, curve = load(path)
        trace(ax, curve, r.center, 12, "raw_flux", "#c07c36", "Raw aperture", 0.6)
        trace(ax, curve, r.center, 12, "residual_flux", "#146867", "Binary residual")
        ax.axvline(0, lw=0.6, color="black")
        ax.set_title(f"{r.target} · camera {r.camera}, CCD {r.ccd}", fontsize=10)
        ax.legend(loc="best", fontsize=7, frameon=False)
    fig.supxlabel("Hours from the planted target’s trigger")
    fig.supylabel("Flux relative to local shoulders (ppt)")
    fig.savefig(out / "coincidences.png", dpi=160)
    plt.close(fig)

    cycles = pd.read_csv(out / "same_phase.csv")
    fig, ax = plt.subplots(figsize=(7, 3.6), layout="constrained")
    root = run / "trials" / "TIC_262696097"
    for name in ("plant-3-1", "control"):
        _, curve = load(root / name / "variable.zip")
        rows = cycles[(cycles.trial == name) & cycles.residual_flux_ppt.notna()]
        if name != "control":
            for i, r in enumerate(rows[rows.cycle != 0].itertuples()):
                trace(
                    ax,
                    curve[curve.source == r.source],
                    r.center,
                    12,
                    "residual_flux",
                    "#aaaeb2",
                    "Other cycles" if i == 0 else None,
                    0.3,
                )
        r = rows[rows.cycle == 0].iloc[0]
        trace(
            ax,
            curve[curve.source == r.source],
            r.center,
            12,
            "residual_flux",
            "#ac6129" if name == "control" else "#146867",
            "Unchanged control" if name == "control" else "Planted trial",
            0.8,
        )
    ax.set(
        xlabel="Hours from the corresponding binary phase",
        ylabel="Residual flux (ppt)",
        title="TIC 262696097 · prewhitened search",
    )
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(out / "same_phase.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    figure(args.run, args.out)
