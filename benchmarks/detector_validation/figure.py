"""Plot the pilot score diagnostic and independent recovery by planted depth."""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent


def main():
    pilot = pd.read_csv(HERE / "losses.csv").query("not sham")
    fresh = pd.read_csv(HERE / "fresh/plant_pairs.csv").query("attributable")
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.7), layout="constrained")
    for group, label, color in [
        (pilot[pilot.category == "raw trigger"], "Raw trigger", "#176a66"),
        (pilot[pilot.category != "raw trigger"], "Missed", "#ae5a2c"),
    ]:
        left.scatter(group.retained_fraction, group.peak_snr, s=23, alpha=0.7, c=color, label=label)
    left.axhline(7, color="0.4", ls="--", lw=1)
    left.set(
        xlabel="Paired depth / planted depth",
        ylabel="Peak blind-grid S/N",
        title="Pilot windows with measurable depth and score",
    )
    left.legend(frameon=False, fontsize=8)
    depths = sorted(fresh.depth.unique())
    for policy, marker, color in [("baseline", "o", "#176a66"), ("local", "x", "#ae5a2c")]:
        grouped = fresh.groupby("depth")["shortlisted_" + policy].mean().reindex(depths)
        right.plot(
            range(len(depths)),
            100 * grouped,
            marker=marker,
            c=color,
            label=policy,
            linestyle="-" if policy == "baseline" else "--",
        )
    right.set(
        xticks=range(len(depths)),
        xticklabels=[f"{d:g}\n(n={sum(fresh.depth == d)})" for d in depths],
        xlabel="Planted depth (ppt)",
        ylabel="Shortlisted (%)",
        title="Independent stars",
    )
    right.set_ylim(bottom=0)
    right.legend(frameon=False)
    fig.savefig(HERE / "recovery.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
