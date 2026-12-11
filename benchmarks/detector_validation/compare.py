"""Compare detector policies on identical planted signals and null target realizations."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from cbpsurvey.sensitivity.report import rate


def read(root, table):
    return pd.read_csv(root / f"{table}.csv").query("policy == 'frozen'")


def pair(left, right, keys, fields):
    joined = left[keys + fields].merge(
        right[keys + fields],
        on=keys,
        how="outer",
        indicator=True,
        suffixes=("_baseline", "_local"),
        validate="one_to_one",
    )
    if not joined._merge.eq("both").all():
        raise ValueError("Policies score different sets of trials")
    return joined.drop(columns="_merge")


def compare(baseline, variant, dest):
    dest.mkdir(parents=True, exist_ok=True)
    archives = pair(
        pd.read_csv(baseline / "archives.csv"),
        pd.read_csv(variant / "archives.csv"),
        ["target", "trial", "reduction", "path"],
        ["sha256"],
    )
    archives.to_csv(dest / "archive_pairs.csv", index=False)
    provenance = {}
    for label, root in (("baseline", baseline), ("local", variant)):
        manifest = json.loads((root / "experiment.json").read_text())
        provenance[label] = dict(
            run=str(root),
            seed=manifest["seed"],
            generation_base=manifest["code_revision"],
            detector_sha256=manifest.get("detector_sha256"),
            scoring_revision=json.loads((root / "replay.json").read_text())["code_revision"],
        )
    (dest / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    keys = ["target", "trial", "event", "center", "hours", "depth", "edge"]
    plants = pair(
        read(baseline, "plants"),
        read(variant, "plants"),
        keys,
        ["sham_match", "detected", "shortlisted", "high", "outcome"],
    )
    changed = plants[
        (plants.detected_baseline != plants.detected_local)
        | (plants.shortlisted_baseline != plants.shortlisted_local)
    ]
    traces = []
    for label, root in (("baseline", baseline), ("local", variant)):
        scored = read(root, "plants")
        chosen = changed[keys].merge(scored, on=keys, validate="one_to_one")
        fields = ["target", "trial", "event_id", "reduction"]
        events = read(root, "events")[
            fields + ["snr", "delta_bic_systematics", "stage", "centroid_sigma"]
        ]
        evidence = chosen.merge(
            events, on=fields, how="left", validate="many_to_one", suffixes=("", "_measured")
        )
        traces.append(
            evidence[
                keys
                + [
                    "event_id",
                    "reduction",
                    "outcome",
                    "snr",
                    "delta_bic_systematics",
                    "centroid_sigma_measured",
                ]
            ].assign(detector=label)
        )
    pd.concat(traces, ignore_index=True).to_csv(dest / "changed_triggers.csv", index=False)
    plants["attributable"] = ~(plants.sham_match_baseline | plants.sham_match_local)
    plants.to_csv(dest / "plant_pairs.csv", index=False)
    trials = pair(
        read(baseline, "trials"),
        read(variant, "trials"),
        ["target", "trial"],
        ["status", "raw", "survivors", "error"],
    )
    trials.to_csv(dest / "trial_pairs.csv", index=False)
    ok = trials.status_baseline.eq("ok") & trials.status_local.eq("ok")
    nulls = trials[ok & trials.trial.str.startswith("null-")].copy()
    for policy in ("baseline", "local"):
        nulls["any_" + policy] = nulls["survivors_" + policy] > 0
    nulls.to_csv(dest / "null_pairs.csv", index=False)
    eligible = plants[plants.attributable]
    groups = [("all attributable", eligible), ("all planted", plants)]
    groups.extend((f"{h:g} hours", g) for h, g in eligible.groupby("hours"))
    groups.extend((f"{d:g} ppt", g) for d, g in eligible.groupby("depth"))
    groups.extend(
        (k, g)
        for k, g in (("contact", eligible[eligible.edge]), ("clear", eligible[~eligible.edge]))
    )
    rows = []
    for label, group in groups + [("null realizations", nulls)]:
        if group.empty:
            continue
        for metric in (
            ["any"] if label == "null realizations" else ["detected", "shortlisted", "high"]
        ):
            first, last = group[metric + "_baseline"], group[metric + "_local"]
            r = rate(group, last)
            baseline_rate = rate(group, first)
            # The per-host mean of paired differences lies in [-1, 1].
            weights = group.groupby("target").size() / len(group)
            change = (last.astype(int) - first.astype(int)).mean()
            half_width = 2 * np.sqrt(np.log(40) * (weights**2).sum() / 2)
            rows.append(
                dict(
                    sample=label,
                    metric=metric,
                    denominator=len(group),
                    hosts=r["targets"],
                    baseline=first.sum(),
                    local=last.sum(),
                    gained=(~first & last).sum(),
                    lost=(first & ~last).sum(),
                    paired_change=change,
                    change_lower95=max(-1.0, change - half_width),
                    change_upper95=min(1.0, change + half_width),
                    baseline_lower95=baseline_rate["lower95"],
                    baseline_upper95=baseline_rate["upper95"],
                    local_lower95=r["lower95"],
                    local_upper95=r["upper95"],
                )
            )
    pd.DataFrame(rows).to_csv(dest / "comparison.csv", index=False)
    for root, name in ((baseline, "baseline"), (variant, "local")):
        ctr = trials[trials.trial == "control"]
        status = trials["status_" + name]
        raw = trials["raw_" + name].sum()
        manifest = json.loads((root / "experiment.json").read_text())
        text = (
            f"# Detector validation, {name}\n\n"
            f"{len(ctr)} attempted hosts and {ctr['status_' + name].eq('ok').sum()} successful "
            f"unchanged controls. {status.eq('ok').sum()} completed trials. "
            f"{raw} raw triggers across search passes. Seed {manifest['seed']}.\n\n"
            f"{eligible['shortlisted_' + name].sum()}/{len(eligible)} plants shortlisted. "
            f"{nulls['any_' + name].sum()}/{len(nulls)} nulls yielded candidates.\n\n"
            "[Target and trial statuses](trials.csv) · [Event losses](plants.csv) · "
            "[Ranked and rejected triggers](events.csv) · [Archive manifest](archives.csv) · "
            "[Scoring provenance](replay.json)\n"
        )
        if root.name != "ijspeert_end_to_end":  # preserve the original pilot report
            (root / "RESULTS.md").write_text(text)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "variant", "dest"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    compare(args.baseline, args.variant, args.dest)
