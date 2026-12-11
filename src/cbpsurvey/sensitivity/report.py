"""Report recovery and false candidates with the target as the independent unit."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy.stats import beta


def rate(group, values):
    """Conservative 95% Hoeffding interval for bounded independent target means.

    Conditional on the observed counts per host, the event-weighted estimate is
    a weighted mean of host fractions. Repeated injections need no independence.
    """
    counts = group.groupby("target").size()
    total = int(counts.sum())
    successes = int(values.sum())
    fraction = successes / total
    width = np.sqrt(np.log(40) * ((counts / total) ** 2).sum() / 2)
    return dict(
        successes=successes,
        denominator=total,
        targets=len(counts),
        fraction=fraction,
        lower95=max(0.0, fraction - width),
        upper95=min(1.0, fraction + width),
    )


def summarize(out):
    trials = pd.read_csv(out / "trials.csv")
    plants = pd.read_csv(out / "plants.csv")
    manifest = json.loads((out / "experiment.json").read_text())
    plants = plants.merge(
        trials[["target", "trial", "policy", "variability_ratio"]],
        on=["target", "trial", "policy"],
        validate="many_to_one",
    )
    from ..vetting.shortlist import STRONG_VARIABILITY_RATIO

    plants["variable"] = plants.variability_ratio > STRONG_VARIABILITY_RATIO
    valid = plants[~plants.sham_match.astype(bool)]
    rows, paired, systems = [], [], []
    nulls = trials[trials.trial.str.startswith("null-") & trials.status.eq("ok")].copy()
    nulls["any_survivor"] = nulls.survivors > 0
    for policy in ("frozen", "shorter"):
        events = valid[valid.policy == policy]
        groups = [("all", "all", events)]
        for col in ("depth", "hours", "variable", "edge", "target"):
            groups.extend((col, str(k), g) for k, g in events.groupby(col))
        for axis, value, group in groups:
            if group.empty:
                continue
            for metric in ("detected", "shortlisted", "high"):
                rows.append(
                    dict(
                        policy=policy,
                        axis=axis,
                        value=value,
                        metric=metric,
                        **rate(group, group[metric]),
                    )
                )
        twins = plants[(plants.policy == policy) & (plants.system_size == 2)]
        for (target, trial), group in twins.groupby(["target", "trial"]):
            systems.append(
                dict(
                    target=target,
                    trial=trial,
                    policy=policy,
                    eligible=int((~group.sham_match).sum()),
                    both_shortlisted=bool(group.shortlisted.all())
                    if not group.sham_match.any()
                    else None,
                )
            )
        complete_pairs = pd.DataFrame(
            [r for r in systems if r["policy"] == policy and r["eligible"] == 2]
        )
        if not complete_pairs.empty:
            rows.append(
                dict(
                    policy=policy,
                    axis="all",
                    value="all",
                    metric="both_shortlisted",
                    **rate(complete_pairs, complete_pairs.both_shortlisted),
                )
            )
        controls = nulls[nulls.policy == policy]
        if not controls.empty:
            rows.append(
                dict(
                    policy=policy,
                    axis="all",
                    value="all",
                    metric="null_any",
                    **rate(controls, controls.any_survivor),
                )
            )
            hosts = controls.groupby("target").any_survivor.any()
            k, n = int(hosts.sum()), len(hosts)
            rows.append(
                dict(
                    policy=policy,
                    axis="all",
                    value="all",
                    metric="host_any_null",
                    successes=k,
                    denominator=n,
                    targets=n,
                    fraction=k / n,
                    lower95=beta.ppf(0.025, k, n - k + 1) if k else 0.0,
                    upper95=beta.ppf(0.975, k + 1, n - k) if k < n else 1.0,
                )
            )
    for metric, frame, index in (
        ("shortlisted", valid, ["target", "trial", "event"]),
        ("high", valid, ["target", "trial", "event"]),
        ("any_survivor", nulls, ["target", "trial"]),
    ):
        if frame.empty:
            continue
        pairs = frame.pivot(index=index, columns="policy", values=metric)
        if pairs.isna().any().any():
            raise ValueError("Missing paired outcome")
        paired.append(
            dict(
                metric=metric,
                denominator=len(pairs),
                frozen=int(pairs.frozen.sum()),
                shorter=int(pairs.shorter.sum()),
                gained=int((pairs.shorter & ~pairs.frozen).sum()),
                lost=int((pairs.frozen & ~pairs.shorter).sum()),
            )
        )
    rates = pd.DataFrame(
        rows,
        columns=[
            "policy",
            "axis",
            "value",
            "metric",
            "successes",
            "denominator",
            "targets",
            "fraction",
            "lower95",
            "upper95",
        ],
    )
    rates.to_csv(out / "rates.csv", index=False)
    pd.DataFrame(paired).to_csv(out / "paired.csv", index=False)
    pd.DataFrame(
        systems, columns=["target", "trial", "policy", "eligible", "both_shortlisted"]
    ).to_csv(out / "systems.csv", index=False)
    controls = trials[(trials.policy == "frozen") & (trials.trial == "control")]
    frozen = trials[trials.policy == "frozen"]
    lines = [
        "# End-to-end shortlist calibration",
        "",
        f"{len(controls)} attempted targets, {sum(controls.status == 'ok')} completed controls. "
        f"Controls emitted {controls.raw.sum()} raw triggers across the search passes.",
        f"Seed {manifest['seed']}. Across controls, planted trials and nulls, the searches emitted "
        f"{frozen.raw.sum()} triggers. A trigger can appear in both production passes.",
        "",
        "| Policy | Quantity | Successes / denominator | 95% interval |",
        "| --- | --- | ---: | ---: |",
    ]
    for row in rates[rates.axis == "all"].itertuples():
        lines.append(
            f"| {row.policy} | {row.metric} | {row.successes}/{row.denominator} | "
            f"{row.lower95:.1%}–{row.upper95:.1%} |"
        )
    lines += [
        "",
        "Rates exclude injections coincident with unchanged-control triggers. The "
        "denominator includes planted events in failed trial fits. Null rates use completed "
        "null searches. Intervals use independent targets and allow dependence among all "
        "trials on a star (weighted Hoeffding bounds). The any-null-per-host interval is "
        "exact binomial across hosts.",
        "",
        "[Trials](trials.csv) · [Plant outcomes](plants.csv) · [Raw triggers](events.csv) · "
        "[Recovery by stratum](rates.csv) · [Two-event systems](systems.csv) · "
        "[Paired veto comparison](paired.csv) · [Experiment manifest](experiment.json)",
    ]
    (out / "RESULTS.md").write_text("\n".join(lines) + "\n")
