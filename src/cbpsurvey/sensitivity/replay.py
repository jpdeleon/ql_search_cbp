"""Replay independent trial archives against contemporaneous survey events."""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ..catalog.release import code_revision
from ..search import aggregate
from ..search.lightcurves import cached_lightcurves, safe_name
from ..search.runner import archive_path
from ..vetting.centroid import event_centroid
from ..vetting.novelty import load_references
from ..vetting.shortlist import build_shortlist, funnel, read_events
from .thresholds import load_criteria

DISPOSITIONS = ("shortlist", "known_recoveries", "tertiary_candidates", "vetting_rejected")


class SurveyPass:
    def __init__(self, directory, criteria, catalog, refs, cache):
        self.directory = directory
        self.baseline = read_events(directory / "events.csv")
        self.criteria, self.catalog, self.refs, self.cache = criteria, catalog, refs, cache
        self.vetted = {}
        self.phase = {
            shorter: aggregate.flag_repeated_phase(self.baseline, shorter_duration=shorter)
            for shorter in (False, True)
        }

    def vet_host(self, archive, events, survivors):
        # After the common-time flag, production vetting is target-local until ranking.
        key = (archive, tuple(survivors.event_id))
        if key not in self.vetted:
            with TemporaryDirectory() as tmp:
                root = Path(tmp)
                link = archive_path(root, events.target.iloc[0])
                link.parent.mkdir()
                link.symlink_to(archive.resolve(strict=True))
                events.to_csv(root / "events.csv", index=False)
                build_shortlist(root, self.criteria, self.catalog, self.refs, self.cache, root)
                tables = []
                for stage in DISPOSITIONS:
                    rows = pd.read_csv(root / f"{stage}.csv")
                    if not rows.empty:
                        tables.append(rows.assign(stage=stage))
                self.vetted[key] = pd.concat(tables, ignore_index=True)
        return self.vetted[key]

    def replay(self, target, archive, shorter):
        result = aggregate.read_archive(archive)
        if result["target"] != target:
            raise ValueError(f"Archive target mismatch in {archive}")
        trial = pd.DataFrame(aggregate.event_rows(result))
        other = self.baseline[self.baseline.target != target].copy()
        other["repeated_phase"] = self.phase[shorter].loc[other.index]
        if not trial.empty:
            trial["depth_ratio_masked"] = trial.comparison_depth / trial.depth
            trial["repeated_phase"] = aggregate.flag_repeated_phase(trial, shorter_duration=shorter)
        events = pd.concat([other, trial], ignore_index=True)
        events["common_time_targets"] = aggregate.count_common_time(events)
        events["common_time"] = events.common_time_targets >= aggregate.COMMON_TIME_MIN_TARGETS - 1
        return self.rank_events(events, target, archive)

    def rank_events(self, events, target, archive):
        """Apply production gates and rank the complete flagged survey event table."""
        passed, _ = funnel(events, self.criteria)
        tables = []
        for host, group in passed.groupby("target"):
            path = archive if host == target else archive_path(self.directory, host)
            tables.append(self.vet_host(path, events[events.target == host], group))
        table = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()
        if not table.empty:
            table["event_index"] = table.event_id.str.rsplit("#", n=1).str[-1].astype(int)
            kept = table[table.stage == "shortlist"].sort_values(["target", "event_index"])
            kept = kept.sort_values("score", ascending=False)
            table.loc[kept.index, "rank"] = np.arange(1, len(kept) + 1)
            table = table[table.target == target].set_index("event_id")
        raw = events[events.target == target].copy()
        raw["stage"] = ""
        raw["reason"] = ""
        raw["priority"] = pd.Series(index=raw.index, dtype=object)
        raw["stage_index"] = 0
        for idx, event in raw.iterrows():
            if event.event_id in table.index:
                row = table.loc[event.event_id]
                raw.loc[idx, ["stage", "reason"]] = [row.stage, row.get("vetting_status", "")]
                for field in ("rank", "priority", "centroid_sigma", "score"):
                    raw.loc[idx, field] = row[field]
            else:
                _, steps = funnel(raw.loc[[idx]], self.criteria)
                first = next(i for i, step in enumerate(steps) if step["remaining"] == 0)
                raw.loc[idx, ["stage", "stage_index"]] = [steps[first]["step"], first]
        return raw


def match(table, center, hours):
    return table[(table.t0 - center).abs() <= hours / 48]


def disposition(events):
    if events.empty:
        return dict(detected=False, shortlisted=False, high=False, outcome="no matching trigger")
    # Prefer a final survivor, then a diverted or vetted event, then a raw match.
    stage_order = {stage: i for i, stage in enumerate(DISPOSITIONS)}
    best = (
        events.assign(order=events.stage.map(stage_order).fillna(len(stage_order)))
        .sort_values(["order", "stage_index", "snr"], ascending=[True, False, False])
        .iloc[0]
    )
    return dict(
        detected=True,
        shortlisted=best.stage == "shortlist",
        high=bool(((events.stage == "shortlist") & (events.get("priority") == "high")).any()),
        outcome=best.stage,
        reason=best.reason,
        event_id=best.event_id,
        reduction=best.reduction,
        priority=best.get("priority"),
        rank=best.get("rank"),
        centroid_sigma=best.get("centroid_sigma"),
    )


def coverage(archive, center, hours, files):
    """Exact in-window cadence counts and availability of a centroid measurement."""
    with zipfile.ZipFile(archive) as zf, zf.open("lightcurve.csv") as stream:
        frame = pd.read_csv(
            stream, usecols=["time", "raw_flux", "residual_flux", "masked_flat_flux"]
        )
    inside = frame[(frame.time - center).abs() <= hours / 48]
    return dict(
        residual_cadences=int(inside.residual_flux.notna().sum()),
        masked_cadences=int(inside.masked_flat_flux.notna().sum()),
        raw_cadences=int(inside.raw_flux.notna().sum()),
        centroid_available=event_centroid(files, center, hours / 24)["centroid_ok"] is not None,
    )


def score(out, baseline, variable_run, criteria_path, refs_path):
    manifest = json.loads((out / "experiment.json").read_text())
    criteria = load_criteria(criteria_path)
    catalog = pd.read_csv(manifest["catalog"])
    refs = load_references(refs_path)
    contexts = {
        key: SurveyPass(directory, criteria, catalog, refs, Path(manifest["cache"]))
        for key, directory in (("plain", baseline), ("variable", variable_run))
    }
    inputs = [
        criteria_path,
        refs_path / "manifest.json",
        baseline / "events.csv",
        variable_run / "events.csv",
        Path(manifest["sample"]),
        Path(manifest["catalog"]),
    ]
    provenance = {
        "code_revision": code_revision(),
        "inputs_sha256": {
            str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs
        },
    }
    (out / "replay.json").write_text(json.dumps(provenance, indent=2))
    event_rows, plants, trials, archives = [], [], [], []
    for target in manifest["targets"]:
        root = out / "trials" / safe_name(target)
        records = json.loads((root / "records.json").read_text())
        expected = {"control"} | {f"plant-{i}-{j}" for i in range(4) for j in range(2)}
        expected.update(f"null-{i}" for i in range(manifest["nulls"]))
        if records[0]["trial"] != "control" or (
            records[0]["status"] == "ok" and {rec["trial"] for rec in records} != expected
        ):
            raise ValueError(f"Incomplete trial archives for {target}")
        mission = catalog.loc[catalog.target == target, "mission"].item()
        cached = cached_lightcurves(target, mission, Path(manifest["cache"]), None)
        files = cached[1] if cached else []
        diagnostics = {}
        for shorter in (False, True):
            policy = "shorter" if shorter else "frozen"
            for rec in records:
                name = rec["trial"]
                common = dict(target=target, trial=name, policy=policy, status=rec["status"])
                tables = []
                if rec["status"] == "ok":
                    for reduction, ctx in contexts.items():
                        archive = root / name / f"{reduction}.zip"
                        if reduction == "plain" or (
                            rec.get("variable_selected", archive.exists())
                            and "variable_error" not in rec
                        ):
                            if not shorter:
                                digest = hashlib.sha256()
                                with archive.open("rb") as stream:
                                    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                                        digest.update(chunk)
                                archives.append(
                                    dict(
                                        target=target,
                                        trial=name,
                                        reduction=reduction,
                                        path=str(archive.relative_to(out)),
                                        sha256=digest.hexdigest(),
                                    )
                                )
                            raw = ctx.replay(target, archive, shorter).assign(reduction=reduction)
                            tables.append(raw)
                            event_rows.extend(raw.assign(**common).to_dict("records"))
                if tables:
                    table = pd.concat(tables, ignore_index=True)
                else:
                    table = pd.DataFrame(columns=["stage", "t0"])
                if name == "control":
                    control = table
                trials.append(
                    dict(
                        **common,
                        raw=len(table),
                        survivors=sum(table.stage == "shortlist"),
                        error=rec.get("error"),
                        variable_error=rec.get("variable_error"),
                        variable_searched=(root / name / "variable.zip").exists(),
                        variability_ratio=records[0].get("variability_ratio"),
                        expected_events=rec.get("count", 0),
                    )
                )
                for j, center in enumerate(rec.get("centers", [])):
                    if rec["status"] == "no eligible placement":
                        continue
                    if (name, j) not in diagnostics and rec["status"] == "ok":
                        diagnostics[name, j] = coverage(
                            root / name / "plain.zip", center, rec["hours"], files
                        )
                    plants.append(
                        dict(
                            **common,
                            event=j + 1,
                            center=center,
                            hours=rec["hours"],
                            depth=rec["depth"],
                            edge=rec["edge"],
                            system_size=rec["count"],
                            **diagnostics.get((name, j), {}),
                            sham_match=not match(control, center, rec["hours"]).empty,
                            **dict(
                                disposition(match(table, center, rec["hours"])),
                                **({"outcome": "fit failed"} if rec["status"] != "ok" else {}),
                            ),
                        )
                    )
    pd.DataFrame(archives, columns=["target", "trial", "reduction", "path", "sha256"]).to_csv(
        out / "archives.csv", index=False
    )
    for name, rows in (("events", event_rows), ("plants", plants), ("trials", trials)):
        table = pd.DataFrame(rows)
        if table.empty:
            columns = ["target", "trial", "policy", "status"]
            if name == "plants":
                columns += [
                    "event",
                    "sham_match",
                    "hours",
                    "depth",
                    "edge",
                    "system_size",
                    "detected",
                    "shortlisted",
                    "high",
                ]
            elif name == "events":
                columns += ["event_id", "reduction", "t0", "stage"]
            table = pd.DataFrame(columns=columns)
        table.to_csv(out / f"{name}.csv", index=False)
