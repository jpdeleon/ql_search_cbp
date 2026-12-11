"""Replay one veto exception per matched plant and inspect coincident/equal-phase photometry."""

import argparse
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from cbpsurvey.search.lightcurves import cached_lightcurves, safe_name
from cbpsurvey.search.runner import archive_path
from cbpsurvey.sensitivity.replay import SurveyPass
from cbpsurvey.sensitivity.thresholds import load_criteria
from cbpsurvey.vetting.novelty import load_references


class OneException(SurveyPass):
    def rank_events(self, events, target, archive):
        flags = events.copy()
        # Other triggers, including other events on the same star, keep every veto.
        mask = flags.event_id.eq(self.event_id)
        if mask.sum() != 1 or not flags.loc[mask, self.flag].item():
            raise ValueError("Requested diagnostic gate was not set")
        flags.loc[mask, self.flag] = False
        return super().rank_events(flags, target, archive)


def load(path):
    with zipfile.ZipFile(path) as z:
        return json.loads(z.read("search.json")), pd.read_csv(z.open("lightcurve.csv"))


def window(g, t0, d):
    dt = (g.time - t0) / d
    row = dict(center=t0, inside=int((abs(dt) <= 0.5).sum()))
    for col in ("flux", "raw_flux", "residual_flux"):
        core = g.loc[abs(dt) <= 0.5, col].dropna()
        left = g.loc[dt.between(-1.5, -0.5, inclusive="left"), col].dropna()
        right = g.loc[dt.between(0.5, 1.5, inclusive="right"), col].dropna()
        row[col + "_ppt"] = (
            1000 * (1 - core.median() / pd.concat([left, right]).median())
            if min(len(core), len(left), len(right)) >= 3
            else np.nan
        )
    return row


def audit(run, out):
    events = pd.read_csv(run / "events.csv").query("policy == 'frozen'")
    criteria = load_criteria(Path("config/thresholds.yaml"))
    catalog = pd.read_csv("catalog/ijspeert2024_v20261207/selected_ijspeert_detached.csv")
    refs = load_references(Path("data/raw/novelty"))
    cache = Path("data/lightcurves")
    dispositions, geometry, cycles = [], [], []
    for host, flag, reduction in [
        ("TIC 448313205", "common_time", "plain"),
        ("TIC 262696097", "eclipse_overlap", "variable"),
    ]:
        row = events[
            (events.target == host)
            & (events.trial == "plant-3-1")
            & (events.reduction == reduction)
            & (events.snr >= criteria.snr_min)
            & (events.delta_bic_systematics >= criteria.delta_bic_min)
            & events[flag]
        ].squeeze()
        source = run / "trials" / safe_name(host) / row.trial / f"{reduction}.zip"
        directory = Path("runs") / (
            "ijspeert2024_sines" if reduction == "variable" else "ijspeert2024_v20261207"
        )
        ctx = OneException(directory, criteria, catalog, refs, cache)
        ctx.flag, ctx.event_id = flag, row.event_id
        post = ctx.replay(host, source, False).set_index("event_id").loc[row.event_id]
        dispositions.append(
            dict(
                target=host,
                event_id=row.event_id,
                first_loss=row.stage,
                after_exception=post.stage,
                reason=post.reason,
                priority=post.priority,
                rank=post.get("rank"),
            )
        )
        if flag == "common_time":
            other = ctx.baseline[ctx.baseline.target != host]
            matched = other[(other.t0 - row.t0).abs() <= (other.duration + row.duration) / 2]
            for ev in pd.concat([row.to_frame().T, matched]).itertuples():
                ap = source if ev.target == host else archive_path(directory, ev.target)
                result, curve = load(ap)
                label = next(
                    i
                    for i, s in enumerate(result["sources"])
                    if str(s["segment"]) == str(ev.segment)
                )
                _, files = cached_lightcurves(ev.target, "TESS", cache, [int(ev.segment)])
                with fits.open(files[0]) as hdus:
                    header = hdus[0].header.copy()
                    header.update(hdus[1].header)
                for when, t0, dur in [("plant", row.t0, row.duration), ("own", ev.t0, ev.duration)]:
                    geometry.append(
                        dict(
                            target=ev.target,
                            event_id=ev.event_id,
                            epoch=when,
                            camera=header["CAMERA"],
                            ccd=header["CCD"],
                            sector=ev.segment,
                            offset_hours=(ev.t0 - row.t0) * 24,
                            **window(curve[curve.source == label], t0, dur),
                        )
                    )
        else:
            for name in (row.trial, "control"):
                res, curve = load(source.parent.parent / name / source.name)
                period = res["binary_fit"]["period_days"]
                for label, g in curve.groupby("source"):
                    for n in range(
                        int(np.ceil((g.time.min() - row.t0) / period)),
                        int(np.floor((g.time.max() - row.t0) / period)) + 1,
                    ):
                        cycles.append(
                            dict(
                                trial=name,
                                cycle=n,
                                source=label,
                                **window(g, row.t0 + n * period, row.duration),
                            )
                        )
    for name, rows in [
        ("veto_exceptions", dispositions),
        ("coincidences", geometry),
        ("same_phase", cycles),
    ]:
        pd.DataFrame(rows).to_csv(out / f"{name}.csv", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    audit(args.run, args.out)
