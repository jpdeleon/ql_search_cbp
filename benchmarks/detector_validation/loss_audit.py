"""Measure signal transfer and blind-grid losses on matched plant/control photometry."""

import argparse
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from detector import local_snr
from quicklook import single_event as se

from cbpsurvey.search.lightcurves import safe_name
from cbpsurvey.search.rednoise import fail_closed
from cbpsurvey.sensitivity.inject import injection_profile


def read(path):
    with zipfile.ZipFile(path) as z:
        return json.loads(z.read("search.json")), pd.read_csv(
            z.open("lightcurve.csv"), float_precision="round_trip"
        )


def paired_depth(trial, control, time, center, duration, exposure):
    # Independent linear baseline plus an exposure-integrated signal on common samples.
    use = np.isfinite(trial + control) & (abs(time - center) <= 2.5 * duration)
    t = time[use]
    if (
        min(
            sum(t < center - duration / 2),
            sum(t > center + duration / 2),
            sum(abs(t - center) <= duration / 2),
        )
        < 2
    ):
        return np.nan
    profile = injection_profile(t, center, duration, exposure)
    design = np.column_stack((np.ones(len(t)), (t - center) / duration, -profile))
    coef, _, rank, _ = np.linalg.lstsq(
        design, (trial[use] - control[use]) / np.median(control[use]), rcond=None
    )
    return 1000 * coef[-1] if rank == 3 else np.nan


def grid_stats(time, flux, center, duration):
    with fail_closed():
        grid = se.single_event_search(time, flux)
        idx = np.flatnonzero(
            (abs(grid.grid_t0 - center) <= duration / 2) & np.isfinite(grid.grid_snr)
        )
        t, f = se._prepare(time, flux)
        if len(t) < 20:
            return {}
        cad = se._cadence(t)
        cs = np.r_[0.0, np.cumsum(f)]
        red = se._red_scale(t, cs, duration, cad)
        depth, weight = se._box_depth(t, cs, np.array([center]), duration, cad)
        noise = max(se._point_scatter(f) * np.sqrt(weight[0]), red)
        # Quicklook returns zero S/N for infinite red noise. Count a location
        # only when at least one duration can actually be normalized there.
        testable = np.zeros(len(idx), dtype=bool)
        for d in grid.durations:
            if np.isfinite(se._red_scale(t, cs, d, cad)):
                box, _ = se._box_depth(t, cs, grid.grid_t0[idx], d, cad)
                testable |= np.isfinite(box)
        row = dict(
            red_noise_ppt=red * 1000,
            box_depth_ppt=depth[0] * 1000,
            noise_ppt=noise * 1000,
            finite_boxes=int(testable.sum()),
        )
        if len(idx):
            i = idx[np.argmax(grid.grid_snr[idx])]
            peaks = se._pick_peaks(
                grid.grid_t0, grid.grid_snr, grid.grid_duration, grid.snr_min, se.MAX_EVENTS
            )
            selected = [j for j in peaks if abs(grid.grid_t0[j] - center) <= duration / 2]
            if selected:
                j = selected[0]
                refined, d = se.refine_event(
                    t, f, grid.grid_t0[j], grid.grid_duration[j], grid.durations
                )
                refined_depth, _, dbic, _ = se._compare_models(t, f, refined, d)
                row.update(
                    refined_offset_h=24 * (refined - center),
                    refined_dbic=dbic,
                    refined_depth_ppt=1000 * refined_depth,
                )
            row.update(
                peak_snr=grid.grid_snr[i],
                peak_duration_h=grid.grid_duration[i] * 24,
                emitted_in_channel=any(abs(e.t0 - center) <= duration / 2 for e in grid.events),
                selected=any(abs(grid.grid_t0[j] - center) <= duration / 2 for j in peaks),
            )
        return row


def audit(run):
    truth = pd.read_csv(run / "plants.csv").query("policy == 'frozen'")
    out = []
    for target, group in truth.groupby("target"):
        root = run / "trials" / safe_name(target)
        controls = {p.stem: read(p)[1] for p in (root / "control").glob("*.zip")}
        nulls = {p: read(p)[1] for p in root.glob("null-*/*.zip")}
        for trial, plants in group.groupby("trial"):
            for path in sorted((root / trial).glob("*.zip")):
                result, frame = read(path)
                ctrl = controls.get(path.stem)
                if ctrl is not None and not np.array_equal(frame.time, ctrl.time):
                    raise ValueError("Control and plant time grids differ")
                for w in plants.itertuples():
                    duration = w.hours / 24
                    for label, source in frame.groupby("source"):
                        for ids in np.split(
                            source.index, np.flatnonzero(np.diff(source.time) > 0.5) + 1
                        ):
                            chunk = frame.loc[ids]
                            t = chunk.time.to_numpy()
                            if not t.min() <= w.center <= t.max():
                                continue
                            exposure = result["sources"][label]["exposure_days"]
                            for col in ("residual_flux", "masked_flat_flux"):
                                flux = chunk[col].to_numpy()
                                row = dict(
                                    target=target,
                                    trial=trial,
                                    event=w.event,
                                    reduction=path.stem,
                                    channel=col,
                                    center=w.center,
                                    duration_h=w.hours,
                                    depth=w.depth,
                                    sham=w.sham_match,
                                    detected=w.detected,
                                    outcome=w.outcome,
                                    usable=sum(
                                        np.isfinite(flux) & (abs(t - w.center) <= duration / 2)
                                    ),
                                    matched_in_archive=any(
                                        abs(e["t0"] - w.center) <= duration / 2
                                        for e in result["events"]
                                    ),
                                )
                                row.update(grid_stats(t, flux, w.center, duration))
                                if ctrl is not None:
                                    reference = ctrl.loc[ids, col].to_numpy()
                                    row["retained_fraction"] = (
                                        paired_depth(
                                            flux, reference, t, w.center, duration, exposure
                                        )
                                        / w.depth
                                    )
                                    sham = grid_stats(t, reference, w.center, duration)
                                    row["control_noise_ppt"] = sham.get("noise_ppt")
                                    row["control_peak_snr"] = sham.get("peak_snr")
                                    for stage in ("flux", "normalized_input", "subtracted"):
                                        if stage == "subtracted":
                                            v = chunk.normalized_input - chunk.binary_model + 1
                                            c = (
                                                ctrl.loc[ids, "normalized_input"]
                                                - ctrl.loc[ids, "binary_model"]
                                                + 1
                                            )
                                        else:
                                            v, c = chunk[stage], ctrl.loc[ids, stage]
                                        row[stage + "_retained"] = (
                                            paired_depth(
                                                v.to_numpy(),
                                                c.to_numpy(),
                                                t,
                                                w.center,
                                                duration,
                                                exposure,
                                            )
                                            / w.depth
                                        )
                                for null_path, null in nulls.items():
                                    if null_path.stem != path.stem:
                                        continue
                                    if not np.array_equal(frame.time, null.time):
                                        raise ValueError("Null and plant time grids differ")
                                    nt, nf = se._prepare(t, null.loc[ids, col].to_numpy())
                                    if len(nt) < 20:
                                        continue
                                    cad = se._cadence(nt)
                                    cs = np.r_[0.0, np.cumsum(nf)]
                                    center = np.array([w.center])
                                    d, inv_n = se._box_depth(nt, cs, center, duration, cad)
                                    with fail_closed():
                                        noise = max(
                                            se._point_scatter(nf) * np.sqrt(inv_n[0]),
                                            se._red_scale(nt, cs, duration, cad),
                                        )
                                        local = local_snr(
                                            nt, cs, center, duration, cad, se._point_scatter(nf)
                                        )[0]
                                    prefix = null_path.parent.name
                                    row[prefix + "_noise_ppt"] = 1000 * noise
                                    row[prefix + "_box_snr"] = d[0] / noise
                                    row[prefix + "_local_snr"] = local
                                out.append(row)
    rows = pd.DataFrame(out)
    summaries = []
    for key, g in rows.groupby(["target", "trial", "event"]):
        best = g.peak_snr.max()
        category = (
            "raw trigger"
            if g.detected.iloc[0]
            else "no finite cadence"
            if not g.usable.any()
            else "no testable box"
            if not g.finite_boxes.fillna(0).any()
            else "below raw threshold"
            if best < se.SNR_MIN
            else "peak suppressed"
            if not g.selected.eq(True).any()
            else "post-selection loss"
        )
        summaries.append(
            dict(
                zip(["target", "trial", "event"], key, strict=True),
                category=category,
                peak_snr=best,
                sham=g.sham.iloc[0],
                depth=g.depth.iloc[0],
                retained_fraction=g.retained_fraction.max(),
                usable=g.usable.max(),
            )
        )
    return rows, pd.DataFrame(summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    rows, summary = audit(args.run)
    rows.to_csv(args.out / "channels.csv", index=False)
    summary.to_csv(args.out / "losses.csv", index=False)
