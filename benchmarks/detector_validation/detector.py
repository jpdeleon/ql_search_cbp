"""Paired blind detector experiment on complete archived binary reductions."""

import argparse
import hashlib
import json
import shutil
import zipfile
from contextlib import nullcontext
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd
from quicklook import circumbinary as cb
from quicklook import single_event as se
from quicklook.circumbinary_orbits import link_events

from cbpsurvey.search.pool import run_parallel
from cbpsurvey.search.rednoise import MAD_TO_SIGMA, MIN_BOXES, fail_closed

# Freeze a single alternative on the pilot. Local estimates use +/- ten
# durations (at least one day) and equal local and whole-chunk variance.
LOCAL_HALF_DURATIONS = 10
MIN_LOCAL_DAYS = 1.0
LOCAL_MIN_BOXES = 20


def local_snr(time, csum, grid, dur, cadence, sigma):
    depth, weight = se._box_depth(time, csum, grid, dur, cadence)
    probes = np.arange(time[0], time[-1], max(dur / 2, cadence))
    boxes, _ = se._box_depth(time, csum, probes, dur, cadence)
    valid = np.isfinite(boxes)
    centers, boxes = probes[valid], boxes[valid]
    if len(boxes) < MIN_BOXES:
        return depth / np.inf

    def mad(values):
        return MAD_TO_SIGMA * np.median(abs(values - np.median(values)))

    global_scale = mad(boxes)
    half = max(MIN_LOCAL_DAYS, LOCAL_HALF_DURATIONS * dur)
    # Estimate at spaced knots rather than at every highly overlapping trial center.
    knots = np.r_[np.arange(time[0], time[-1], half / 2), time[-1]]
    scale = []
    for t in knots:
        lo, hi = np.searchsorted(centers, [t - half, t + half])
        scale.append(
            np.hypot(global_scale, mad(boxes[lo:hi])) / np.sqrt(2)
            if hi - lo >= LOCAL_MIN_BOXES
            else global_scale
        )
    noise = np.maximum(sigma * np.sqrt(weight), np.interp(grid, knots, scale))
    return depth / noise


def detect(frame, result, local):
    events = []
    fit = result["binary_fit"]
    for label, g in frame.groupby("source"):
        exposure = result["sources"][label]["exposure_days"]
        for ids in np.split(g.index, np.flatnonzero(np.diff(g.time) > 0.5) + 1):
            if len(ids) < 20:
                continue
            chunk = frame.loc[ids]
            t = chunk.time.to_numpy()
            r = chunk.residual_flux.to_numpy()
            m = chunk.masked_flat_flux.to_numpy()
            eclipse = chunk.eclipse_mask.to_numpy()
            with fail_closed(), patch.object(se, "_box_snr", local_snr) if local else nullcontext():
                for e, primary, masked in cb.chunk_detections(t, r, m, eclipse):
                    dt = abs(t - e.t0)
                    inside = dt <= e.duration / 2
                    flank = (~inside) & (dt <= 1.5 * e.duration)
                    events.append(
                        dict(
                            **asdict(e),
                            source=int(label),
                            exposure_days=exposure,
                            local_fit=cb.measure_dip(
                                t,
                                r if primary == "residual" else m,
                                chunk.normalized_error.to_numpy(),
                                exposure,
                                e,
                            ),
                            primary_pass=primary,
                            masked_detection=asdict(masked) if masked else None,
                            raw_depth=cb.local_depth(chunk.raw_flux.to_numpy(), inside, flank),
                            comparison_depth=cb.local_depth(m, inside, flank),
                            binary_phase=((e.t0 - fit["epoch_bjd"]) / fit["period_days"]) % 1,
                            eclipse_overlap=bool(eclipse[inside].any()),
                            comparison_points=int(np.isfinite(m[inside]).sum()),
                        )
                    )
    fit["eclipse_timings"] = cb.eclipse_diagnostics(frame, fit, events)
    return sorted(events, key=lambda e: -e["snr"])


def replay_zip(source, dest, verify=False):
    with zipfile.ZipFile(source) as original:
        result = json.loads(original.read("search.json"))
        curve = original.read("lightcurve.csv")
    from io import BytesIO

    frame = pd.read_csv(BytesIO(curve), float_precision="round_trip")
    if verify:
        recovered = detect(frame, result, False)
        if len(recovered) != len(result["events"]):
            raise ValueError(f"Different baseline trigger count in {source}")
        for first, second in zip(recovered, result["events"], strict=True):
            if (
                first["recurrent_contact"] != second["recurrent_contact"]
                or first["contact"] != second["contact"]
            ):
                raise ValueError(f"Contact classification differs in {source}")
            np.testing.assert_allclose(first["t0"], second["t0"], rtol=0, atol=1e-8)
            for k in ("snr", "duration", "depth", "delta_bic_systematics"):
                np.testing.assert_allclose(first[k], second[k], rtol=1e-7, atol=1e-8)
    result["events"] = detect(frame, result, True)
    result["orbit_search"] = link_events(
        frame, result["binary_fit"], result["events"], result["catalog"]
    )
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        ready = Path(tmp) / "archive.zip"
        with zipfile.ZipFile(ready, "w", compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("search.json", json.dumps(result, allow_nan=False))
            z.writestr("lightcurve.csv", curve)
        ready.replace(dest)
    return dict(target=result["target"], status="ok")


def run(source, out, workers, verify):
    original = json.loads((source / "experiment.json").read_text())
    original["detector_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    original["input_run"] = str(source)
    out.mkdir(parents=True, exist_ok=True)
    marker = out / "experiment.json"
    if marker.exists() and json.loads(marker.read_text()) != original:
        raise ValueError("Existing experiment uses different input or code")
    marker.write_text(json.dumps(original, indent=2))
    jobs = []
    for p in sorted((source / "trials").glob("*/records.json")):
        d = out / p.relative_to(source)
        d.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, d)
        for rec in json.loads(p.read_text()):
            if rec["status"] != "ok":
                continue
            for arc in sorted((p.parent / rec["trial"]).glob("*.zip")):
                dest = out / arc.relative_to(source)
                if not dest.exists():
                    jobs.append((arc, dest, verify))
    return run_parallel(replay_zip, jobs, workers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run(args.source, args.out, args.workers, args.verify)
