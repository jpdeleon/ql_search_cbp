import json
import zipfile

import numpy as np
import pandas as pd
import pytest
import yaml

from cbpsurvey import cli
from cbpsurvey.search import runner
from cbpsurvey.sensitivity import commands, inject, known, thresholds

EXPOSURE = 2 / 1440
PERIOD = 5.0


def synthetic_frame(days=10.0):
    time = 2459000.0 + np.arange(0, days, EXPOSURE)
    phase = ((time - 2459000.0) / PERIOD) % 1
    eclipse = (phase < 0.01) | (phase > 0.99)
    rng = np.random.default_rng(1)
    model = np.where(eclipse, 0.8, 1.0)
    flat = model + rng.normal(0, 1e-3, len(time))
    return pd.DataFrame(
        dict(
            time=time,
            flux=flat * 1000.0,
            raw_flux=flat * 1000.0,
            binary_model=model,
            normalized_input=flat,
            eclipse_mask=eclipse,
            source=0,
        )
    )


def fake_search(frame, sources, prior):
    """Report a dip wherever flux falls well below the median outside eclipse."""
    flux = frame.flux.to_numpy()
    mask = frame.get("eclipse_mask", pd.Series(False, index=frame.index)).to_numpy()
    low = (flux < np.median(flux) * 0.9975) & ~mask
    events = []
    if low.any():
        t0 = float(np.median(frame.time.to_numpy()[low]))
        events.append(
            dict(
                t0=t0,
                duration=0.2,
                depth=0.004,
                snr=12.0,
                delta_bic_systematics=50.0,
                primary_pass="residual",
                masked_detection={"t0": t0},
                binary_phase=0.3,
                eclipse_overlap=False,
                recurrent_contact=False,
            )
        )
    if "eclipse_mask" not in frame:
        frame["eclipse_mask"] = synthetic_frame().eclipse_mask.to_numpy()[: len(frame)]
    return dict(period_days=PERIOD, epoch_bjd=2459000.0), events


def test_injection_profile_is_trapezoid_with_flat_bottom():
    time = np.linspace(-0.5, 0.5, 1001)
    profile = inject.injection_profile(time, 0.0, 0.4, EXPOSURE)
    assert profile[500] == pytest.approx(1.0)
    assert profile[0] == 0.0
    assert 0 < profile[np.searchsorted(time, 0.19)] < 1


def test_eligible_centers_split_clear_and_edge():
    frame = synthetic_frame()
    time, eclipse = frame.time.to_numpy(), frame.eclipse_mask.to_numpy()
    clear = inject.eligible_centers(time[::20], eclipse[::20], 0.2, EXPOSURE * 20, False)
    edge = inject.eligible_centers(time[::20], eclipse[::20], 0.2, EXPOSURE * 20, True)
    assert len(clear) and len(edge)
    assert not eclipse[::20][clear].any()


def test_null_flux_keeps_shape_and_scatter():
    frame = synthetic_frame()
    out = inject.null_flux(
        frame,
        frame.time.to_numpy(),
        dict(epoch_bjd=2459000.0, period_days=PERIOD),
        np.random.default_rng(2),
    )
    ratio = out / frame.flux.to_numpy()
    assert np.std(out[~frame.eclipse_mask] / 1000) == pytest.approx(1e-3, rel=0.3)
    assert np.isfinite(ratio).all()


def test_run_trials_recovers_deep_clear_injections(tmp_path):
    frame = synthetic_frame()
    config = inject.InjectionConfig(
        catalog=tmp_path,
        out_dir=tmp_path,
        cache_dir=tmp_path,
        depths_ppt=(8.0,),
        durations_hours=(4.0,),
        n_nulls=2,
    )
    sources = [dict(exposure_days=EXPOSURE, segment=1)]
    result = inject.run_trials("TIC 1", {}, frame, sources, config, fake_search)
    clear = [t for t in result["trials"] if not t["edge"]]
    assert clear and clear[0]["new_recovery"]
    assert len(result["null_events"]) == 2 and result["segments"] == [1]


def test_run_target_records_failure(tmp_path, monkeypatch):
    pytest.importorskip("quicklook.circumbinary")

    def broken(*args):
        raise ValueError("no data")

    monkeypatch.setattr(inject, "load_frame", broken)
    config = inject.InjectionConfig(catalog=tmp_path, out_dir=tmp_path, cache_dir=tmp_path)
    assert inject.run_target("TIC 1", "TESS", config) == dict(target="TIC 1", status="failed")
    saved = json.loads(inject.result_path(tmp_path, "TIC 1").read_text())
    assert saved["error"] == "no data"


def test_draw_sample_is_seeded(tmp_path):
    path = tmp_path / "c.csv"
    pd.DataFrame(dict(target=[f"TIC {i}" for i in range(20)], mission="TESS")).to_csv(path)
    assert inject.draw_sample(path, 5, 1) == inject.draw_sample(path, 5, 1)
    assert len(inject.draw_sample(path, 50, 1)) == 20


def event(snr=10.0, dbic=30.0, masked=True, overlap=False):
    return dict(
        snr=snr,
        delta_bic_systematics=dbic,
        masked_detection={} if masked else None,
        primary_pass="residual",
        eclipse_overlap=overlap,
        recurrent_contact=False,
    )


def test_criteria_passes():
    c = thresholds.Criteria(snr_min=9, delta_bic_min=20, require_masked=True)
    assert c.passes(event())
    assert not c.passes(event(snr=8))
    assert not c.passes(event(dbic=10))
    assert not c.passes(event(masked=False))
    assert not c.passes(event(overlap=True))
    assert thresholds.Criteria(9, 20, False).passes(event(masked=False))


def write_injections(directory):
    (directory / "injections").mkdir(parents=True)
    trials = [
        dict(
            center_bjd=1.0,
            duration_hours=4.0,
            depth_ppt=8.0,
            edge=False,
            sham_match=False,
            matched=[event(snr=20)],
            new_recovery=True,
            triggers=1,
        ),
        dict(
            center_bjd=2.0,
            duration_hours=4.0,
            depth_ppt=1.0,
            edge=False,
            sham_match=False,
            matched=[event(snr=8, masked=False)],
            new_recovery=True,
            triggers=1,
        ),
        dict(
            center_bjd=3.0,
            duration_hours=4.0,
            depth_ppt=8.0,
            edge=True,
            sham_match=False,
            matched=[],
            new_recovery=False,
            triggers=0,
        ),
    ]
    record = dict(
        target="TIC 1",
        status="ok",
        trials=trials,
        baseline_days=27.0,
        null_events=[[event(snr=8.5, masked=False)], []],
    )
    (directory / "injections" / "TIC_1.json").write_text(json.dumps(record))
    (directory / "injections" / "TIC_2.json").write_text(
        json.dumps(dict(target="TIC 2", status="failed"))
    )


def test_freeze_chooses_best_criteria_without_null_passes(tmp_path):
    write_injections(tmp_path)
    output = tmp_path / "thresholds.yaml"
    frozen = thresholds.freeze(tmp_path, output, max_null_events=0)
    criteria = thresholds.load_criteria(output)
    # S/N 7-8 and no masked requirement would admit the S/N 8.5 null event.
    assert criteria.snr_min >= 9 or criteria.require_masked
    assert frozen["validation"]["null_events_passing"] == 0
    assert frozen["validation"]["failed"] == ["TIC 2"]
    assert frozen["validation"]["false_alarms_per_curve_upper95"] == pytest.approx(1.5)
    assert (tmp_path / "criteria_grid.json").exists()
    assert yaml.safe_load(output.read_text())["rule"].startswith("max clear")


def test_choose_requires_an_allowed_row():
    with pytest.raises(ValueError):
        thresholds.choose([dict(null_events_passing=3)], max_null_events=0)


def test_load_results_requires_files(tmp_path):
    with pytest.raises(ValueError):
        thresholds.load_results(tmp_path)


def test_known_reference_and_scoring():
    reference = known.load_reference()
    assert set(reference.system) == {"Kepler-34", "Kepler-35", "TOI-1338"}
    ref = reference[reference.system == "Kepler-34"]
    time = np.arange(2455220.0, 2455240.0, 0.02)
    events = [
        dict(
            t0=2455227.45,
            duration=0.2,
            snr=11.0,
            eclipse_overlap=False,
            delta_bic_systematics=40.0,
            masked_detection={},
            recurrent_contact=False,
        ),
        dict(t0=2455230.0, duration=0.2, snr=8.0, eclipse_overlap=True),
    ]
    criteria = thresholds.Criteria(9, 20, True)
    result = known.score_target(ref, events, time, criteria)
    assert result["covered"] == 1 and result["recovered"] == 1
    assert result["recovered_passing"] == 1 and result["extra_events"] == 1
    assert result["extra_in_eclipse"] == 1 and result["extra_passing"] == 0


def test_known_reference_requires_columns(tmp_path):
    path = tmp_path / "r.csv"
    path.write_text("system,target\nA,B\n")
    with pytest.raises(ValueError, match="missing"):
        known.load_reference(path)


def test_score_run_and_cli(tmp_path):
    run = tmp_path / "known"
    archive = runner.archive_path(run, "KIC 8572936")
    archive.parent.mkdir(parents=True)
    curve = pd.DataFrame(dict(time=np.arange(2455220.0, 2455240.0, 0.02)))
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr(
            "search.json", json.dumps(dict(events=[dict(t0=2455227.43, duration=0.2, snr=9.0)]))
        )
        zf.writestr("lightcurve.csv", curve.to_csv(index=False))
    assert cli.main(["sensitivity", "score-known", str(run)]) == 0
    windows = pd.read_csv(run / "known_windows.csv")
    assert windows.recovered.sum() == 1
    with pytest.raises(ValueError, match="No benchmark"):
        known.score_run(tmp_path)


def test_benchmark_catalog_from_snapshot(tmp_path):
    snapshot = tmp_path / "v1"
    snapshot.mkdir()
    rows = pd.DataFrame(
        dict(target=list(known.BENCHMARKS), mission="X", period_days=1.0, epoch_bjd=2459000.0)
    )
    rows.to_csv(snapshot / "eb_catalog.csv.gz", index=False)
    out = commands.write_benchmark_catalog(snapshot, tmp_path / "b.csv")
    assert set(pd.read_csv(out).target) == set(known.BENCHMARKS)
    rows.head(1).to_csv(snapshot / "eb_catalog.csv.gz", index=False)
    with pytest.raises(ValueError, match="missing"):
        commands.write_benchmark_catalog(snapshot, tmp_path / "b.csv")


def test_run_known_and_injections_dispatch(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(commands, "run_parallel", lambda fn, jobs, w: calls.append((fn, jobs, w)))
    commands.run_known(tmp_path / "c.csv", tmp_path / "k", tmp_path, 3, False)
    fn, jobs, workers = calls[-1]
    assert fn is runner.run_one and len(jobs) == 3 and workers == 3
    assert jobs[0][2].segments == (4, 5, 6, 7, 8)
    catalog = tmp_path / "s.csv"
    pd.DataFrame(dict(target=["TIC 1", "TIC 2"], mission="TESS")).to_csv(catalog, index=False)
    commands.run_injections(catalog, tmp_path / "inj", tmp_path, 1, 50, 7)
    fn, jobs, workers = calls[-1]
    assert fn is inject.run_target and len(jobs) == 1 and workers == 50
    assert json.loads((tmp_path / "inj" / "sample.json").read_text())["seed"] == 7


def test_repeated_phase_matches_survey_funnel():
    from cbpsurvey.sensitivity import thresholds

    period = 10.0
    events = [
        dict(t0=2459000.0, binary_phase=0.30, duration=0.2),
        dict(t0=2459010.0, binary_phase=0.30, duration=0.2),  # same phase, next cycle
        dict(t0=2459025.0, binary_phase=0.80, duration=0.2),
    ]
    assert thresholds.repeated_phase_flags(events, period) == [True, True, False]
    lone = [dict(t0=2459040.0, binary_phase=0.55, duration=0.2)]
    control = [dict(t0=2459000.5, binary_phase=0.55, duration=0.2)]
    assert thresholds.repeated_phase_flags(lone, period, control) == [True]
    assert thresholds.repeated_phase_flags(lone, float("nan"), control) == [False]
    assert thresholds.repeated_phase_flags([], period) == []
    criteria = thresholds.Criteria(7, 10, False)
    event = dict(snr=20, delta_bic_systematics=50, repeated_phase=True)
    assert not criteria.passes(event)
    assert thresholds.Criteria(7, 10, False, exclude_repeated_phase=False).passes(event)
