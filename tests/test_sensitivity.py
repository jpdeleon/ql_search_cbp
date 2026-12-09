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


def test_run_target_records_a_timeout(tmp_path, monkeypatch):
    pytest.importorskip("quicklook.circumbinary")
    import time

    monkeypatch.setattr(inject, "load_frame", lambda *args: time.sleep(5))
    config = inject.InjectionConfig(
        catalog=tmp_path, out_dir=tmp_path, cache_dir=tmp_path, time_limit_s=0.2
    )
    assert inject.run_target("TIC 1", "TESS", config)["status"] == "failed"
    saved = json.loads(inject.result_path(tmp_path, "TIC 1").read_text())
    assert "time limit" in saved["error"] and saved["elapsed_s"] < 2


def test_draw_sample_is_seeded(tmp_path):
    path = tmp_path / "c.csv"
    pd.DataFrame(dict(target=[f"TIC {i}" for i in range(20)], mission="TESS")).to_csv(path)
    assert inject.draw_sample(path, 5, 1) == inject.draw_sample(path, 5, 1)
    assert len(inject.draw_sample(path, 50, 1)) == 20


def event(snr=10.0, dbic=30.0, masked=True, overlap=False, gap=3.0):
    return dict(
        snr=snr,
        delta_bic_systematics=dbic,
        masked_detection={} if masked else None,
        primary_pass="residual",
        eclipse_overlap=overlap,
        recurrent_contact=False,
        duration=0.2,
        dist_to_gap=gap,
    )


def test_criteria_passes():
    c = thresholds.Criteria(snr_min=9, delta_bic_min=20, require_masked=True)
    assert c.passes(event())
    assert not c.passes(event(snr=8))
    assert not c.passes(event(dbic=10))
    assert not c.passes(event(masked=False))
    assert not c.passes(event(overlap=True))
    assert thresholds.Criteria(9, 20, False).passes(event(masked=False))


def test_criteria_rejects_a_box_that_runs_into_a_data_gap():
    c = thresholds.Criteria(9, 20, True)
    assert not c.passes(event(gap=0.05))  # duration 0.2 d: half-box 0.1 d reaches the gap
    assert c.passes(event(gap=0.15))
    assert thresholds.Criteria(9, 20, True, exclude_gap_overlap=False).passes(event(gap=0.05))
    assert "dist_to_gap" in inject.EVENT_KEYS


def test_freeze_refuses_results_without_gap_distances(tmp_path):
    write_injections(tmp_path)
    for path in (tmp_path / "injections").glob("*.json"):  # failed records have no trials
        record = json.loads(path.read_text())
        for trial in record.get("trials", []):
            for e in trial["matched"]:
                e.pop("dist_to_gap")
        path.write_text(json.dumps(record))
    with pytest.raises(ValueError, match="dist_to_gap"):
        thresholds.freeze(tmp_path, tmp_path / "t.yaml")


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


def high_passed_std(time, values, days=1.0):
    window = max(5, round(days / np.median(np.diff(time))))
    smooth = pd.Series(values).rolling(window, center=True, min_periods=1).median()
    return float(np.std(values - smooth.to_numpy()))


def test_null_flux_keeps_slow_variability_and_fast_noise_level():
    # Variable star: 5 ppt variability the binary model does not capture, on
    # top of 1 ppt white noise. Variability slower than the search's 3-day
    # detrend is kept as observed; faster variability is phase-scrambled, so
    # the null matches the real noise level on transit timescales either way.
    for period, keep in ((10.0, True), (3.0, False)):
        frame = synthetic_frame(days=12.0)
        time = frame.time.to_numpy()
        slow = 5e-3 * np.sin(2 * np.pi * (time - time[0]) / period)
        flat = frame.normalized_input.to_numpy() + slow
        frame = frame.assign(normalized_input=flat, flux=flat * 1000.0, raw_flux=flat * 1000.0)
        out = inject.null_flux(
            frame, time, dict(epoch_bjd=2459000.0, period_days=PERIOD), np.random.default_rng(4)
        )
        outside = ~frame.eclipse_mask.to_numpy()
        null_flat = out / 1000.0
        real = high_passed_std(time[outside], flat[outside])
        assert high_passed_std(time[outside], null_flat[outside]) == pytest.approx(real, rel=0.25)
        kept = np.corrcoef(null_flat[outside] - 1, slow[outside])[0, 1]
        assert bool(kept > 0.9) is keep


def test_slow_component_is_gap_and_eclipse_aware():
    time = np.r_[np.arange(0, 3, 0.01), np.arange(5, 8, 0.01)]
    residual = np.r_[np.full(300, 2e-3), np.full(300, -2e-3)]
    valid = np.ones(len(time), bool)
    valid[100:110] = False  # an eclipse: excluded, then interpolated
    residual[100:110] = -0.2
    slow = inject.slow_component(time, residual, valid, window_days=1.0)
    assert np.allclose(slow[:300], 2e-3) and np.allclose(slow[300:], -2e-3)


def binned_std(time, values, hours=2.0):
    keys = np.floor(time / (hours / 24)).astype(int)
    means = pd.Series(values).groupby(keys).mean()
    return float(np.std(means))


def test_fast_noise_matches_hour_scale_red_noise():
    # Quiet star whose residual has 0.2 ppt red noise on ~2 h timescales under
    # 0.4 ppt white noise: an AR(1) at the cadence underestimates binned scatter.
    rng = np.random.default_rng(7)
    time = 2459000.0 + np.arange(0, 20, EXPOSURE)
    red = inject.ar1_noise(time, 1.0, np.exp(-EXPOSURE / (2 / 24)), rng)
    fast = rng.normal(0, 4e-4, len(time)) + 2e-4 * red / np.std(red)
    outside = np.ones(len(time), bool)
    noise = inject.fast_noise(time, fast, outside, np.random.default_rng(8))
    assert binned_std(time, noise) == pytest.approx(binned_std(time, fast), rel=0.3)
    white = rng.normal(0, 4e-4, len(time))
    plain = inject.fast_noise(time, white, outside, np.random.default_rng(9))
    assert binned_std(time, plain) == pytest.approx(binned_std(time, white), rel=0.35)


def old_record(tmp_path, target="TIC 1", **extra):
    config = dict(
        catalog=str(tmp_path),
        out_dir=str(tmp_path),
        cache_dir=str(tmp_path),
        depths_ppt=[8.0],
        durations_hours=[4.0],
        centers_per_class=1,
        n_nulls=2,
        seed=80081,
        quality_bitmask="default",
        fluxtype="pdcsap",
        max_segments=4,
    )
    record = dict(
        target=target,
        mission="TESS",
        status="ok",
        config=config,
        trials=[dict(center_bjd=1.0, matched=[], sham_match=False)],
        null_events=[[]],
        binary_period_days=PERIOD,
        **extra,
    )
    path = inject.result_path(tmp_path, target)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record))
    return path


def test_rerun_nulls_replaces_only_nulls(tmp_path, monkeypatch):
    path = old_record(tmp_path)
    frame = synthetic_frame()
    sources = [dict(exposure_days=EXPOSURE, segment=1)]
    monkeypatch.setattr(inject, "load_frame", lambda t, m, c: ({}, frame.copy(), sources))
    qc = pytest.importorskip("quicklook.circumbinary")

    monkeypatch.setattr(qc, "search", fake_search)
    assert inject.rerun_nulls(tmp_path, "TIC 1")["status"] == "ok"
    record = json.loads(path.read_text())
    assert record["null_model"] == inject.NULL_MODEL
    assert len(record["null_events"]) == 2
    assert record["trials"] == [dict(center_bjd=1.0, matched=[], sham_match=False)]
    assert inject.rerun_nulls(tmp_path, "TIC 1")["status"] == "skipped"


def test_rerun_nulls_keeps_record_on_failure(tmp_path, monkeypatch):
    path = old_record(tmp_path)
    before = path.read_text()

    def broken(*args):
        raise ValueError("no light curve")

    monkeypatch.setattr(inject, "load_frame", broken)
    pytest.importorskip("quicklook.circumbinary")
    result = inject.rerun_nulls(tmp_path, "TIC 1")
    assert result["status"] == "failed" and "no light curve" in result["error"]
    assert path.read_text() == before


def test_freeze_refuses_mixed_null_models(tmp_path):
    from cbpsurvey.sensitivity import thresholds

    old_record(tmp_path, "TIC 1")
    old_record(tmp_path, "TIC 2", null_model=inject.NULL_MODEL)
    with pytest.raises(ValueError, match="Mixed null models"):
        thresholds.load_results(tmp_path)


def test_cli_renull(tmp_path, monkeypatch):
    from cbpsurvey.sensitivity import commands

    old_record(tmp_path, "TIC 1", null_model=inject.NULL_MODEL)
    seen = []
    monkeypatch.setattr(commands, "run_parallel", lambda fn, jobs, workers: seen.extend(jobs) or [])
    assert cli.main(["sensitivity", "renull", str(tmp_path), "--workers", "2"]) == 0
    assert seen == [(tmp_path, "TIC 1")]


def test_slow_component_does_not_copy_transit_length_dips():
    # A null must not inherit real dips the search could detect: anything
    # shorter than about a day goes to the phase-scrambled fast part.
    time = np.arange(0, 12, 2 / 1440)
    dip = np.where(abs(time - 6.0) < 0.45, -3e-3, 0.0)
    slow = inject.slow_component(time, dip, np.ones(time.size, dtype=bool))
    assert abs(slow[abs(time - 6.0) < 0.05]).max() < 1e-3


def test_null_model_names_the_slow_window():
    assert inject.SLOW_WINDOW_DAYS == 3.0
    assert inject.NULL_MODEL.endswith("3d")


def test_surrogate_does_not_leak_slow_power_into_fast_noise():
    # 3 ppt slow drift plus 1 ppt white noise, with frequent eclipse gaps:
    # neither the gaps nor the chunk's end-to-start jump may add broadband noise.
    rng = np.random.default_rng(7)
    time = np.arange(0, 6, 2 / 1440)
    values = 3e-3 * (time / 6.0) + 2e-3 * np.sin(2 * np.pi * time / 2.5)
    values = values + rng.normal(0, 1e-3, time.size)
    valid = (time % 0.8) > 0.08  # an eclipse every 0.8 d
    noise = inject.surrogate(values, valid, np.random.default_rng(1))
    assert high_passed_std(time, noise) == pytest.approx(1e-3, rel=0.2)


def test_nulls_are_built_from_the_light_curve_before_prewhitening(tmp_path):
    frame, sources = synthetic_frame(), [dict(exposure_days=EXPOSURE, segment=1)]
    config = inject.InjectionConfig(
        catalog=tmp_path, out_dir=tmp_path, cache_dir=tmp_path, depths_ppt=(8.0,), n_nulls=1
    )
    searched = []

    def flattening_search(frame, sources, prior):
        result = fake_search(frame, sources, prior)
        searched.append(frame.flux.to_numpy().copy())
        frame["flux"] = 5 * frame.flux  # a change a null must not inherit
        return result

    inject.run_trials(
        "TIC 1", {}, frame, sources, config, flattening_search, null_base_search=fake_search
    )

    assert np.median(searched[-1]) == pytest.approx(1000.0, rel=0.01)


def test_injection_records_keep_the_raw_depth():
    assert inject.trim([dict(t0=1.0, raw_depth=2e-3)])[0]["raw_depth"] == 2e-3


def test_cli_inject_passes_prewhiten_and_null_count(tmp_path, monkeypatch):
    seen = {}
    monkeypatch.setattr(commands, "run_injections", lambda *args, **kwargs: seen.update(kwargs))
    cli.main(
        ["sensitivity", "inject", "c.csv", "--out", str(tmp_path), "--prewhiten", "--nulls", "9"]
    )
    assert seen == {"prewhiten": True, "n_nulls": 9}
