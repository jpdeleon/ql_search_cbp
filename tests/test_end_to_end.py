import json
import zipfile

import numpy as np
import pandas as pd

from cbpsurvey.search.aggregate import event_rows, flag_repeated_phase
from cbpsurvey.sensitivity.experiment import make_null, plant
from cbpsurvey.sensitivity.replay import SurveyPass
from cbpsurvey.sensitivity.report import rate
from cbpsurvey.sensitivity.thresholds import Criteria


def result(target, times):
    return dict(
        target=target,
        binary_fit=dict(period_days=10),
        sources=[dict(mission="TESS", segment=1)],
        events=[
            dict(
                t0=t,
                duration=0.1,
                source=0,
                snr=8,
                depth=0.001,
                delta_bic_systematics=30,
                binary_phase=(t / 10) % 1,
                comparison_depth=0.001,
                eclipse_overlap=False,
                recurrent_contact=False,
                dist_to_gap=4,
            )
            for t in times
        ],
    )


def test_replay_replaces_events_and_counts_other_targets(tmp_path):
    # The old event at 20 must disappear. Two different neighbor stars overlap 10.
    rows = sum(
        (
            event_rows(result(host, times))
            for host, times in [("host", [20]), ("a", [10, 10.02]), ("b", [10])]
        ),
        [],
    )
    pd.DataFrame(rows).to_csv(tmp_path / "events.csv", index=False)
    path = tmp_path / "trial.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("search.json", json.dumps(result("host", [10, 22])))
    survey = SurveyPass(tmp_path, Criteria(12, 40, False), pd.DataFrame(), {}, tmp_path)
    events = survey.replay("host", path, False)
    assert list(events.t0) == [10, 22]
    assert list(events.common_time_targets) == [2, 0]
    assert list(events.stage) == ["coincides with events on other targets", "S/N < 12"]


def test_phase_proposal_changes_only_unequal_duration_pairs():
    events = pd.DataFrame(event_rows(result("host", [10, 20.3])))
    events.loc[0, "duration"] = 1
    assert flag_repeated_phase(events).all()
    assert not flag_repeated_phase(events, shorter_duration=True).any()


def test_raw_null_preserves_distinct_channel_and_missing_values():
    rng = np.random.default_rng(417)
    time = np.arange(300) / 48
    flux = 1 + rng.normal(0, 0.001, len(time))
    frame = pd.DataFrame(
        dict(time=time, flux=flux, raw_flux=2 * flux + rng.normal(0, 0.01, len(time)), source=0)
    )
    frame.loc[5, "raw_flux"] = np.nan
    base = frame.assign(normalized_input=flux, binary_model=1.0, eclipse_mask=False)
    null = make_null(frame, base, dict(epoch_bjd=0, period_days=2), rng)
    assert np.isnan(null.raw_flux.iloc[5])
    assert np.nanstd(null.raw_flux / 2 - null.flux) > 0.001
    trial = plant(frame, [dict(exposure_days=1 / 48)], [1.0, 4.0], 4, 8)
    assert np.allclose((frame.flux - trial.flux).iloc[[48, 192]], 0.008 * np.median(flux))
    assert trial.flux.iloc[100] == frame.flux.iloc[100]


def test_interval_does_not_treat_repeated_target_trials_as_new_stars():
    group = pd.DataFrame(dict(target=list("abcd"), recovered=[True, False, True, True]))
    doubled = pd.concat([group, group])
    original = rate(group, group.recovered)
    repeat = rate(doubled, doubled.recovered)
    assert repeat["denominator"] == 2 * original["denominator"]
    assert repeat["upper95"] == original["upper95"]
    assert repeat["lower95"] == original["lower95"]


def test_replay_reports_all_control_failures(tmp_path, monkeypatch):
    from cbpsurvey.sensitivity import replay, report

    catalog = tmp_path / "catalog.csv"
    pd.DataFrame([dict(target="TIC 123", mission="TESS")]).to_csv(catalog, index=False)
    (tmp_path / "experiment.json").write_text(
        json.dumps(
            dict(
                seed=12,
                targets=["TIC 123"],
                cache=str(tmp_path),
                catalog=str(catalog),
                sample=str(catalog),
                nulls=1,
            )
        )
    )
    (tmp_path / "events.csv").write_text("")
    (tmp_path / "manifest.json").write_text("{}")
    criteria = tmp_path / "thresholds.yaml"
    criteria.write_text("criteria: {snr_min: 12, delta_bic_min: 40, require_masked: false}")
    target = tmp_path / "trials/TIC_123"
    target.mkdir(parents=True)
    (target / "records.json").write_text(
        json.dumps([dict(trial="control", status="failed", error="fit")])
    )
    monkeypatch.setattr(replay, "load_references", lambda _: {})
    replay.score(tmp_path, tmp_path, tmp_path, criteria, tmp_path)
    report.summarize(tmp_path)
    assert "0 completed controls" in (tmp_path / "RESULTS.md").read_text()
    assert pd.read_csv(tmp_path / "plants.csv").empty
