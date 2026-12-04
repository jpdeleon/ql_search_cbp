import json
import zipfile

import pandas as pd
import pytest

from cbpsurvey import cli
from cbpsurvey.search import aggregate

PERIOD = 10.0


def event(t0, phase, duration=0.2, overlap=False, masked=None, source=0):
    return dict(
        t0=t0,
        duration=duration,
        depth=1e-3,
        snr=9.0,
        delta_bic_null=50.0,
        delta_bic_systematics=20.0,
        dist_to_gap=2.0,
        n_in=100,
        source=source,
        exposure_days=0.0014,
        local_fit=dict(t0=t0, t0_err=0.01, duration_err=0.02, depth_err=1e-4),
        primary_pass="residual",
        masked_detection=masked,
        raw_depth=1e-3,
        comparison_depth=8e-4,
        comparison_points=50,
        binary_phase=phase,
        eclipse_overlap=overlap,
        recurrent_contact=False,
    )


def write_run(tmp_path, results, failures=()):
    run = tmp_path / "run"
    (run / "status").mkdir(parents=True)
    (run / "archives").mkdir()
    for result in results:
        name = result["target"].replace(" ", "_")
        archive = run / "archives" / f"{name}.zip"
        with zipfile.ZipFile(archive, "w") as zf:
            zf.writestr("search.json", json.dumps(result))
        status = dict(
            target=result["target"], status="ok", quicklook="x", archive=f"archives/{name}.zip"
        )
        (run / "status" / f"{name}.json").write_text(json.dumps(status))
    for target in failures:
        status = dict(
            target=target, status="failed", quicklook="x", error="bad fit", traceback="..."
        )
        (run / "status" / f"{target.replace(' ', '_')}.json").write_text(json.dumps(status))
    (run / "run_config.json").write_text(json.dumps(dict(workers=2)))
    return run


def result(target, events):
    return dict(
        target=target,
        sources=[dict(mission="TESS", segment=5)],
        binary_fit=dict(period_days=PERIOD, epoch_bjd=2459000.0, eccentricity=0.1),
        events=events,
    )


def test_collect_flags_repeated_phase_common_time_and_clean(tmp_path):
    results = [
        # Same binary phase in two different cycles: model residual.
        result("TIC 1", [event(2459001.0, 0.30), event(2459021.0, 0.30)]),
        # Clean, masked-confirmed event.
        result("TIC 2", [event(2459105.0, 0.62, masked=dict(t0=2459105.0))]),
        # Three targets share one timestamp: instrumental.
        result("TIC 3", [event(2459200.0, 0.1)]),
        result("TIC 4", [event(2459200.02, 0.4)]),
        result("TIC 5", [event(2459199.98, 0.7, overlap=True)]),
    ]
    run = write_run(tmp_path, results, failures=["TIC 9"])
    targets, events = aggregate.collect(run)
    by_id = events.set_index("event_id")
    assert by_id.loc["TIC 1#1", "repeated_phase"] and by_id.loc["TIC 1#2", "repeated_phase"]
    assert by_id.loc["TIC 2#1", "masked_confirmed"] and by_id.loc["TIC 2#1", "clean"]
    assert by_id.loc["TIC 3#1", "common_time_targets"] == 2
    assert by_id.loc["TIC 3#1", "common_time"]
    assert by_id.loc["TIC 2#1", "depth_ratio_masked"] == pytest.approx(0.8)
    assert events.clean.sum() == 1
    assert targets.set_index("target").loc["TIC 1", "fit_eccentricity"] == pytest.approx(0.1)

    summary = aggregate.summarize(run, targets, events)
    assert summary["targets_attempted"] == 6 and summary["targets_searched"] == 5
    assert summary["failures_by_error"] == {"bad fit": 1}
    assert summary["events_clean"] == 1 and summary["targets_with_clean_events"] == 1


def test_same_phase_same_cycle_is_not_repeated():
    events = pd.DataFrame(
        dict(
            target=["A", "A"],
            t0=[100.0, 100.5],
            binary_phase=[0.3, 0.3],
            binary_period_days=[PERIOD, PERIOD],
            duration=[0.2, 0.2],
        )
    )
    assert not aggregate.flag_repeated_phase(events).any()


def test_write_tables_without_events(tmp_path):
    run = write_run(tmp_path, [result("TIC 1", [])])
    assert cli.main(["search", "aggregate", str(run)]) == 0
    summary = json.loads((run / "summary.json").read_text())
    assert summary["events_total"] == 0


def test_read_status_requires_files(tmp_path):
    (tmp_path / "status").mkdir()
    with pytest.raises(ValueError, match="No status files"):
        aggregate.read_status(tmp_path)
