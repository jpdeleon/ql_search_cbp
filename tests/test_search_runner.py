import json

import pandas as pd
import pytest

from cbpsurvey import cli
from cbpsurvey.search import runner


@pytest.fixture
def catalog(tmp_path):
    path = tmp_path / "selected.csv"
    pd.DataFrame(
        dict(
            target=["TIC 1", "TIC 2", "TIC 3"],
            mission=["Bogus"] * 3,
            period_days=[5.0, 6.0, 7.0],
            epoch_bjd=[2459000.0] * 3,
        )
    ).to_csv(path, index=False)
    return path


def config(tmp_path, catalog, **kwargs):
    return runner.RunConfig(catalog=catalog, out_dir=tmp_path / "run", cache_dir=tmp_path, **kwargs)


def test_clamp_workers_caps_at_fifty():
    assert runner.clamp_workers(8) == 8
    assert runner.clamp_workers(100) == runner.MAX_WORKERS == 50
    with pytest.raises(ValueError):
        runner.clamp_workers(0)


def test_run_one_records_success(tmp_path, catalog, monkeypatch):
    monkeypatch.setattr(runner, "search_target", lambda t, m, c: dict(n_events=2))
    record = runner.run_one("TIC 1", "TESS", config(tmp_path, catalog))
    saved = json.loads(runner.status_path(tmp_path / "run", "TIC 1").read_text())
    assert record["status"] == saved["status"] == "ok" and saved["n_events"] == 2
    assert "elapsed_s" in saved


def test_run_one_records_failure(tmp_path, catalog, monkeypatch):
    def boom(target, mission, cfg):
        raise ValueError("No resolved binary eclipse")

    monkeypatch.setattr(runner, "search_target", boom)
    record = runner.run_one("TIC 1", "TESS", config(tmp_path, catalog))
    assert record["status"] == "failed" and record["error_type"] == "ValueError"
    assert "No resolved" in record["error"] and "boom" in record["traceback"]


def test_batch_resumes_and_limits(tmp_path, catalog, monkeypatch):
    monkeypatch.setattr(runner, "search_target", lambda t, m, c: dict(n_events=0))
    cfg = config(tmp_path, catalog)
    first = runner.run_batch(cfg, workers=1, limit=2)
    assert [r["target"] for r in first] == ["TIC 1", "TIC 2"]
    second = runner.run_batch(cfg, workers=1)
    assert [r["target"] for r in second] == ["TIC 3"]
    assert runner.run_batch(cfg, workers=1) == []
    redo = runner.run_batch(config(tmp_path, catalog, overwrite=True), workers=1, targets=["TIC 2"])
    assert [r["target"] for r in redo] == ["TIC 2"]
    saved = json.loads((tmp_path / "run" / "run_config.json").read_text())
    assert saved["workers"] == 1


def test_pending_targets_rejects_unknown(tmp_path, catalog):
    with pytest.raises(ValueError, match="not in"):
        runner.pending_targets(config(tmp_path, catalog), ["TIC 99"])


def test_parallel_batch_records_failures_from_workers(tmp_path, catalog):
    pytest.importorskip("quicklook.circumbinary_io")
    records = runner.run_batch(config(tmp_path, catalog), workers=2, limit=2)
    assert sorted(r["target"] for r in records) == ["TIC 1", "TIC 2"]
    assert all(r["status"] == "failed" for r in records)
    assert all("Unsupported mission" in r["error"] for r in records)


def test_check_identity_accepts_padded_tic_and_rejects_others():
    pytest.importorskip("quicklook.circumbinary_io")
    source = dict(mission="TESS", target="TIC 12", archive_id="0012")
    runner._check_identity("TIC 12", [source])
    with pytest.raises(ValueError, match="differs"):
        runner._check_identity("TIC 13", [source])


def test_cli_search_run(tmp_path, catalog, monkeypatch):
    monkeypatch.setattr(runner, "search_target", lambda t, m, c: dict(n_events=0))
    out = tmp_path / "run"
    assert cli.main(["search", "run", str(catalog), "--out", str(out), "--limit", "1"]) == 0
    assert len(list((out / "status").glob("*.json"))) == 1


def test_quicklook_version_is_reported():
    assert isinstance(runner.quicklook_version(), str)


def test_retry_failed_reruns_only_failures(tmp_path, catalog, monkeypatch):
    def first(target, mission, cfg):
        if target == "TIC 2":
            raise RuntimeError("429 Too Many Requests")
        return dict(n_events=0)

    monkeypatch.setattr(runner, "search_target", first)
    cfg = config(tmp_path, catalog)
    runner.run_batch(cfg, workers=1)
    monkeypatch.setattr(runner, "search_target", lambda t, m, c: dict(n_events=1))
    assert runner.run_batch(cfg, workers=1) == []
    redo = runner.run_batch(cfg, workers=1, retry_failed=True)
    assert [r["target"] for r in redo] == ["TIC 2"] and redo[0]["status"] == "ok"


def test_cli_search_fetch(tmp_path, catalog, monkeypatch):
    from cbpsurvey.search import lightcurves

    monkeypatch.setattr(
        lightcurves,
        "prefetch",
        lambda jobs, cache, threads: [dict(target=t, status="ok") for t, _ in jobs],
    )
    assert cli.main(["search", "fetch", str(catalog), "--cache", str(tmp_path / "c")]) == 0
    assert (tmp_path / "c" / "fetch_selected.json").exists()


def test_safe_workers_respects_load_and_memory(monkeypatch):
    from cbpsurvey.search import pool

    monkeypatch.setattr(pool, "free_cores", lambda: 20.7)
    monkeypatch.setattr(pool, "available_memory_gb", lambda: 1000.0)
    assert pool.safe_workers(46) == 20
    monkeypatch.setattr(pool, "available_memory_gb", lambda: 40.0)
    assert pool.safe_workers(46) == 20
    monkeypatch.setattr(pool, "free_cores", lambda: -5.0)
    assert pool.safe_workers(46) == 1
    monkeypatch.setattr(pool, "free_cores", lambda: 99.0)
    monkeypatch.setattr(pool, "available_memory_gb", lambda: 1e6)
    assert pool.safe_workers(80) == 50


def test_resource_probes_return_numbers():
    from cbpsurvey.search import pool

    assert pool.available_memory_gb() > 0
    assert isinstance(pool.free_cores(), float)


def test_free_cores_is_capped_by_the_cpu_set(monkeypatch):
    from cbpsurvey.search import pool

    monkeypatch.setattr(pool.os, "cpu_count", lambda: 128)  # idle 96 cores: the set binds
    monkeypatch.setattr(pool.os, "sched_getaffinity", lambda pid: {0, 1, 2, 3})
    monkeypatch.setattr(pool.os, "getloadavg", lambda: (0.0, 0.0, 0.0))
    assert pool.free_cores() == 4.0
    monkeypatch.setattr(pool.os, "cpu_count", lambda: 4)  # 4 x 0.75 idle: the reserve binds
    assert pool.free_cores() == 3.0


def test_init_worker_sets_niceness_to_exactly_18(monkeypatch):
    from cbpsurvey.search import pool

    current = {"nice": 5}

    def fake_nice(increment):
        current["nice"] += increment
        return current["nice"]

    monkeypatch.setattr(pool.os, "nice", fake_nice)
    pool.init_worker()
    assert current["nice"] == pool.NICENESS == 18
    pool.init_worker()  # already at 18: unchanged
    assert current["nice"] == 18


def test_time_limit_interrupts_a_slow_block():
    import time

    from cbpsurvey.search import pool

    with pytest.raises(pool.TimeLimitExceeded, match="0.2"), pool.time_limit(0.2):
        time.sleep(5)
    with pool.time_limit(None):  # no limit: block runs to completion
        time.sleep(0.01)


def test_run_one_records_a_timeout_as_failure(tmp_path, catalog, monkeypatch):
    import time

    monkeypatch.setattr(runner, "search_target", lambda t, m, c: time.sleep(5))
    record = runner.run_one("TIC 1", "TESS", config(tmp_path, catalog, time_limit_s=0.2))
    assert record["status"] == "failed" and record["error_type"] == "TimeLimitExceeded"
    assert record["elapsed_s"] < 2


def test_cli_search_run_passes_time_limit(tmp_path, catalog, monkeypatch):
    seen = {}
    monkeypatch.setattr(
        runner, "search_target", lambda t, m, c: seen.update(limit=c.time_limit_s) or {}
    )
    out = tmp_path / "run"
    args = [
        "search",
        "run",
        str(catalog),
        "--out",
        str(out),
        "--limit",
        "1",
        "--time-limit-min",
        "30",
    ]
    assert cli.main(args) == 0
    assert seen["limit"] == 1800


def test_cli_search_run_passes_prewhiten(tmp_path, catalog, monkeypatch):
    seen = {}
    monkeypatch.setattr(
        runner, "search_target", lambda t, m, c: seen.update(prewhiten=c.prewhiten) or {}
    )
    cli.main(["search", "run", str(catalog), "--out", str(tmp_path / "run"), "--prewhiten"])
    assert seen == {"prewhiten": True}


def test_cli_search_variable_writes_flagged_rows(tmp_path, catalog, monkeypatch):
    monkeypatch.setattr("cbpsurvey.vetting.variable.variability_ratio", lambda path: 9.0)
    out = tmp_path / "flagged.csv"
    cli.main(
        ["search", "variable", str(tmp_path / "run"), "--catalog", str(catalog), "--out", str(out)]
    )
    assert pd.read_csv(out).target.tolist() == pd.read_csv(catalog).target.tolist()
