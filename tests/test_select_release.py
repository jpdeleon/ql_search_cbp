import json
from pathlib import Path

import pandas as pd
import pytest

from cbpsurvey import cli
from cbpsurvey.catalog import fetch, release
from cbpsurvey.catalog.build import build_catalog
from cbpsurvey.catalog.select import Selection, apply_cuts, quicklook_rows
from cbpsurvey.catalog.sources import SOURCES

REPO = Path(__file__).resolve().parents[1]


def tess_cuts(**overrides) -> Selection:
    values = dict(
        name="t",
        mission="TESS",
        morphology_max=0.5,
        period_min_days=1.0,
        period_max_days=50.0,
        mag_max=13.0,
        exclude_flags=("flag_multiply_eclipsing", "flag_contact_candidate"),
    )
    return Selection(**{**values, **overrides})


def test_apply_cuts_records_cutflow(raw_tables):
    catalog = build_catalog(raw_tables)
    selected, flow = apply_cuts(catalog, tess_cuts(max_catalog_signals=2))
    assert selected.target.tolist() == ["TIC 100"]
    assert flow[0] == {"cut": "input", "remaining": 4}
    assert flow[1]["remaining"] == 2
    assert flow[-1]["remaining"] == 1
    _, strict = apply_cuts(catalog, tess_cuts())
    assert strict[-1]["remaining"] == 0  # TIC 100 has two catalog signals


def test_apply_cuts_unknown_flag(raw_tables):
    with pytest.raises(KeyError, match="Unknown flag"):
        apply_cuts(build_catalog(raw_tables), tess_cuts(exclude_flags=("flag_nope",)))


def test_quicklook_rows_keep_priors_and_provenance(raw_tables):
    rows = quicklook_rows(build_catalog(raw_tables))
    assert {"target", "period_days", "epoch_bjd", "eccentricity_source"} <= set(rows.columns)
    assert "flag_contact_candidate" not in rows.columns


def test_selection_from_yaml_rejects_unknown_keys(tmp_path):
    path = tmp_path / "s.yaml"
    path.write_text("name: x\nmission: TESS\nbogus: 1\n")
    with pytest.raises(ValueError, match="unknown selection keys"):
        Selection.from_yaml(path)
    path.write_text("- a\n")
    with pytest.raises(ValueError, match="mapping"):
        Selection.from_yaml(path)


@pytest.mark.parametrize(
    "config",
    # selection_ijspeert_*.yaml use their own loader (tests/test_ijspeert.py).
    sorted(p for p in (REPO / "config").glob("selection_*.yaml") if "ijspeert" not in p.name),
)
def test_committed_configs_load(config):
    assert Selection.from_yaml(config).mission in {"TESS", "Kepler"}


def _write_raw(directory: Path, tables: dict[str, pd.DataFrame]) -> None:
    directory.mkdir()
    for source in SOURCES:
        path = fetch.raw_path(directory, source)
        frame = tables[source.name]
        if source.kind == "url":
            frame.to_csv(path, index=False)
        else:
            header = "\t".join(frame.columns)
            units = "\t".join(" " for _ in frame.columns)
            dashes = "\t".join("---" for _ in frame.columns)
            body = frame.fillna("").to_csv(sep="\t", index=False, header=False)
            path.write_text("\n".join(["#x", header, units, dashes, body]))
    (directory / "manifest.json").write_text(json.dumps({"prsa2022": {"sha256": "x"}}))


def test_snapshot_and_selection_files(tmp_path, raw_tables):
    raw = tmp_path / "raw"
    _write_raw(raw, raw_tables)
    snapshot = release.write_snapshot(raw, tmp_path / "catalog", "vtest")
    summary = json.loads((snapshot / "snapshot.json").read_text())
    # TIC 200 and its linked KIC row share the multiply-eclipsing flag.
    assert summary["rows"] == 4 and summary["flags"]["flag_multiply_eclipsing"] == 2
    config = tmp_path / "c.yaml"
    config.write_text(
        "name: tiny\nmission: TESS\nmorphology_max: 0.5\nperiod_min_days: 1\n"
        "period_max_days: 50\nmag_max: 13\nmax_catalog_signals: 2\n"
    )
    output = release.write_selection(snapshot, config)
    assert pd.read_csv(output).target.tolist() == ["TIC 100"]
    flow = json.loads((snapshot / "cutflow_tiny.json").read_text())
    assert flow["selected"] == 1 and "morphology_max" in flow["config_text"]


def test_cli_build_and_select(tmp_path, raw_tables):
    raw = tmp_path / "raw"
    _write_raw(raw, raw_tables)
    out = tmp_path / "catalog"
    assert (
        cli.main(["catalog", "build", "--raw", str(raw), "--out", str(out), "--version", "v1"]) == 0
    )
    config = REPO / "config" / "selection_tess_detached.yaml"
    assert cli.main(["catalog", "select", str(out / "v1"), "--config", str(config)]) == 0
    assert (out / "v1" / "selected_tess_detached.csv").exists()


def test_cli_reports_errors(tmp_path):
    assert cli.main(["catalog", "build", "--raw", str(tmp_path), "--out", str(tmp_path)]) == 1


def test_cli_fetch_uses_cache(tmp_path, raw_tables, monkeypatch):
    raw = tmp_path / "raw"
    _write_raw(raw, raw_tables)
    monkeypatch.setattr(fetch, "http_get", lambda url: pytest.fail("network used"))
    assert cli.main(["catalog", "fetch", "--raw", str(raw)]) == 0


def test_code_revision_without_git(monkeypatch):
    def broken(*args, **kwargs):
        raise OSError("no git")

    monkeypatch.setattr(release.subprocess, "run", broken)
    assert release.code_revision() == "unknown"
