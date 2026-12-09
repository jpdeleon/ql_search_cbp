import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cbpsurvey.catalog import ijspeert

DATASETS = [f"{p}y{y}" for p in ("SPOC", "QLP") for y in (1, 2, 3, 4)]


def raw_row(tic, datasets, **overrides):
    """One VizieR obaf-eb1 row; ``datasets`` maps e.g. 'SPOCy1' -> (period, t0_btjd, score)."""
    row = dict(TIC=str(tic), RAJ2000=10.0, DEJ2000=-5.0, Tmag=10.5, score=1, slike=0, wide=0)
    for key in DATASETS:
        period, t0, score = datasets.get(key, (np.nan, np.nan, np.nan))
        row.update({f"Per{key}": period, f"t0{key}": t0, f"score{key}": score})
    return {**row, **overrides}


def test_consensus_refines_the_period_over_the_full_baseline():
    true_period = 3.00002
    rows = raw_row(
        1,
        {
            "SPOCy1": (3.0005, 1500.0, 1),
            "SPOCy3": (2.9998, 1500.0 + 250 * true_period, 1),
            "QLPy2": (7.1, 1600.0, 0),  # no eclipses found: ignored
        },
    )
    eph = ijspeert.consensus_ephemeris(pd.Series(rows))
    assert eph.n_agree == 2
    assert eph.period_days == pytest.approx(true_period, abs=1e-6)
    assert eph.epoch_bjd == pytest.approx(2457000 + 1500.0)
    assert eph.period_rule == "baseline"
    assert eph.baseline_days == pytest.approx(250 * true_period)


def test_consensus_keeps_the_median_when_epochs_are_half_a_cycle_apart():
    # One year labels the other eclipse as primary: the cycle count is ambiguous.
    rows = raw_row(2, {"SPOCy1": (4.0, 1500.0, 1), "SPOCy2": (4.0, 1500.0 + 100.5 * 4.0, 1)})
    eph = ijspeert.consensus_ephemeris(pd.Series(rows))
    assert eph.n_agree == 2
    assert eph.period_days == pytest.approx(4.0)
    assert eph.period_rule == "median"


def test_consensus_does_not_refine_over_one_year_of_data():
    # SPOC and QLP of the same year analyse the same photometry: agreement there
    # is not an independent check, and a few cycles do not pin the period.
    rows = raw_row(5, {"SPOCy1": (3.0, 1500.0, 1), "QLPy1": (3.001, 1500.0 + 3 * 3.0, 1)})
    eph = ijspeert.consensus_ephemeris(pd.Series(rows))
    assert eph.period_rule == "median"
    assert eph.baseline_days < ijspeert.MIN_BASELINE_DAYS


def test_select_can_require_a_baseline_refined_period():
    table = pd.DataFrame(
        [
            raw_row(20, {"SPOCy1": (5.0, 1500.0, 1), "SPOCy3": (5.0, 1500.0 + 150 * 5.0, 1)}),
            raw_row(21, {"SPOCy1": (5.0, 1500.0, 1), "QLPy1": (5.0, 1500.0, 1)}),  # same year
        ]
    )
    catalog = ijspeert.build_catalog(table, multiple=set(), contact=set())
    selected, flow = ijspeert.select(catalog, cuts(require_baseline_period=True), surveyed=set())
    assert list(selected.tic) == [20]
    assert "period refined over a multi-year baseline" in [step["cut"] for step in flow]


def test_consensus_counts_no_agreement_for_conflicting_periods():
    rows = raw_row(3, {"SPOCy1": (2.0, 1500.0, 1), "QLPy1": (3.1, 1500.0, 1)})
    eph = ijspeert.consensus_ephemeris(pd.Series(rows))
    assert eph.n_agree <= 1
    single = ijspeert.consensus_ephemeris(pd.Series(raw_row(4, {"SPOCy1": (2.0, 1500.0, 1)})))
    assert single.n_agree == 1 and single.period_rule == "single"


def raw_table():
    return pd.DataFrame(
        [
            raw_row(10, {"SPOCy1": (5.0, 1500.0, 1), "SPOCy3": (5.0, 1500.0 + 150 * 5.0, 1)}),
            raw_row(11, {"SPOCy1": (5.0, 1500.0, 1)}),  # one dataset only
            raw_row(12, {"SPOCy1": (5.0, 1500.0, 1), "QLPy1": (5.0, 1500.0, 1)}, slike=1),
            raw_row(13, {"SPOCy1": (5.0, 1500.0, 1), "QLPy1": (5.0, 1500.0, 1)}, wide=2),
            raw_row(14, {"SPOCy1": (0.5, 1500.0, 1), "QLPy1": (0.5, 1500.0, 1)}),  # too short
            raw_row(15, {"SPOCy1": (5.0, 1500.0, 1), "QLPy1": (5.0, 1500.0, 1)}, Tmag=12.0),
            raw_row(16, {"SPOCy1": (5.0, 1500.0, 1), "QLPy1": (5.0, 1500.0, 1)}),  # multiple
            raw_row(17, {"SPOCy1": (5.0, 1500.0, 1), "QLPy1": (5.0, 1500.0, 1)}),  # surveyed
            raw_row(18, {"SPOCy1": (5.0, 1500.0, 1), "QLPy1": (5.0, 1500.0, 1)}),  # kept
        ]
    )


def test_build_catalog_writes_survey_rows_with_flags():
    catalog = ijspeert.build_catalog(raw_table(), multiple={16}, contact=set())
    row = catalog.set_index("tic").loc[10]
    assert row.target == "TIC 10" and row.mission == "TESS"
    assert row.mag == 10.5 and row.mag_band == "TESS"
    assert row.epoch_bjd == pytest.approx(2458500.0)
    assert row.period_days_source == "ijspeert2024" and row.time_system == "BJD_TDB"
    assert catalog.set_index("tic").loc[16, "flag_multiply_eclipsing"]
    assert not catalog.set_index("tic").loc[10, "flag_contact_candidate"]


def cuts(**overrides):
    values = dict(
        name="ijspeert_test",
        min_agreeing_datasets=2,
        period_min_days=1.0,
        period_max_days=50.0,
        mag_max=11.0,
        exclude_flags=("flag_multiply_eclipsing", "flag_contact_candidate"),
    )
    return ijspeert.Selection(**{**values, **overrides})


def test_select_applies_the_cuts_in_order_and_skips_surveyed_targets():
    catalog = ijspeert.build_catalog(raw_table(), multiple={16}, contact=set())
    selected, flow = ijspeert.select(catalog, cuts(), surveyed={17})
    assert sorted(selected.tic) == [10, 18]
    removed = {
        step["cut"]: prev["remaining"] - step["remaining"]
        for prev, step in zip(flow, flow[1:], strict=False)
    }
    assert removed["2+ datasets agree on the period"] == 1
    assert removed["not sine-like in any dataset"] == 1
    assert removed["no wide eclipses in any dataset"] == 1
    assert removed["1.0 <= period <= 50.0 d"] == 1
    assert removed["magnitude <= 11.0"] == 1
    assert removed["not flag_multiply_eclipsing"] == 1
    assert removed["not already searched"] == 1


def test_selection_loads_from_yaml_and_rejects_unknown_keys(tmp_path):
    path = tmp_path / "s.yaml"
    path.write_text("name: x\nmin_agreeing_datasets: 2\nperiod_min_days: 1\n")
    path.write_text(path.read_text() + "period_max_days: 50\nmag_max: 11\n")
    loaded = ijspeert.Selection.from_yaml(path)
    assert loaded.mag_max == 11 and loaded.exclude_flags == ()
    path.write_text(path.read_text() + "bogus: 1\n")
    with pytest.raises(ValueError, match="bogus"):
        ijspeert.Selection.from_yaml(path)


def test_committed_ijspeert_configs_load():
    repo = Path(__file__).resolve().parents[1]
    configs = sorted((repo / "config").glob("selection_ijspeert_*.yaml"))
    assert configs
    for path in configs:
        assert ijspeert.Selection.from_yaml(path).require_baseline_period


def test_write_selection_records_cutflow_and_provenance(tmp_path):
    config = tmp_path / "sel.yaml"
    config.write_text(
        "name: ijspeert_test\nmin_agreeing_datasets: 2\nperiod_min_days: 1\n"
        "period_max_days: 50\nmag_max: 11\nexclude_flags: [flag_multiply_eclipsing]\n"
    )
    surveyed = tmp_path / "surveyed.csv"
    pd.DataFrame(dict(target=["TIC 17"], tic=[17])).to_csv(surveyed, index=False)
    out = ijspeert.write_selection(
        raw_table(),
        config,
        tmp_path / "cat",
        multiple={16},
        contact=set(),
        surveyed_catalogs=[surveyed],
        sources={"ijspeert2024": {"sha256": "abc", "rows": 9}},
    )
    selected = pd.read_csv(out)
    assert sorted(selected.tic) == [10, 18]
    assert {"period_days", "epoch_bjd", "period_days_source"} <= set(selected.columns)
    record = json.loads((tmp_path / "cat" / "cutflow_ijspeert_test.json").read_text())
    assert record["selected"] == 2 and record["surveyed_catalogs"] == [str(surveyed)]
    snapshot = json.loads((tmp_path / "cat" / "snapshot.json").read_text())
    assert snapshot["rows"] == 9 and snapshot["sources"]["ijspeert2024"]["sha256"] == "abc"
    assert (tmp_path / "cat" / ijspeert.CATALOG_FILE).exists()
