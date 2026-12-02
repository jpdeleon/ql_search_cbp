import numpy as np
import pandas as pd
import pytest

from cbpsurvey.catalog import build


@pytest.mark.parametrize(
    ("p2", "expected"),
    [(10.0, "match"), (5.0, "half"), (20.0, "double"), (7.0, "conflict"), (np.nan, None)],
)
def test_period_relation(p2, expected):
    assert build.period_relation(10.0, p2) == expected


def test_build_catalog_end_to_end(raw_tables):
    catalog = build.build_catalog(raw_tables).set_index("target")
    assert len(catalog) == 4  # TIC 100 deduplicated

    tic100 = catalog.loc["TIC 100"]
    assert tic100.n_catalog_signals == 2
    # Graczyk (positional, higher priority) wins over Justesen for shared parameters.
    assert tic100.eccentricity == pytest.approx(0.2)
    assert tic100.eccentricity_source == "graczyk2019"
    assert tic100.eccentricity_err == pytest.approx(0.01)
    # Justesen still fills parameters Graczyk lacks.
    assert tic100.ecosw_source == "justesen2021"
    assert tic100.flux_ratio == pytest.approx(0.5)
    assert tic100.mass_ratio_source == "graczyk2019"
    # The base catalog secondary phase is never overwritten.
    assert tic100.secondary_phase_source == "prsa2022_2g"
    assert tic100.period_check_ijspeert2024 == "half"
    assert tic100.flag_shi2022_ea
    assert tic100.time_system == "BJD_TDB"


def test_build_links_kepler_and_tess_rows(raw_tables):
    catalog = build.build_catalog(raw_tables).set_index("target")
    assert catalog.loc["TIC 200", "kic"] == 5000000
    assert catalog.loc["KIC 5000000", "tic"] == 200
    assert catalog.loc["TIC 200", "cross_mission_target"] == "KIC 5000000"
    assert catalog.loc["TIC 200", "flag_multiply_eclipsing"]
    assert catalog.loc["KIC 6000000", "flag_contact_candidate"]
    assert not catalog.loc["KIC 5000000", "flag_contact_candidate"]


def test_adopt_records_period_conflicts_without_copying_values():
    catalog = pd.DataFrame(
        {
            "period_days": [10.0],
            "eccentricity": [np.nan],
            "eccentricity_source": [None],
            "flags_period_conflict": [None],
        }
    )
    values = pd.DataFrame({"period_days": [7.0], "eccentricity": [0.3]})
    out = build.adopt(catalog, values, "lit", np.array([0]), np.array([0]))
    assert np.isnan(out.eccentricity.iloc[0])
    assert out.flags_period_conflict.iloc[0] == "lit"
    again = build.adopt(out, values, "lit2", np.array([0]), np.array([0]))
    assert again.flags_period_conflict.iloc[0] == "lit;lit2"


def test_enrich_by_tic_without_matches_returns_input():
    catalog = pd.DataFrame({"tic": pd.array([pd.NA], dtype="Int64"), "period_days": [1.0]})
    values = pd.DataFrame({"tic": [5], "period_days": [1.0]})
    assert build.enrich_by_tic(catalog, values, "x") is catalog
