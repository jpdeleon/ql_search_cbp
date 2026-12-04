import numpy as np
import pandas as pd
import pytest

from cbpsurvey.catalog import normalize


def test_prsa_converts_btjd_and_prefers_2g_secondary(raw_tables):
    out = normalize.prsa2022(raw_tables["prsa2022"])
    first = out.iloc[0]
    assert first.target == "TIC 100"
    assert first.epoch_bjd == pytest.approx(2458500.0)
    assert first.secondary_phase == pytest.approx(0.54)
    assert first.secondary_phase_source == "prsa2022_2g"
    assert first.primary_depth == pytest.approx(0.31)
    assert not first.epoch_suspect


def test_prsa_falls_back_to_pf_and_flags_offset_primary(raw_tables):
    row = normalize.prsa2022(raw_tables["prsa2022"]).iloc[2]
    assert row.secondary_phase == pytest.approx(0.5)
    assert row.secondary_phase_source == "prsa2022_pf"
    assert row.epoch_phase_offset == pytest.approx(-0.1)
    assert row.epoch_suspect


def test_secondary_phase_rejects_values_near_primary():
    phase = normalize.secondary_phase(pd.Series([0.0, 0.0]), pd.Series([0.99, 0.5]))
    assert np.isnan(phase.iloc[0]) and phase.iloc[1] == pytest.approx(0.5)


def test_kirk_converts_epoch_and_flags_out_of_mission_epoch(raw_tables):
    out = normalize.kirk2016(raw_tables["kirk2016"])
    assert out.epoch_bjd.iloc[0] == pytest.approx(2454960.0)
    assert out.segments.tolist() == ["SC,LC", "LC"]
    assert out.epoch_suspect.tolist() == [False, True]


def test_ijspeert_uses_first_available_pipeline_year(raw_tables):
    out = normalize.ijspeert2024(raw_tables["ijspeert2024"])
    assert out.period_days.tolist() == [5.0, 5.0]
    assert out.epoch_bjd.iloc[1] == pytest.approx(2458600.0)


def test_justesen_derives_e_omega_and_scaled_radius(raw_tables):
    out = normalize.justesen2021(raw_tables["justesen2021_t2"], raw_tables["justesen2021_t3"])
    row = out.iloc[0]
    assert row.eccentricity == pytest.approx(0.1)
    assert row.omega_deg == pytest.approx(np.degrees(np.arctan2(0.08, 0.06)))
    assert row.radius_sum_over_a == pytest.approx(1.8 / 20)
    assert row.secondary_phase == pytest.approx(0.54)
    assert row.ecosw == pytest.approx(0.06)


def test_graczyk_converts_radians_and_fractional_radii(raw_tables):
    row = normalize.graczyk2019(raw_tables["graczyk2019"]).iloc[0]
    assert row.omega_deg == pytest.approx(90.0, abs=1e-4)
    assert row.radius_sum_over_a == pytest.approx(0.09)
    assert row.radius_ratio == pytest.approx(0.8)


def test_southworth_mass_ratio_and_error(raw_tables):
    row = normalize.southworth2015(raw_tables["southworth2015"]).iloc[0]
    assert row.mass_ratio == pytest.approx(10**-0.1)
    assert row.mass_ratio_err == pytest.approx(10**-0.1 * np.log(10) * np.hypot(0.01, 0.01))


def test_tic_set_strips_prefixes():
    assert normalize.tic_set(pd.DataFrame({"TIC": ["TIC  42", "7", None]})) == {42, 7}


def test_pesta_contact_uses_probability_threshold(raw_tables):
    assert normalize.pesta2023_contact(raw_tables["pesta2023"]) == {6000000}
