"""Sine pre-whitening of strongly variable light curves."""

import numpy as np
import pandas as pd

from cbpsurvey.search.prewhiten import prewhitened, remove_sinusoids, sine_model
from cbpsurvey.vetting.variable import variable_selection

NOISE = 5e-4
BINARY_PERIOD = 3.7


def light_curve(amplitude=5e-3, days=27.0, step=10 / 1440, seed=1):
    time = np.arange(0.0, days, step)
    rng = np.random.default_rng(seed)
    wave = amplitude * np.sin(2 * np.pi * time / 0.43)
    wave += 0.4 * amplitude * np.sin(2 * np.pi * time / 1.31 + 1.0)
    return time, 1 + wave + rng.normal(0, NOISE, time.size)


def everywhere(time):
    return np.ones(time.size, dtype=bool)


def test_sine_model_removes_coherent_variability():
    time, flux = light_curve()

    left = flux - sine_model(time, flux, everywhere(time), BINARY_PERIOD)

    assert np.std(left) < 1.1 * NOISE


def test_sine_model_stays_small_on_white_noise():
    time, flux = light_curve(amplitude=0.0)

    model = sine_model(time, flux, everywhere(time), BINARY_PERIOD)

    assert np.abs(model).max() < NOISE


def test_sine_model_keeps_most_of_a_transit():
    time, flux = light_curve()
    transit = np.abs(time - 13.0) < 0.125
    dipped = flux - 4e-3 * transit

    left = dipped - sine_model(time, dipped, everywhere(time), BINARY_PERIOD)

    assert np.median(left[~transit]) - np.median(left[transit]) > 3e-3


def test_sine_model_ignores_eclipses_outside_the_fit():
    time, flux = light_curve()
    eclipse = (time % BINARY_PERIOD) < 0.2
    dipped = flux - 0.2 * eclipse

    left = dipped - sine_model(time, dipped, ~eclipse, BINARY_PERIOD)

    assert np.std(left[~eclipse]) < 1.1 * NOISE


def test_sine_model_is_zero_with_too_few_points():
    time, flux = light_curve(days=2.0)

    assert not sine_model(time, flux, everywhere(time), BINARY_PERIOD).any()


def two_sector_frame():
    time_a, flux_a = light_curve(seed=1)
    time_b, flux_b = light_curve(amplitude=2e-3, seed=2)
    flux = np.r_[1000 * flux_a, 2000 * flux_b]
    return pd.DataFrame(
        dict(
            time=np.r_[time_a, time_b + 100],
            flux=flux,
            raw_flux=0.5 * flux,
            source=np.r_[np.zeros(time_a.size), np.ones(time_b.size)].astype(int),
        )
    )


def test_remove_sinusoids_whitens_each_sector_and_both_fluxes():
    frame = two_sector_frame()
    before = frame.copy()

    columns = remove_sinusoids(frame, everywhere(frame.time), BINARY_PERIOD)

    pd.testing.assert_frame_equal(frame, before)
    assert set(columns) == {"flux", "raw_flux", "sine_model"}
    for source in (0, 1):
        members = frame.source == source
        for name in ("flux", "raw_flux"):
            values = columns[name][members]
            assert np.std(values) / np.median(values) < 1.1 * NOISE


def test_prewhitened_searches_the_whitened_light_curve():
    seen = []

    def search(frame, sources, prior):
        seen.append(frame.flux.to_numpy().copy())
        frame["eclipse_mask"] = False
        return dict(period_days=BINARY_PERIOD + len(seen)), ["event"]

    frame = two_sector_frame()

    fit, events = prewhitened(search)(frame, [], {})

    assert len(seen) == 2
    assert np.std(seen[1]) < np.std(seen[0])
    np.testing.assert_array_equal(frame.flux.to_numpy(), seen[1])
    assert "sine_model" in frame
    assert events == ["event"]
    assert fit["period_days"] == BINARY_PERIOD + 2
    assert fit["first_pass_period_days"] == BINARY_PERIOD + 1


def test_variable_selection_keeps_only_flagged_searched_targets(tmp_path, monkeypatch):
    catalog = tmp_path / "selected.csv"
    pd.DataFrame(dict(target=["TIC 1", "TIC 2", "TIC 3"], mission="TESS")).to_csv(
        catalog, index=False
    )
    ratios = {"TIC_1": 12.0, "TIC_2": 1.1}
    monkeypatch.setattr(
        "cbpsurvey.vetting.variable.variability_ratio",
        lambda path: ratios.get(path.name.removesuffix("_circumbinary.zip"), np.nan),
    )

    count = variable_selection(tmp_path / "run", catalog, tmp_path / "out" / "flagged.csv")

    assert count == 1
    assert pd.read_csv(tmp_path / "out" / "flagged.csv").target.tolist() == ["TIC 1"]
