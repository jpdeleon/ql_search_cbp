import numpy as np
import pytest

from cbpsurvey.search import rednoise


class FakeQuicklook:
    """Stands in for quicklook.single_event: box depths on a fixed grid."""

    @staticmethod
    def _box_depth(time, csum, grid, dur, cadence):
        depth = np.full(grid.size, 1e-3)
        depth[::2] = -1e-3
        reach = dur / 2 + 2 * dur  # box plus baselines must lie inside the data
        depth[(grid - reach < time[0]) | (grid + reach > time[-1])] = np.nan
        return depth, np.ones(grid.size)

    @staticmethod
    def _red_scale(time, csum, dur, cadence):
        return 0.0


def test_red_scale_is_infinite_when_too_few_boxes_fit():
    time = np.arange(0, 4.4, 0.002)
    scale = rednoise.fail_closed_red_scale(FakeQuicklook)
    assert scale(time, None, 0.82, 0.002) == np.inf  # 4.4 d / 0.41 d steps < 10 boxes


def test_red_scale_is_measured_when_enough_boxes_fit():
    time = np.arange(0, 12, 0.002)  # 12 d / 0.15 d steps, minus the ends
    scale = rednoise.fail_closed_red_scale(FakeQuicklook)
    assert scale(time, None, 0.3, 0.002) == pytest.approx(1.4826e-3)


def test_patch_restores_quicklook_and_blocks_fail_open_snr():
    se = pytest.importorskip("quicklook.single_event")
    original = se._red_scale
    rng = np.random.default_rng(3)
    time = np.arange(0, 4.4, 2 / 1440)
    flux = 1 + rng.normal(0, 1e-4, time.size)
    flux[abs(time - 2.2) < 0.4] -= 6e-3  # long dip in a short chunk
    with rednoise.fail_closed():
        assert se._red_scale is not original
        events = se.single_event_search(time, flux, durations=np.array([0.82])).events
    assert se._red_scale is original
    assert events == ()
