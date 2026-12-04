import numpy as np
import pytest

from cbpsurvey.search import edges


def test_edge_mask_marks_both_ends_of_each_segment():
    time = np.r_[np.arange(0, 5, 0.1), np.arange(8, 12, 0.1)]
    near = edges.edge_mask(time, cutoff=0.5, gap=1.5)
    first, second = near[:50], near[50:]
    assert first[:5].all() and not first[5] and first[-5:].all() and not first[-6]
    assert second[:5].all() and second[-5:].all() and not second[20]


def test_edge_mask_zero_cutoff_and_empty():
    time = np.arange(0, 3, 0.1)
    assert not edges.edge_mask(time, cutoff=0.0, gap=1.5).any()
    assert edges.edge_mask(np.array([]), cutoff=0.5, gap=1.5).size == 0


def test_trimmed_detrend_blanks_edges_only():
    calls = []

    def fake_detrend(time, flux, window, mask=None, edge_cutoff=0.0):
        calls.append(edge_cutoff)
        return flux / 2.0, np.full(len(flux), 2.0)

    time = np.arange(0, 6, 0.05)
    flux = np.ones(len(time))
    detrend = edges.trimmed_detrend(fake_detrend, cutoff=0.5)
    flat, trend = detrend(time, flux, window=3.0)
    near = edges.edge_mask(time, 0.5, 1.5)
    assert np.isnan(flat[near]).all() and np.isnan(trend[near]).all()
    assert np.allclose(flat[~near], 0.5)
    assert calls == [0.0]  # Quicklook's own edge_cutoff would extrapolate the trend


def test_edge_cutoff_context_restores_quicklook():
    qc = pytest.importorskip("quicklook.circumbinary")
    original = qc.detrend
    with edges.edge_cutoff(0.5):
        assert qc.detrend is not original
    assert qc.detrend is original
    with edges.edge_cutoff(0.0):
        assert qc.detrend is original
