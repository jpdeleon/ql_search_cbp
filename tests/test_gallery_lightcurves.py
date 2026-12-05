import json

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from cbpsurvey.search import gallery, lightcurves

h5py = pytest.importorskip("h5py")


def write_h5(path, time, flux, ticid=100, sector=8):
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        f.attrs["ticid"] = np.int64(ticid)
        f.attrs["sector"] = np.int64(sector)
        f.create_dataset("time_raw", data=time)
        f.create_dataset("flux_raw", data=flux)
        f.create_dataset("err_raw", data=np.full(len(time), np.nan))


def test_h5_to_fits_writes_spoc_layout_with_mad_errors(tmp_path):
    rng = np.random.default_rng(1)
    time = 1500 + np.arange(500) * 0.0208333
    flux = 200.0 * (1 + 0.004 * rng.standard_normal(500))
    flux[100:110] *= 0.9  # an eclipse must not inflate the error
    src = tmp_path / "c" / "Gaia-DR2-1_s08_tglc_lc_tls.h5"
    write_h5(src, time, flux)
    out = gallery.h5_to_fits(src, tmp_path / "out.fits", tic=100, sector=8)
    with fits.open(out) as hdus:
        header = hdus[0].header.copy()
        header.update(hdus[1].header)
        data = hdus[1].data
        assert header["TICID"] == 100 and header["OBJECT"] == "TIC 100"
        assert header["SECTOR"] == 8 and header["TIMESYS"] == "TDB"
        assert header["BJDREFI"] == 2457000
        assert header["TIMEDEL"] == pytest.approx(0.0208333, rel=1e-3)
        assert np.allclose(data["TIME"], time)
        assert np.nanmedian(data["PDCSAP_FLUX"]) == pytest.approx(1.0, abs=1e-3)
        assert np.all(data["QUALITY"] == 0)
        assert np.nanmedian(data["PDCSAP_FLUX_ERR"]) == pytest.approx(0.004, rel=0.15)
        assert np.allclose(data["SAP_FLUX"], data["PDCSAP_FLUX"])


def test_h5_to_fits_rejects_nonpositive_or_short_sectors(tmp_path):
    time = 1500 + np.arange(100) * 0.02
    bad = tmp_path / "bad_s01_tglc_lc_tls.h5"
    write_h5(bad, time, np.r_[np.ones(99), -1.0])
    with pytest.raises(ValueError, match="non-positive"):
        gallery.h5_to_fits(bad, tmp_path / "o.fits", tic=1, sector=1)
    short = tmp_path / "short_s01_tglc_lc_tls.h5"
    write_h5(short, time[:10], np.ones(10))
    with pytest.raises(ValueError, match="cadences"):
        gallery.h5_to_fits(short, tmp_path / "o.fits", tic=1, sector=1)


def test_stage_writes_one_file_per_sector_and_a_manifest(tmp_path):
    root = tmp_path / "gallery"
    time = 1500 + np.arange(200) * 0.02
    for name, sector in [
        ("a_s08_tglc_lc_tls.h5", 8),
        ("b_s09_tglc_lc_tls.h5", 9),
        ("c_s09_tglc_sc_tls.h5", 9),
    ]:
        write_h5(root / "cl" / name, time + sector, np.ones(200) + 1e-3 * np.sin(time))
    summary = pd.DataFrame(
        {
            "filename": [
                "cl/a_s08_tglc_lc_tls.h5",
                "cl/b_s09_tglc_lc_tls.h5",
                "cl/c_s09_tglc_sc_tls.h5",
                "cl/x_s10_qlp_sc_tls.h5",
            ],
            "ticid": ["100", "100", "100", "100"],
            "sector": [8, 9, 9, 10],
            "product": ["tglc_lc", "tglc_lc", "tglc_sc", "qlp_sc"],
        }
    )
    records = gallery.stage(["TIC 100", "TIC 999"], summary, root, tmp_path / "cache")
    assert records[0]["status"] == "ok" and records[0]["files"] == 2
    assert records[1]["status"] == "failed"
    manifest = json.loads((tmp_path / "cache" / "TIC_100" / "manifest.json").read_text())
    assert manifest["product"] == gallery.PRODUCT.author
    assert [f["segment"] for f in manifest["files"]] == [8, 9]
    product, paths = lightcurves.fetch_lightcurves(
        "TIC 100", "TESS", tmp_path / "cache", search=None, download=None
    )
    assert product.author == gallery.PRODUCT.author and len(paths) == 2


def test_stage_skips_bad_sectors_but_keeps_good_ones(tmp_path):
    root = tmp_path / "gallery"
    time = 1500 + np.arange(200) * 0.02
    noisy = 1 + 1e-3 * np.random.default_rng(2).standard_normal(200)
    write_h5(root / "cl" / "a_s08_tglc_lc_tls.h5", time, noisy)
    write_h5(root / "cl" / "b_s09_tglc_lc_tls.h5", time + 30, -noisy)
    summary = pd.DataFrame(
        {
            "filename": ["cl/a_s08_tglc_lc_tls.h5", "cl/b_s09_tglc_lc_tls.h5"],
            "ticid": ["100", "100"],
            "sector": [8, 9],
            "product": ["tglc_lc", "tglc_lc"],
        }
    )
    (record,) = gallery.stage(["TIC 100"], summary, root, tmp_path / "cache")
    assert record["files"] == 1
    assert "s09" in record["skipped"][0]
