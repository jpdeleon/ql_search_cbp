import numpy as np
import pandas as pd
import pytest

from cbpsurvey.catalog import young

h5py = pytest.importorskip("h5py")


def write_tls(path, **attrs):
    with h5py.File(path, "w") as f:
        for key, value in attrs.items():
            if isinstance(value, tuple):
                group = f.create_group(key)  # deepdish layout: tuple items as attributes
                group.attrs["TITLE"] = np.bytes_(f"tuple:{len(value)}".encode())
                for i, item in enumerate(value):
                    group.attrs[f"i{i}"] = item
            else:
                f.attrs[key] = value
        f.create_dataset("flux_flat", data=np.ones(10))


def tls_row(**overrides):
    values = dict(
        filename="g/alessi20/Gaia-DR2-1_s10_tglc_lc_tls.h5",
        cluster="alessi20",
        product="tglc_lc",
        ticid="100",
        gaiaid="1",
        sector=10,
        T0=1500.0,
        period=2.0,
        depth=0.98,
        SDE=15.0,
        snr=20.0,
        distinct_transit_count=5,
        depth_mean_odd=0.98,
        depth_mean_odd_err=0.001,
        depth_mean_even=0.98,
        depth_mean_even_err=0.001,
        simbad_obj="Star",
    )
    return {**values, **overrides}


def test_read_tls_summary_reads_root_attributes_and_tuples(tmp_path):
    root = tmp_path / "Perren2023"
    (root / "ngc2516" / "sc").mkdir(parents=True)
    path = root / "ngc2516" / "sc" / "Gaia-DR2-5290004673234138112_s10_pdcsap_sc_tls.h5"
    write_tls(
        path,
        ticid=np.int64(308448268),
        gaiaid=np.int64(5290004673234138112),
        T0=1571.48,
        period=0.61,
        simbad_obj=np.bytes_(b"Star"),
        depth_mean_odd=(0.9991, 0.0001),
        depth_mean_even=(0.9994, 0.0002),
    )
    row = young.read_tls_summary(path, root)
    assert row["ticid"] == "308448268"
    assert row["gaiaid"] == "5290004673234138112"  # no float round-off
    assert row["simbad_obj"] == "Star"
    assert row["depth_mean_odd"] == pytest.approx(0.9991)
    assert row["depth_mean_even_err"] == pytest.approx(0.0002)
    assert row["cluster"] == "ngc2516"
    assert row["product"] == "pdcsap_sc"
    assert "flux_flat" not in row


def test_read_tls_summary_records_unreadable_file(tmp_path):
    path = tmp_path / "c" / "bad_s01_qlp_sc_tls.h5"
    path.parent.mkdir()
    path.write_text("not hdf5")
    row = young.read_tls_summary(path, tmp_path)
    assert "error" in row


def test_cluster_from_path_uses_subfolder_of_sample_directories():
    assert young.cluster_from_path("young100_qlp_notch/ic2602/x_tls.h5") == "ic2602"
    assert young.cluster_from_path("ngc2516/sc/x_tls.h5") == "ngc2516"
    assert young.cluster_from_path("x_tls.h5") is None


def test_attach_ages_resolves_aliases():
    tls = pd.DataFrame([tls_row(cluster="melotte102"), tls_row(cluster="nowhere")])
    ucc = pd.DataFrame({"name": ["ic2602"], "Age_[Myr]": [36.0]})
    out = young.attach_ages(tls, ucc, {"melotte102": "ic2602"})
    assert out.ucc_name.tolist() == ["ic2602", "nowhere"]
    assert out.age_myr.iloc[0] == 36.0
    assert np.isnan(out.age_myr.iloc[1])
    assert "ucc_name" not in tls  # input untouched


def test_flag_eb_like_criteria():
    rows = pd.DataFrame(
        [
            tls_row(ticid="1"),  # 20 ppt, SDE 15: deep
            tls_row(ticid="2", depth=0.999),  # 1 ppt: not EB-like
            tls_row(ticid="3", depth=0.995, depth_mean_odd=0.990, depth_mean_even=0.999),
            tls_row(ticid="4", depth=0.999, simbad_obj="EclBin"),
            tls_row(ticid="5", depth=0.999),
            tls_row(ticid="6", distinct_transit_count=1),  # one dip only
        ]
    )
    out = young.flag_eb_like(rows, catalog_tics={5})
    assert out.set_index("tic").eb_like.to_dict() == {
        1: True,
        2: False,
        3: True,
        4: True,
        5: True,
        6: False,
    }
    assert out.set_index("tic").loc[3, "sel_oddeven"]
    assert not out.set_index("tic").loc[1, "sel_oddeven"]


def test_seed_ephemeris_doubles_period_for_alternating_depths():
    deeper_even = pd.Series(
        tls_row(depth_mean_odd=0.995, depth_mean_even=0.98, period=1.5, T0=1500.0)
    )
    period, epoch, rule = young.seed_ephemeris(young.flag_eb_like(deeper_even.to_frame().T).iloc[0])
    assert period == pytest.approx(3.0)
    assert epoch == pytest.approx(2457000 + 1501.5)
    assert rule == "tls_double"


def test_seed_ephemeris_leaves_equal_depth_alias_to_quicklook():
    row = young.flag_eb_like(pd.DataFrame([tls_row()])).iloc[0]
    period, epoch, rule = young.seed_ephemeris(row)
    assert np.isnan(period) and np.isnan(epoch)
    assert rule == "quicklook_alias"


def test_build_targets_prefers_catalog_ephemeris_and_keeps_youngest_signal():
    tls = pd.DataFrame(
        [
            tls_row(ticid="100", SDE=12.0),
            tls_row(ticid="100", SDE=20.0, sector=11),
            tls_row(ticid="200", gaiaid="2", depth=0.999, simbad_obj="EclBin"),
            tls_row(ticid="300", gaiaid="3", cluster="old", depth=0.97),
        ]
    )
    ucc = pd.DataFrame({"name": ["alessi20", "old"], "Age_[Myr]": [10.0, 3000.0]})
    members = pd.DataFrame(
        {
            "Source": [1, 2, 3],
            "RA_ICRS": [10.0, 20.0, 30.0],
            "DE_ICRS": [-1.0, -2.0, -3.0],
            "Gmag": [11.0, 12.0, 13.0],
            "probs": [0.9, 0.8, 0.7],
        }
    )
    catalog = pd.DataFrame(
        {
            "target": ["TIC 200"],
            "mission": ["TESS"],
            "tic": [200],
            "period_days": [4.0],
            "epoch_bjd": [2458000.0],
            "secondary_phase": [0.5],
            "mag": [10.5],
        }
    )
    rows = young.attach_ages(tls, ucc, {})
    targets = young.build_targets(rows, members, catalog, max_age_myr=500)
    assert targets.target.tolist() == ["TIC 100", "TIC 200"]
    t100 = targets.set_index("tic").loc[100]
    assert t100.sector_best == 11
    assert t100.ra_deg == 10.0 and t100.mag == 11.0 and t100.mag_band == "Gaia_G"
    assert t100.membership_prob == 0.9
    t200 = targets.set_index("tic").loc[200]
    assert t200.period_days == 4.0 and t200.period_days_source == "prsa2022"
    assert t200.mag == 10.5
    assert t200.age_myr == 10.0


def test_with_tls_seed_sets_explicit_period_and_keeps_input():
    targets = pd.DataFrame(
        {
            "target": ["TIC 1", "TIC 2"],
            "tls_period_days": [1.5, 2.0],
            "tls_epoch_bjd": [2458500.0, 2458600.0],
            "period_days": [np.nan, 4.0],
            "epoch_bjd": [np.nan, 2458000.0],
            "ephemeris_rule": ["quicklook_alias", "catalog"],
        }
    )
    out = young.with_tls_seed(targets, ["TIC 1"], factor=2)
    assert out.target.tolist() == ["TIC 1"]
    assert out.period_days.iloc[0] == 3.0
    assert out.epoch_bjd.iloc[0] == 2458500.0
    assert out.ephemeris_rule.iloc[0] == "tls_x2"
    assert out.period_days_source.iloc[0] == "tls_gallery"
    assert np.isnan(targets.period_days.iloc[0])
    with pytest.raises(ValueError, match="factor"):
        young.with_tls_seed(targets, ["TIC 1"], factor=3)
