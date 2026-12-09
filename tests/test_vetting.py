import json
import zipfile

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from cbpsurvey import cli
from cbpsurvey.search import runner
from cbpsurvey.sensitivity.thresholds import Criteria
from cbpsurvey.vetting import centroid, novelty, shortlist


def refs(prior=None):
    return dict(
        cbp=pd.DataFrame(
            dict(
                name=["Kepler-34 b"],
                host=["Kepler-34"],
                tic=pd.array([272369124], dtype="Int64"),
                ra=[296.4358],
                dec=[44.6415],
            )
        ),
        ephemerides=pd.DataFrame(
            dict(
                label=["TOI 9.01"],
                tic=pd.array([100], dtype="Int64"),
                epoch=[2459000.0],
                period=[10.0],
                duration_hours=[3.0],
                disposition=["PC"],
            )
        ),
        prior=prior
        if prior is not None
        else pd.DataFrame(
            dict(
                survey=["Davies2026"],
                target=["TIC 300"],
                t0_bjd=[2459100.0],
                t0_tolerance_days=[0.5],
                tic=pd.array([300], dtype="Int64"),
            )
        ),
        manifest={"nasa_cbp": {"retrieved_utc": "2026-12-02T00:00:00"}},
    )


@pytest.mark.parametrize(
    ("t0", "epoch", "period", "expected"),
    [
        (2459020.05, 2459000.0, 10.0, True),
        (2459025.0, 2459000.0, 10.0, False),
        (2459000.05, 2459000.0, np.nan, True),
        (1.0, np.nan, 1.0, False),
    ],
)
def test_on_ephemeris(t0, epoch, period, expected):
    assert novelty.on_ephemeris(t0, epoch, period, 0.1) is expected


def test_classify_known_host_by_position():
    host = dict(tic=None, ra_deg=296.4358, dec_deg=44.6415)
    result = novelty.classify_event(dict(t0=1.0, duration=0.2), host, refs())
    assert result["novelty"] == "known_cbp_host"
    assert "Kepler-34 b" in result["novelty_notes"] and "2026-12-02" in result["novelty_notes"]


def test_classify_toi_event_and_toi_host():
    host = dict(tic=100, ra_deg=0.0, dec_deg=0.0)
    on = novelty.classify_event(dict(t0=2459030.02, duration=0.1), host, refs())
    off = novelty.classify_event(dict(t0=2459035.0, duration=0.1), host, refs())
    assert on["novelty"] == "known_toi_event" and off["novelty"] == "toi_host"


def test_classify_prior_survey_and_new():
    host = dict(tic=300, ra_deg=0.0, dec_deg=0.0)
    same = novelty.classify_event(dict(t0=2459100.2, duration=0.1), host, refs())
    other = novelty.classify_event(dict(t0=2459200.0, duration=0.1), host, refs())
    new = novelty.classify_event(
        dict(t0=1.0, duration=0.1), dict(tic=5, ra_deg=1, dec_deg=1), refs()
    )
    assert same["novelty"] == "prior_survey_event"
    assert other["novelty"] == "prior_survey_host"
    assert new["novelty"] == "new" and "Davies2026" in new["novelty_notes"]


def test_novelty_references_load_from_cache(tmp_path):
    texts = {
        "nasa_cbp": "pl_name,hostname,tic_id,ra,dec\nKepler-34 b,Kepler-34,TIC 272369124,1,2\n",
        "exofop_toi": "TIC ID,TOI,Epoch (BJD),Period (days),Duration (hours),TFOPWG Disposition,"
        "TESS Disposition\n100,9.01,2459000,10,3,,PC\n",
        "exofop_ctoi": "TIC ID,CTOI,Transit Epoch (BJD),Period (days),Duration (hrs),"
        "User Disposition\n200,200.01,2459001,0,4,PC\n",
    }
    sources = {s.ident: s.name for s in novelty.NOVELTY_SOURCES}
    novelty.fetch_references(tmp_path, get=lambda url: texts[sources[url]])
    loaded = novelty.load_references(tmp_path)
    assert loaded["cbp"].tic.iloc[0] == 272369124
    assert list(loaded["ephemerides"].label) == ["TOI 9.01", "CTOI 200.01"]
    assert loaded["ephemerides"].disposition.iloc[0] == "PC"
    assert "Davies2026" in set(loaded["prior"].survey)


def centroid_curve(shift=0.0, n=400):
    rng = np.random.default_rng(3)
    time = 2459000.0 + np.arange(n) * 0.01
    inside = np.abs(time - time[n // 2]) <= 0.1
    return dict(
        time=time,
        x=100 + rng.normal(0, 0.001, n) + shift * inside,
        y=50 + rng.normal(0, 0.001, n),
        quality=np.zeros(n, int),
        crowdsap=0.98,
    )


def test_centroid_shift_detects_motion():
    curve = centroid_curve()
    still = centroid.centroid_shift(curve, curve["time"][200], 0.2)
    moving = centroid.centroid_shift(centroid_curve(0.01), curve["time"][200], 0.2)
    assert still["centroid_ok"] and not moving["centroid_ok"]
    assert moving["centroid_shift_pix"] == pytest.approx(0.01, rel=0.2)
    assert centroid.centroid_shift(curve, 0.0, 0.2) is None


def write_lc(path, curve):
    cols = [
        fits.Column(name="TIME", format="D", array=curve["time"] - 2457000),
        fits.Column(name="MOM_CENTR1", format="D", array=curve["x"]),
        fits.Column(name="MOM_CENTR2", format="D", array=curve["y"]),
        fits.Column(name="QUALITY", format="J", array=curve["quality"]),
    ]
    table = fits.BinTableHDU.from_columns(cols)
    table.header["BJDREFI"] = 2457000
    table.header["BJDREFF"] = 0.0
    table.header["CROWDSAP"] = 0.98
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(path)


def test_event_centroid_reads_fits(tmp_path):
    curve = centroid_curve()
    path = tmp_path / "lc.fits"
    write_lc(path, curve)
    result = centroid.event_centroid([path], curve["time"][200], 0.2)
    assert result["centroid_ok"] and result["crowdsap"] == pytest.approx(0.98)
    assert centroid.event_centroid([path], 0.0, 0.2)["centroid_ok"] is None


def events_frame():
    base = dict(
        snr=12.0,
        delta_bic_systematics=50.0,
        eclipse_overlap=False,
        recurrent_contact=False,
        repeated_phase=False,
        common_time=False,
        masked_confirmed=True,
        primary_pass="residual",
        duration=0.2,
        depth=2e-3,
        depth_err=1e-4,
        t0_err=0.01,
        duration_err=0.02,
        binary_period_days=10.0,
        binary_phase=0.3,
        segment=5,
        depth_ratio_masked=0.9,
        dist_to_gap=3.0,
        raw_depth=2e-3,
    )
    rows = [
        dict(base, target="TIC 1", event_id="TIC 1#1", t0=2459405.0),
        dict(base, target="TIC 1", event_id="TIC 1#2", t0=2459405.6),
        dict(base, target="TIC 1", event_id="TIC 1#3", t0=2459450.0, eclipse_overlap=True),
        dict(base, target="TIC 2", event_id="TIC 2#1", t0=2459030.02),
        dict(base, target="TIC 3", event_id="TIC 3#1", t0=2459500.0, snr=7.5),
        dict(base, target="TIC 3", event_id="TIC 3#2", t0=2459510.0, masked_confirmed=False),
    ]
    return pd.DataFrame(rows)


def test_funnel_counts_each_rejection():
    survivors, counts = shortlist.funnel(events_frame(), Criteria(9, 20, True))
    assert set(survivors.event_id) == {"TIC 1#1", "TIC 1#2", "TIC 2#1"}
    by_step = {c["step"]: c["rejected"] for c in counts}
    assert by_step["overlaps a stellar eclipse"] == 1
    assert by_step["S/N < 9"] == 1
    assert by_step["absent from eclipse-masked reduction"] == 1


def test_distinct_conjunctions_and_scores():
    assert shortlist.distinct_conjunctions(np.array([1.0, 1.5, 30.0]), 10.0) == 2
    assert shortlist.distinct_conjunctions(np.array([]), 10.0) == 0
    row = dict(
        snr=10.0,
        masked_confirmed=True,
        depth_ratio_masked=1.0,
        distinct_conjunctions=2,
        centroid_ok=True,
        centroid_sigma=1.0,
        duration=0.2,
        dist_to_gap=5.0,
    )
    score, priority, notes = shortlist.score_event(row)
    assert priority == "high" and score == pytest.approx(19.5)
    bad = dict(
        row,
        masked_confirmed=False,
        centroid_ok=False,
        centroid_sigma=5.0,
        depth_ratio_masked=4.0,
        dist_to_gap=0.1,
        distinct_conjunctions=1,
    )
    score, priority, notes = shortlist.score_event(bad)
    assert priority == "low" and "centroid shift 5.0 sigma" in notes
    assert shortlist.score_event(dict(row, centroid_ok=None))[1] == "medium"


def write_run(tmp_path):
    run = tmp_path / "run"
    events = events_frame()
    run.mkdir()
    events.to_csv(run / "events.csv", index=False)
    for target in events.target.unique():
        archive = runner.archive_path(run, target)
        archive.parent.mkdir(parents=True, exist_ok=True)
        result = dict(
            orbit_search=dict(
                period_bounds_days=[40.0, 900.0],
                hypotheses=[dict(period_days=123.456, matches=[dict(event=0), dict(event=1)])],
            )
        )
        with zipfile.ZipFile(archive, "w") as zf:
            zf.writestr("search.json", json.dumps(result))
            zf.writestr("events/0001.png", b"png")
            zf.writestr("eclipses.png", b"png")
    return run


def test_build_shortlist_end_to_end(tmp_path):
    run = write_run(tmp_path)
    catalog = pd.DataFrame(
        dict(
            target=["TIC 1", "TIC 2", "TIC 3"],
            tic=[1, 100, 3],
            kic=[None] * 3,
            ra_deg=[0.0] * 3,
            dec_deg=[0.0] * 3,
            mag=[10.0] * 3,
            mission=["TESS"] * 3,
        )
    )
    summary = shortlist.build_shortlist(
        run, Criteria(9, 20, True), catalog, refs(), tmp_path / "cache", tmp_path / "out"
    )
    table = pd.read_csv(tmp_path / "out" / "shortlist.csv")
    known = pd.read_csv(tmp_path / "out" / "known_recoveries.csv")
    assert list(table.event_id) == ["TIC 1#1", "TIC 1#2"] and list(table["rank"]) == [1, 2]
    assert table.distinct_conjunctions.iloc[0] == 1
    assert str(table.orbit_hypothesis_periods.iloc[0]) == "123.46"
    assert table.period_min_days.iloc[0] == 40.0
    assert table.priority.iloc[0] == "medium"  # no centroid coverage without cached FITS
    assert "event.png" in table.figures.iloc[0]
    assert list(known.event_id) == ["TIC 2#1"]
    assert summary["shortlist"] == 2 and summary["known_recoveries"] == 1
    assert json.loads((tmp_path / "out" / "shortlist.json").read_text())[0]["rank"] == 1


def test_build_shortlist_passes_raw_depth_to_vetting(tmp_path):
    run = write_run(tmp_path)
    events = pd.read_csv(run / "events.csv")
    events.loc[events.event_id == "TIC 1#1", "raw_depth"] = 0.0
    events.to_csv(run / "events.csv", index=False)
    catalog = pd.DataFrame(dict(target=["TIC 1"], tic=[1], mission=["TESS"]))
    shortlist.build_shortlist(
        run, Criteria(9, 20, True), catalog, refs(), tmp_path / "cache", tmp_path / "out"
    )
    rejected = pd.read_csv(tmp_path / "out" / "vetting_rejected.csv")
    assert list(rejected.event_id) == ["TIC 1#1"]
    assert rejected.vetting_status.iloc[0].startswith("absent from the raw aperture")


def test_build_shortlist_handles_a_run_without_events(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    (run / "events.csv").write_text("\n")  # aggregate writes no header when nothing was found
    catalog = pd.DataFrame(dict(target=["TIC 1"], tic=[1], mission=["TESS"]))
    summary = shortlist.build_shortlist(
        run, Criteria(9, 20, True), catalog, refs(), tmp_path / "cache", tmp_path / "out"
    )
    assert summary["shortlist"] == 0
    assert summary["funnel"][0] == {"step": "all events", "remaining": 0, "rejected": 0}
    assert pd.read_csv(tmp_path / "out" / "shortlist.csv").empty


def test_cli_vet_shortlist(tmp_path, monkeypatch):
    run = write_run(tmp_path)
    catalog = tmp_path / "c.csv"
    pd.DataFrame(dict(target=["TIC 1"], tic=[1], mission=["TESS"])).to_csv(catalog, index=False)
    criteria = tmp_path / "t.yaml"
    criteria.write_text("criteria:\n  snr_min: 9\n  delta_bic_min: 20\n  require_masked: true\n")
    monkeypatch.setattr(novelty, "load_references", lambda directory: refs())
    args = [
        "vet",
        "shortlist",
        str(run),
        "--catalog",
        str(catalog),
        "--criteria",
        str(criteria),
        "--out",
        str(tmp_path / "out"),
        "--cache",
        str(tmp_path),
    ]
    assert cli.main(args) == 0
    assert (tmp_path / "out" / "shortlist_summary.json").exists()


def test_strict_period_finds_a_background_eclipsing_binary():
    rng = np.random.default_rng(2)
    period = 15.5713
    times = np.array([0, 160, 161, 162]) * period + 2458676.1 + rng.normal(0, 0.005, 4)
    found = shortlist.strict_period(times, period_min=43.9, duration=0.1)
    assert found == pytest.approx(period, abs=1e-3)
    # Allowed circumbinary period, too few events, or irregular times: not periodic.
    assert shortlist.strict_period(times, period_min=10.0, duration=0.1) is None
    assert shortlist.strict_period(times[:2], period_min=43.9, duration=0.1) is None
    assert shortlist.strict_period(np.array([0.0, 13.1, 31.7, 47.3]), 43.9, 0.1) is None


def test_strict_period_ignores_events_of_one_conjunction():
    # Two dips 0.4 d apart (one transit pair) must not define a period.
    times = np.array([100.0, 100.4, 850.0])
    assert shortlist.strict_period(times, period_min=15.5, duration=0.2) is None


def vetting_rows():
    base = dict(
        centroid_ok=True,
        depth=4e-3,
        duration=0.2,
        period_min_days=40.0,
        score=10.0,
        vetting_notes="",
    )
    rows = [
        dict(base, target="TIC A", event_id="TIC A#1", t0=10.0, centroid_ok=False),
        dict(base, target="TIC B", event_id="TIC B#1", t0=20.0, depth=0.05),
        dict(base, target="TIC D", event_id="TIC D#1", t0=40.0, centroid_ok=None),
    ]
    rows += [
        dict(base, target="TIC C", event_id=f"TIC C#{i}", t0=30.0 + n * 12.9)
        for i, n in enumerate((0, 1, 55), 1)
    ]
    return pd.DataFrame(rows)


def test_apply_vetting_splits_blends_periodic_and_stellar_events():
    kept, stellar, rejected, counts = shortlist.apply_vetting(vetting_rows())
    assert list(kept.event_id) == ["TIC D#1"]  # no centroid coverage is not a rejection
    assert list(stellar.event_id) == ["TIC B#1"]
    reasons = dict(zip(rejected.event_id, rejected.vetting_status, strict=True))
    assert reasons["TIC A#1"].startswith("centroid shift")
    assert all(reasons[f"TIC C#{i}"].startswith("strictly periodic") for i in (1, 2, 3))
    steps = {c["step"]: (c["rejected"], c["remaining"]) for c in counts}
    assert steps["centroid shift > 3 sigma"] == (1, 5)
    assert steps["strictly periodic below the stability limit"] == (3, 2)
    assert steps["deeper than 30 ppt (to tertiary-eclipse list)"] == (1, 1)


def test_planet_host_flags_binary_period_matching_a_toi():
    toi = pd.DataFrame(dict(label=["TOI 9.01"], tic=[9], period=[8.880], disposition=["CP"]))
    assert shortlist.planet_host_period(9, 8.8804, toi) == "TOI 9.01"
    assert shortlist.planet_host_period(9, 17.762, toi) == "TOI 9.01"  # twice the period
    assert shortlist.planet_host_period(9, 10.0, toi) is None
    assert shortlist.planet_host_period(8, 8.88, toi) is None
    assert shortlist.planet_host_period(None, 8.88, toi) is None
    single = pd.DataFrame(
        dict(label=["TOI 9.02", "TOI 9.03"], tic=[9, 9], period=[0.0, np.nan], disposition="CP")
    )
    assert shortlist.planet_host_period(9, 8.88, single) is None  # single-transit TOIs
    # Many TOIs are eclipsing binaries first flagged as candidates: only
    # confirmed or known planets explain the binary period.
    for disposition in ("PC", "APC", "FP", None):
        assert shortlist.planet_host_period(9, 8.88, toi.assign(disposition=disposition)) is None


def test_apply_vetting_rejects_misclassified_planet_hosts_first():
    rows = vetting_rows().assign(tic=[1, 2, 3, 4, 4, 4], binary_period_days=10.0)
    toi = pd.DataFrame(dict(label=["TOI 4.01"], tic=[4], period=[10.0], disposition=["KP"]))
    kept, _, rejected, counts = shortlist.apply_vetting(rows, toi)
    assert counts[0]["step"] == "binary period is a known planet's (not an eclipsing binary)"
    assert counts[0]["rejected"] == 3
    reasons = rejected.set_index("event_id").vetting_status
    assert reasons["TIC C#1"].startswith("binary period matches TOI 4.01")


def all_events(rows):
    """Events table as aggregate writes it (all S/N, before the funnel)."""
    base = dict(eclipse_overlap=False, depth=4e-3, duration=0.17, snr=15.0)
    return pd.DataFrame([dict(base, **row) for row in rows])


ECLIPSE = shortlist.ModelEclipse(depth=0.065, duration=0.2)


def test_eclipse_like_event_flags_an_eclipse_left_in_the_residuals():
    events = all_events(
        [
            dict(event_id="TIC E#1", t0=5.0, depth=0.069),  # left in the residuals
            dict(event_id="TIC E#2", t0=9.0, depth=0.019, eclipse_overlap=True),
            dict(event_id="TIC E#3", t0=20.0, depth=0.0044),
        ]
    )
    reason = shortlist.eclipse_like_event(events, ECLIPSE)
    assert "TIC E#1" in reason and "69 ppt" in reason and "65 ppt" in reason
    assert shortlist.eclipse_like_event(events.iloc[1:], ECLIPSE) is None
    assert shortlist.eclipse_like_event(events, shortlist.ModelEclipse(np.nan, np.nan)) is None


def test_eclipse_like_event_needs_an_eclipse_duration():
    # A deep dip much longer than the eclipse is not the binary's eclipse.
    long_dip = all_events([dict(event_id="TIC E#1", t0=5.0, depth=0.069, duration=1.5)])
    assert shortlist.eclipse_like_event(long_dip, ECLIPSE) is None


def test_apply_vetting_rejects_events_on_a_target_whose_model_misses_an_eclipse():
    rows = vetting_rows()
    extra = [
        dict(rows.iloc[-1], target="TIC E", event_id="TIC E#3", t0=20.0, depth=4.4e-3),
        # A lone candidate shaped like its own binary's eclipse: the eclipse at
        # a wrong ephemeris (TIC 192111972, TIC 117516791).
        dict(rows.iloc[-1], target="TIC G", event_id="TIC G#1", t0=50.0, depth=0.016),
    ]
    rows = pd.concat([rows, pd.DataFrame(extra)], ignore_index=True)
    events = all_events(
        [
            dict(target="TIC E", event_id="TIC E#1", t0=5.0, depth=0.069),
            dict(target="TIC E", event_id="TIC E#3", t0=20.0, depth=4.4e-3),
            dict(target="TIC G", event_id="TIC G#1", t0=50.0, depth=0.016, duration=0.1),
            dict(target="TIC D", event_id="TIC D#1", t0=40.0),
        ]
    )
    eclipses = {
        "TIC E": ECLIPSE,
        "TIC G": shortlist.ModelEclipse(depth=0.020, duration=0.12),
        "TIC D": shortlist.ModelEclipse(depth=0.2, duration=0.2),
    }
    kept, _, rejected, counts = shortlist.apply_vetting(rows, events=events, eclipses=eclipses)
    assert list(kept.event_id) == ["TIC D#1"]
    reasons = rejected.set_index("event_id").vetting_status
    assert reasons["TIC E#3"].startswith("binary model misses an eclipse")
    assert reasons["TIC G#1"].startswith("binary model misses an eclipse")
    steps = {c["step"]: c["rejected"] for c in counts}
    assert steps["binary model misses an eclipse"] == 2


def test_periodicity_check_counts_sub_threshold_events_of_similar_depth():
    # Two 4.4 ppt candidates 1426 d apart plus a 4.5 ppt event below the S/N
    # cut: a secondary eclipse at P = 16.981 d (TIC 191965113 at a wrong P).
    period = 16.981
    rows = vetting_rows().iloc[[2]]  # TIC D#1, kept on its own
    cands = pd.DataFrame(
        [
            dict(rows.iloc[0], target="TIC F", event_id="TIC F#4", t0=17.0),
            dict(rows.iloc[0], target="TIC F", event_id="TIC F#5", t0=17.0 + 84 * period),
        ]
    ).assign(period_min_days=62.5, depth=4.4e-3)
    rows = pd.concat([rows, cands], ignore_index=True)
    events = all_events(
        [
            dict(target="TIC F", event_id="TIC F#4", t0=17.0, depth=4.4e-3),
            dict(target="TIC F", event_id="TIC F#5", t0=17.0 + 84 * period, depth=4.4e-3),
            dict(target="TIC F", event_id="TIC F#6", t0=17.0 - period, depth=4.5e-3, snr=11.9),
            dict(target="TIC F", event_id="TIC F#9", t0=30.0, depth=0.04),  # not similar
            dict(target="TIC F", event_id="TIC F#8", t0=11.1, eclipse_overlap=True),
        ]
    )
    kept, _, rejected, _ = shortlist.apply_vetting(rows, events=events)
    assert list(kept.event_id) == ["TIC D#1"]
    reasons = rejected.set_index("event_id").vetting_status
    assert reasons["TIC F#4"].startswith("strictly periodic at 16.98")
    # Without the full event list the two candidates alone are not a train.
    kept, _, _, _ = shortlist.apply_vetting(rows)
    assert set(kept.event_id) == {"TIC D#1", "TIC F#4", "TIC F#5"}


def test_periodicity_check_follows_lookalike_events_into_the_model_eclipses():
    # A blended binary (TIC 317863971): the candidate recurs every 3.7337 d, but
    # most repeats overlap the target's model eclipses.
    period = 3.7337
    base = vetting_rows().iloc[2]  # TIC D#1, kept on its own
    cand = dict(base, target="TIC H", event_id="TIC H#12", t0=100.0, depth=0.0145)
    rows = pd.DataFrame([dict(base), cand])
    events = all_events(
        [
            dict(target="TIC H", event_id="TIC H#12", t0=100.0, depth=0.0145),
            *[
                dict(
                    target="TIC H",
                    event_id=f"TIC H#{n}",
                    t0=100.0 - n * period,
                    depth=0.014,
                    eclipse_overlap=True,
                )
                for n in (1, 2, 4)
            ],
            # The target's own eclipse residuals: other depth, off the train.
            dict(target="TIC H", event_id="TIC H#1x", t0=95.1, depth=0.06, eclipse_overlap=True),
            # Similar depth but three times longer: not the same signal.
            dict(target="TIC H", event_id="TIC H#2x", t0=90.4, depth=0.014, duration=0.6),
        ]
    )
    kept, _, rejected, _ = shortlist.apply_vetting(rows, events=events)
    assert list(kept.event_id) == ["TIC D#1"]
    reasons = rejected.set_index("event_id").vetting_status
    assert reasons["TIC H#12"].startswith("strictly periodic at 3.73")


@pytest.mark.parametrize(
    ("raw_depth", "kept"),
    [(1e-4, False), (-2e-4, False), (2.8e-3, True), (np.nan, True)],
)
def test_apply_vetting_rejects_dips_absent_from_the_raw_aperture(raw_depth, kept):
    # TIC 288525633: 7.4 ppt after correction, 0.2 ppt in the raw aperture.
    rows = vetting_rows().iloc[[2]].assign(raw_depth=raw_depth)
    survivors, _, rejected, counts = shortlist.apply_vetting(rows)
    assert (list(survivors.event_id) == ["TIC D#1"]) is kept
    if not kept:
        assert rejected.vetting_status.iloc[0].startswith("absent from the raw aperture")
    assert "dip absent from the raw aperture" in [c["step"] for c in counts]


def test_model_eclipse_reads_depth_and_duration_from_the_archive(tmp_path):
    archive = tmp_path / "a.zip"
    model = "time,binary_model\n" + "".join(
        f"{t:.2f},{v}\n"
        for t, v in [
            (0.9, float("nan")),  # archived models can hold NaN cadences
            (1.0, 1.0),
            (1.1, 0.99),
            (1.2, 0.935),
            (1.3, 0.99),
            (1.4, 1.0),
            (5.0, 0.995),
        ]
    )
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr("lightcurve.csv", model)
    eclipse = shortlist.model_eclipse(archive)
    assert eclipse.depth == pytest.approx(0.065)
    assert eclipse.duration == pytest.approx(0.2)  # first to last in-eclipse cadence
    with zipfile.ZipFile(tmp_path / "b.zip", "w") as zf:
        zf.writestr("search.json", "{}")
    assert np.isnan(shortlist.model_eclipse(tmp_path / "b.zip").depth)
    assert np.isnan(shortlist.model_eclipse(tmp_path / "missing.zip").depth)


def write_residuals(path, residual, eclipse=None):
    time = np.arange(len(residual)) * 0.0014
    eclipse = np.zeros(len(residual), bool) if eclipse is None else eclipse
    frame = pd.DataFrame(dict(time=time, residual_flux=residual, eclipse_mask=eclipse))
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("lightcurve.csv", frame.to_csv(index=False))
    return path


def test_variability_ratio_compares_scatter_with_point_to_point_noise(tmp_path):
    rng = np.random.default_rng(1)
    noise = 1 + rng.normal(0, 1e-3, 6000)
    quiet = write_residuals(tmp_path / "quiet.zip", noise)
    assert shortlist.variability_ratio(quiet) == pytest.approx(1.0, abs=0.1)
    wave = 0.01 * np.sin(2 * np.pi * np.arange(6000) / 700)
    assert shortlist.variability_ratio(write_residuals(tmp_path / "var.zip", noise + wave)) > 5
    # Deep residuals inside the model eclipses do not count.
    eclipse = np.zeros(6000, bool)
    eclipse[:2000] = True
    dips = np.where(eclipse, noise - 0.05, noise)
    masked = write_residuals(tmp_path / "ecl.zip", dips, eclipse)
    assert shortlist.variability_ratio(masked) == pytest.approx(1.0, abs=0.1)
    assert np.isnan(shortlist.variability_ratio(tmp_path / "missing.zip"))


def test_score_event_notes_strong_variability():
    row = dict(
        snr=20.0,
        masked_confirmed=True,
        depth_ratio_masked=1.0,
        distinct_conjunctions=1,
        centroid_ok=True,
        duration=0.1,
        dist_to_gap=3.0,
    )
    score, priority, notes = shortlist.score_event(dict(row, variability_ratio=14.0))
    assert "strong variability (14x point noise)" in notes and priority == "medium"
    quiet = shortlist.score_event(dict(row, variability_ratio=1.1))
    assert quiet[1] == "high" and quiet[0] > score
    assert shortlist.score_event(dict(row, variability_ratio=np.nan))[1] == "high"
