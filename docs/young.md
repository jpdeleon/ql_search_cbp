# Young-cluster EBs from the Perren 2023 TLS gallery

The main survey searches cataloged TESS EBs (Prša et al. 2022) regardless of age. This extension searches **eclipsing binaries in young open clusters**. They come from the Quicklook TLS gallery of Perren et al. (2023) UCC cluster members (`tql-gallery/gallery/Perren2023`). Most of these EBs are not in the Prša catalog: only 10 of the ~6900 gallery TICs are.

```bash
uv sync --extra search --extra young
G=../tql-gallery/gallery/Perren2023
W=../wakai/data/Perren2023
C=catalog/young_perren2023

# 1. Targets: EB-like members of clusters <= 500 Myr
uv run cbps catalog young $G --ucc $W/UCC_cat.csv --members $W/UCC_members.parquet \
    --eb-catalog catalog/v20261202/eb_catalog.csv.gz --out $C --max-age-myr 500 --workers 8

# 2. SPOC / TESS-SPOC light curves (archive)
scripts/run_survey.sh $C/selected_young_ebs.csv runs/young_perren2023 30

# 3. Targets without them: the gallery's own TGLC light curves (no archive query)
uv run cbps search stage-gallery $C/selected_young_ebs_tglc.csv --gallery $G \
    --summary $C/gallery_tls_summary.csv.gz --cache data/lightcurves_gallery
uv run cbps search run $C/selected_young_ebs_tglc.csv --out runs/young_perren2023_tglc \
    --cache data/lightcurves_gallery --workers 20 --time-limit-min 60
uv run cbps search aggregate runs/young_perren2023_tglc

# 4. Alias failures: retry with explicit TLS seeds at P and 2P
#    (selected_young_ebs[_tglc]_tls_x{1,2}.csv from catalog.young.with_tls_seed)

# 5. Frozen criteria and vetting, per run
uv run cbps vet shortlist runs/young_perren2023 --catalog $C/selected_young_ebs.csv \
    --criteria config/thresholds.yaml --out results/young_perren2023
```

## Target selection (`cbpsurvey.catalog.young`)

1. **Scan.** Read the root HDF5 attributes of every `*_tls.h5` file in the gallery: TLS period, `T0`, depth, SDE, S/N, transit counts, odd/even depths and the SIMBAD type. These are read without loading the light-curve arrays. The scan is cached as `gallery_tls_summary.csv.gz`.
2. **Cluster age.** Map the gallery folder to the UCC `name`, through aliases for folders named differently (Melotte 22 → Pleiades, Melotte 102 → IC 2602, Melotte 25 / Taurus moving cluster → Hyades, NGC 2451A → NGC 2451). Attach `Age_[Myr]` from `UCC_cat.csv`. The `young100_qlp_notch*` samples use one sub-folder per cluster.
3. **EB-like signal.** Each per-sector TLS result is flagged if any of these holds:
   - **deep:** SDE ≥ 10, S/N ≥ 10, depth ≥ 10 ppt, ≥ 2 distinct dips;
   - **odd/even:** SDE ≥ 9, odd and even depths differ by ≥ 5σ, depth ≥ 3 ppt, ≥ 3 dips;
   - **SIMBAD:** `EclBin` or `Eclipsing`;
   - **catalog:** the TIC is in the merged EB catalog (Prša 2022).
4. **Age cut.** The cluster must be at most 500 Myr old (Hyades and older are excluded).
5. **Ephemeris.** Cataloged EBs keep their catalog ephemeris and priors. Otherwise the strongest EB-like TLS result seeds the binary:
   - Odd/even depths differing by ≥ 3σ mean TLS caught both eclipses, so the period is set to 2 × P_TLS, with the epoch on the deeper set.
   - Equal depths are ambiguous, so the period is left empty. Quicklook then fits both the P and 2P two-star models on the same cadences and keeps the better one.
   - If neither fit converges, the target is retried with an explicit TLS ephemeris at P and at 2P (`with_tls_seed`).
6. **Rows.** Positions, Gaia G and membership probability come from `UCC_members.parquet`. Cluster, age, TLS seed values and the selection flags are carried along for vetting.

## Light curves

- **SPOC 120-s, then TESS-SPOC FFI**, from the archive. These are the same products the frozen criteria were calibrated on.
- **Gallery TGLC** (`cbpsurvey.search.gallery`), for members with neither. Each gallery sector (`time_raw`, `flux_raw`) is rewritten as a SPOC-layout FITS file in `data/lightcurves_gallery/`, under the cache-only product `TGLC-gallery`. Sectors with non-positive flux (noise-dominated photometry) are skipped.
  - The gallery stores no usable uncertainties, so each sector gets a constant error: 1.4826 × MAD of its normalized flux.
  - These are 30-min FFI light curves, mostly one sector each. Their median scatter is about 16 ppt per cadence (G ≈ 15), and they have no centroid columns.

The search, the frozen criteria (`config/thresholds.yaml`) and the vetting are unchanged from the main survey.

## Results (gallery scan 2026-12-05, frozen criteria from catalog v20261202)

| Outcome | SPOC / TESS-SPOC | Gallery TGLC | Total |
| --- | ---: | ---: | ---: |
| EB-like members of clusters ≤ 500 Myr | 93 | 85 | **178** |
| **Searched** (binary fitted, residuals searched) | **60** | **22** | **82** |
| No resolved eclipse with any seed (default, TLS P, TLS 2P) | 33 | 55 | 88 |
| Unusable photometry (non-positive flux, or no TGLC sector) | — | 8 | 8 |

Three special cases among the 60 searched SPOC targets:

- **TIC 231936787 and TIC 385165656** were selected under duplicate TIC IDs (TIC 737981830, TIC 809012074). The archive matched their SPOC files within 1″, but the FITS header carries the primary TIC, so the identity check refused them. Rerun under the FITS TIC (`selected_young_ebs_fits_tic.csv`), TIC 231936787 is searched (P = 5.82 d, 0 events). TIC 385165656 has no resolved eclipse with any seed and is counted in that row.
- **TIC 160633268 and TIC 338273577** hung for over 3.5 h on their combined 3–4 SPOC sectors. Each sector was then searched separately (`runs/young_perren2023_persector/`, 30-min limit), and every sector finished in 4–6 min.
  - TIC 160633268 (P = 0.62 d): 2 events in sector 65, both on fitted eclipses at the same binary phase, so they are rejected.
  - TIC 338273577: 7.62 d in sector 11 and 3.81 d (half that) in sectors 99 and 100, with no events.

| Funnel | SPOC / TESS-SPOC | Gallery TGLC |
| --- | ---: | ---: |
| Events | 167 | 0 |
| Overlaps a fitted stellar eclipse | −35 | |
| Repeats at a fixed binary phase | −126 | |
| S/N < 12 | −6 | |
| **Pass frozen criteria** | **0** | **0** |

**Every one of the 178 targets has a recorded outcome. No event passes the frozen criteria in any of the 82 searched young EBs, so there are no new circumbinary planet candidates.**

Notes on the outcomes:

- **No resolved eclipse.** Most of these 88 targets are faint (G = 14–17) members with TLS periods of 0.6–1.1 d. Several in the Pleiades are SIMBAD `Eruptive*`. TLS most likely caught spot modulation of fast-rotating young M dwarfs, or noise, rather than eclipses, and the two-star fit finds none.
- **TGLC searches** recover real EBs. For example, TIC 399566686 (IC 2602, 36 Myr, G = 15.7) is a 1.785 d EB with ~17% eclipses. 15 of the 22 fitted periods equal P_TLS or 2 × P_TLS. The other seven (ratios 6–28) are poorly constrained single-sector fits. TIC 812594503 and TIC 94184691 share one TGLC signal, so one of them is a blend of the other.
- **Zero TGLC events.** At ~1–2% scatter per 30-min cadence, only transits deeper than about 30 ppt could reach S/N 12 in one sector.
- **Repeated-phase veto.** It removes most SPOC events. This is expected for young EBs, whose spotted, often tidally synchronized stars leave residuals that recur at the same binary phase.

Sub-threshold SPOC events that pass every veto except S/N, inspected by eye:

- **TIC 118681038** (CWNU 1129, 13 Myr, three events in sector 44): 9–13% dips lasting 12–16 h, on a light curve that varies by ±15%. This is a dipper or strongly variable YSO, not a planet. The fitted 26.2 d "binary" is not reliable.
- **TIC 77951245** (HSC 1900, 27 Myr, Prša EB, sector 106): a 5 ppt, S/N 7 box placed just before a flare. It is a detrending artifact.

## Sensitivity (injections and nulls on the young EBs)

`cbps sensitivity inject` was run on the searched young EBs themselves, with the same 16 trials per light curve and 4 null surrogates as the survey validation. It was scored at the frozen criteria (S/N ≥ 12, ΔBIC ≥ 40, masked detection not required). `config/thresholds.yaml` was not changed: the grids are in `runs/inject_young_*/criteria_grid.json`.

| Sample | Light curves | Trials | Null curves (passing) | False alarms per curve (95%) |
| --- | ---: | ---: | ---: | ---: |
| SPOC / TESS-SPOC | 50 of 57 (3 failed, 4 timed out) | 676 | 200 (0) | < 0.015 |
| Gallery TGLC | 21 | 260 | 68 (0) | < 0.044 |

Recovery of clear-placement single transits at the frozen criteria (survey validation sample in parentheses):

| Depth | 4 h, SPOC | 10 h, SPOC | 4 h / 10 h, TGLC |
| --- | ---: | ---: | ---: |
| 1 ppt | 0% (0%) | 0% (0%) | 0% |
| 2 ppt | 2% (9%) | 4% (5%) | 0% |
| 4 ppt | 9% (30%) | 8% (14%) | 0% |
| 8 ppt | 14% (54%) | 12% (44%) | 0% |

- **SPOC.** On young EBs, recovery is about a quarter to a third of the survey's at 4–8 ppt. Loosening the criteria does not change this. Even the loosest zero-false-alarm grid point (S/N ≥ 7, ΔBIC ≥ 10, masked required) recovers only 16% (4 h) and 23% (10 h) at 8 ppt. The loss therefore comes from stellar variability, detrending and the binary-phase vetoes, not from the thresholds. Under those loose criteria only TIC 118681038 #2 and #3 would pass, and their 88–126 ppt depths make them stellar.
- **TGLC.** None of the injections is recovered at any grid point. The search of the gallery TGLC light curves has no sensitivity to transits of 8 ppt or shallower, so their zero events place no constraint on such planets.
- **Long baselines.** The 11 slowest targets that completed (`runs/inject_young_spoc_slow`; 2–4 years over 3–4 sectors, most with P < 2 d) recover none of their injections at the frozen criteria, and at most 2% at any zero-false-alarm grid point. Their events are removed by the vetoes or fall below threshold. Sensitivity therefore drops further for multi-year light curves.
- **Coverage of the SPOC sample.** Injections were attempted on 57 of the 60 searched SPOC targets. Three failed because one trial's binary fit did not converge, which discards the whole target (TIC 125755011, 245907051, 366178112). Four exceeded the 12 h per-target limit (TIC 213104008, 311129744, 385458269, 454291408, `runs/inject_young_spoc_slowest`). TIC 467342418 and the two per-sector targets were not injected. The excluded targets are the longest-baseline ones, so the SPOC figures above are, if anything, optimistic.

**What the null result means.** Among the 60 SPOC-searched young EBs, a giant planet giving an 8 ppt single transit would be recovered about 12–14% of the time when it does not overlap an eclipse. Smaller planets would essentially never be recovered. The lack of candidates therefore rules out only a high occurrence of transiting circumbinary giants in this sample. It says nothing about Neptune-size or smaller planets, nor about any planet around the TGLC-only targets.

## Limitations

- **Sensitivity.** Measured above. Improving it needs detrending suited to spotted, fast-rotating young stars, for example a Gaussian-process or spot model fitted together with the binary, before running the existing single-event search.
- **Coverage.** About half the EB-like signals are not binaries in the fitted data. Two targets hung only when their sectors were searched jointly. `cbps search run` and `cbps sensitivity inject` now take `--time-limit-min`, which records a target that runs longer as a failed target (`TimeLimitExceeded`) instead of blocking the batch. The limit is checked between Python operations, so a single long C call finishes before it fires.
- **Unverified ephemerides.** The TGLC ephemerides come from one sector. Archive TGLC or QLP light curves of additional sectors would lengthen baselines and allow multi-conjunction searches.
