# Quicklook circumbinary planet survey

This repository tracks the target list, search runs, and candidate vetting for a survey of cataloged eclipsing binaries (EBs). The survey plan originated in [Quicklook issue #80](https://github.com/jpdeleon/quicklook/issues/80). The single-target detection pipeline lives in [Quicklook](https://github.com/jpdeleon/quicklook).

## Science goal

Produce a **short, ranked list of previously unreported circumbinary planet candidates**, with photometric evidence and a reason to follow up each candidate. Start with detached TESS binaries, use Kepler for recovery benchmarks, and include K2 EVEREST photometry where available.

Quicklook supplies the `ql run --circumbinary-search` command. Its design includes reference figures centered on published transit times. To measure recovery, run the search with those times withheld, then compare its detections with the published windows. [Benchmark issue #75](https://github.com/jpdeleon/quicklook/issues/75) · [Search design and figures in PR #79](https://github.com/jpdeleon/quicklook/pull/79) · [Single-target implementation in PR #81](https://github.com/jpdeleon/quicklook/pull/81) · [Pilot validation results](https://github.com/jpdeleon/quicklook/blob/75ad151/docs/circumbinary-validation.md)

## Survey workflow

1. **Build a versioned EB target table.** Start from the TESS EB Catalog and Villanova Kepler EB Catalog. Keep TIC/KIC, coordinates, morphology, binary period, primary epoch and time system, secondary phase, eclipse depths and widths, and sectors/quarters. Enrich with published eccentricity, inclination, fractional radii, flux ratio, mass ratio and uncertainties where available. Record provenance per parameter, resolve duplicate identifiers and ephemerides, and carry missing values explicitly. [TESS EBs at MAST](https://stdatu.stsci.edu/hlsp/tess-ebs) · [Villanova Kepler EB Catalog](https://keplerebs.villanova.edu/search)
2. **Feed each catalog row to Quicklook.** Use binary measurements as starting values or priors. Refine the ephemeris on the actual observations to account for elapsed cycles and eclipse-timing variations. Fit both stellar eclipses with Quicklook’s exposure-integrated two-star eclipse model. Save the original flux, binary model, flattened residuals, quality flags and coverage mask. Also produce an independently flattened light curve with stellar eclipse windows excluded. Compare the two around every candidate and flag repeated residuals at the same binary phase.
3. **Search both reductions blind to planet ephemerides.** Scan the subtracted and independently masked light curves for individual dips across a range of durations, then test whether their times and widths are consistent with crossings of either moving star. Keep isolated events for short baselines. Two crossings in one conjunction can support a candidate without establishing its orbital period. For targets with multiple observed conjunctions, compare orbit-linked detections against a quasi-periodic or dynamical search. Record competing period and host-star assignments.
4. **Measure sensitivity before ranking discoveries.** Freeze thresholds on a validation sample. Withhold planet timings when running Kepler-34, Kepler-35 and a TESS positive control such as TOI-1338. Compare the frozen event list with the literature and report recoveries, misses and extra events. Inject simulated planet transits into the light curves *before* eclipse removal, varying depth, duration and binary phase, including ingress/egress. Estimate false alarms on control light curves with the same cadence, gaps and binary residuals.
5. **Vet and check novelty.** Inspect each surviving event in original and residual photometry, alternate extractions where available, and target-pixel or centroid diagnostics. Check for eclipse-subtraction artifacts, instrumental events, background EBs and eclipsing triples. Cross-match host aliases **and event epochs** against confirmed systems, public candidate lists and previous CBP surveys, including the papers below. Record the date and source of each check. Rank by evidence across events, robustness to detrending, and confidence that the signal comes from the target.

## Implementation status

| Step | Command | Documentation |
| --- | --- | --- |
| 1. EB target table | `uv run cbps catalog fetch / build / select` | [docs/catalog.md](docs/catalog.md) |
| 2–3. Blind search and survey tables | `uv run cbps search run / aggregate` | [docs/search.md](docs/search.md) |
| 4. Sensitivity and frozen criteria | `uv run cbps sensitivity known / inject / freeze / score-known` | [docs/sensitivity.md](docs/sensitivity.md) |
| 5. Vetting, novelty and ranked shortlist | `uv run cbps vet shortlist` | [docs/vetting.md](docs/vetting.md) |
| Young-cluster EBs (Perren 2023 TLS gallery) | `uv run cbps catalog young` | [docs/young.md](docs/young.md) |
| OBAF EBs (IJspeert et al. 2024), second sample | `uv run cbps catalog ijspeert` | [docs/ijspeert.md](docs/ijspeert.md) |

**Results (catalog v20261202):** 1344 of 1541 TESS detached EBs searched; 0 of 176 null light curves pass the frozen criteria (< 0.017 false alarms per light curve); Kepler-34, Kepler-35 and TOI-1338 recovered blind. 10538 events reduce to an **empty shortlist**: the five events listed earlier are eclipses of their own binaries left in the residuals by wrong binary ephemerides (corrected 2026-12-07). See [docs/results.md](docs/results.md) and [`results/v20261202/`](results/v20261202/).

Install with `uv sync`. Run tests with `uv run pytest`.

## Optional K2 coverage

For catalog targets with a secure EPIC cross-match, query MAST for K2 EVEREST v2 light curves. Record EPIC, campaign, cadence, archive product and version. Convert BKJD to BJD (TDB), preserve K2 and EVEREST quality bits, and process each campaign separately. Search the corrected flux and compare candidate windows with the original aperture flux and spacecraft roll artifacts. Record missing campaigns as gaps in coverage. [MAST EVEREST archive](https://stdatu.stsci.edu/hlsp/everest) · [EVEREST FITS columns and quality bits](https://luger.dev/everest/fitsfiles.html)

## EB catalogs indexed by Wakai

Wakai registers these VizieR sources in `wakai/catalog_keys.py::VIZIER_KEYS_BINARY_STAR_CATALOG` and uses them for per-star lookups in `wakai/star.py`. Download versioned tables for batch use. Preserve epoch offsets, component conventions and parameter uncertainties when joining duplicate targets. [Wakai registry](https://github.com/jpdeleon/wakai/blob/HEAD/wakai/catalog_keys.py)

| Wakai keys and VizieR IDs | Survey use |
| --- | --- |
| `Prsa2022` — `J/ApJS/258/16` | Base TESS target list, ephemerides and eclipse morphology. [MAST](https://stdatu.stsci.edu/hlsp/tess-ebs) |
| `IJspeert2024` — `J/A+A/691/A242` | O–F-selected TESS sample. The VizieR release lists per-year SPOC/QLP periods and epochs only, without eccentricities or scaled separations. Used as an independent period-alias check. [IJspeert et al.](https://doi.org/10.1051/0004-6361/202450507) |
| `Justesen2021` — `J/ApJ/912/123` | Table 2 gives orbital parameters for 748 southern TESS binaries. Cross-match by TIC and retain the catalog’s eccentricity-component conventions. [Catalog description](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/ApJ/912/123?format=html) |
| `Shi2022` — `J/ApJS/259/50` | Add 1,626 EA-type TESS binaries, checking for overlap and suitability for a detached-star fit. [VizieR](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/259/50) |
| `Southworth2015` — `V/152` and `Graczyk2019` — `J/ApJ/872/85` | Cross-match well-characterized detached binaries for component masses and radii where available. These constrain the mass ratio and absolute scale. [DEBCat](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=V/152) · [Graczyk sample](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/872/85) |
| `Zasche2022` — `J/A+A/664/A96`, `Ding2024` — `J/AJ/167/192` and `Pesta2023` — `J/A+A/672/A176` | Flag known multiply eclipsing systems (Zasche) and contact-binary candidates (Ding, Pesta) when reviewing tertiary eclipses and poor detached-binary fits. |

Additional Wakai references include `Pawlak2016` for Magellanic System EBs and the false-positive catalogs `Abdul-Masih2016`, `Collins2018` and `Schanche2019`. Match flags to the actual source and event before rejecting a candidate.

## Relevant search pipelines

Welsh et al. visually inspected 750 binaries after trying eclipse subtraction and finding that residuals generated spurious detections. Their experience motivates the masked-light-curve comparison and recovery tests above. [Welsh et al. 2012, §13](https://arxiv.org/html/1204.3955#S13)

| Prior work | What to use in this survey |
| --- | --- |
| [Davies et al. 2026, mono-cbp](https://doi.org/10.1093/mnras/stag743) | Closest end-to-end comparison. Removed eclipses, detrended TESS EB light curves, searched individual events, applied automated vetting and tested injections. Their survey reported one candidate event. Compare target and event overlap before claiming novelty. |
| [Windemuth et al. 2019, QATS-EB](https://arxiv.org/abs/1909.07443) | Corrects for timing and duration changes caused by binary motion, then runs a quasi-periodic search. Benchmark for linking weak events over a long baseline. |
| [Martin & Fabrycky, STANLEY](https://arxiv.org/abs/2101.03186) | Uses binary-specific detrending and N-body integrations to stack transits of varying duration and spacing. Benchmark for multi-conjunction candidates. |
| [Oddo et al. 2026, TESS M-dwarf EB survey](https://arxiv.org/abs/2610.22625) | Applied a single-transit algorithm to a defined EB sample, reported a candidate planet-sized object and evaluated sensitivity and observing-window effects. Include its published candidate in the novelty check. |

[Literature search on Science Made Readable](https://ask.sciencemadereadable.com/automated%20transit%20search%20for%20circumbinary%20planets%20in%20Kepler%20and%20TESS%20eclipsing%20binaries?k=25)

## Completion criteria

- Publish the input catalog snapshot, selection cuts, number of targets searched successfully, search settings, and blind recovery and false-alarm results.
- Deliver a machine-readable candidate shortlist with target IDs, event epochs and uncertainties, depth, duration, signal-to-noise, binary phase, number of distinct conjunctions, plausible period range if constrained, and novelty and vetting notes. Attach original/residual event panels, folded eclipse diagnostics, and a follow-up priority for each entry.
- Report known recoveries separately. If no previously unreported signal passes the fixed criteria, publish the empty shortlist with the survey sensitivity and rejection counts.

## Manual vetting

[The candidate index](for_manual_vetting/index.csv) lists new circumbinary
signals awaiting follow-up, one row per event. Each row records the manual
assessment and links to its three plots using repository-relative paths.
Exclude every catalogued benchmark host, including events at other epochs on
that host. Use the latest manual assessment when a pipeline shortlist still
contains a rejected event. Historical review material is in
`reviewed_vetting/`, and recovery outputs are in `benchmarks/`.

The [run results index](docs/run-results.md) covers catalog searches, benchmark
diagnostics, injection tests and retries. Each local run directory also contains
a `RESULTS.md` pointing to its evidence.
