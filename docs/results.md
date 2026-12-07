# Survey results, catalog v20261202 (TESS detached EBs)

Machine-readable deliverables are in [`results/v20261202/`](../results/v20261202/); `manifest.json` lists every file and the run directories they came from (`scripts/publish_results.py`).

## Input and search

| Item | Value |
| --- | --- |
| Catalog snapshot | `catalog/v20261202/selected_tess_detached.csv` ([selection cuts](catalog.md)) |
| Targets attempted / searched | 1541 / **1344** |
| Not searchable | 191 with no resolved binary eclipse in the fitted model; 5 with a TIC mismatch between catalog and FITS header; 1 array-shape error |
| Light curves | SPOC/TESS-SPOC PDCSAP, default quality mask, all sectors |
| Search | Quicklook 1.15.1.dev16 (pinned commit 4ba01b97), cbpsurvey revision 3bea7ef; 3 d biweight per chunk, 0.5 d edge cutoff, fail-closed red-noise S/N ([search](search.md), [sensitivity](sensitivity.md)) |
| Frozen criteria | S/N ≥ 12, ΔBIC ≥ 40, masked detection not required, plus the eclipse-overlap, contact-recurrence, repeated-phase and gap vetoes (`thresholds.yaml`) |

## Sensitivity and false alarms

On the 44 searchable validation targets, with criteria frozen before the survey was examined:

- **0 of 176 null light curves** produce a passing event: fewer than **0.017 false alarms per light curve** (95%), i.e. at most about 23 expected among the 1344 searched targets (95% upper limit; the point estimate is 0).
- Recovery of clear-placement single transits: 54% (4 h) and 44% (10 h) at 8 ppt, 30% and 14% at 4 ppt, under 10% at 2 ppt, none at 1 ppt. Transits on top of stellar eclipses are essentially unrecoverable.
- Known controls, recovered blind: Kepler-34 3/3 windows (2 pass the frozen cut), Kepler-35 2/4 (1 passes), TOI-1338 2/7 (none pass; its transits are at S/N < 12).

## Rejection counts

| Step | Rejected | Remaining |
| --- | --- | --- |
| All events | | 10538 |
| Overlaps a fitted stellar eclipse | 7925 | 2613 |
| Contact-recurrent residual | 5 | 2608 |
| Repeats at a fixed binary phase | 2068 | 540 |
| Coincides with events on ≥ 3 other targets (spacecraft systematics) | 428 | 112 |
| S/N < 12 | 76 | 36 |
| ΔBIC < 40 | 0 | 36 |
| Box runs into a data gap | 2 | 34 |
| Known recovery (TOI 1339 event, set aside) | 1 | 33 |
| Binary period is a confirmed planet's (TIC 269701147 = HD 191939) | 3 | 30 |
| Centroid shift > 3σ (off-target source) | 18 | 12 |
| Binary model misses an eclipse (an eclipse-shaped dip outside the fitted eclipses: wrong binary ephemeris) | 10 | 2 |
| Strictly periodic below the stability limit | 0 | 2 |
| Deeper than 30 ppt → `tertiary_candidates.csv` | 2 | **0** |

## Ranked shortlist (`shortlist.csv`)

**The shortlist is empty: no previously unreported event passes the frozen criteria and the vetting.**

An earlier version of this page (2026-12-02) listed five events on four targets, led by two 4.4 ppt dips on TIC 191965113. All five are eclipses of the target binary itself, left in the residuals because the fitted binary ephemeris was wrong. The catalog periods of these targets come from a single TESS sector, and the joint fit to sectors years apart settled on an alias or a slightly wrong period. The vetting step "binary model misses an eclipse" ([vetting](vetting.md)) now rejects them:

| Former rank | Target | t0 (BJD_TDB) | Depth / duration | What it is |
| --- | --- | --- | --- | --- |
| 1 | TIC 192111972 | 2459598.591 | 15 ppt / 4.4 h | The second observed primary eclipse, the same depth and shape as the sector 20 primary. The fitted 22.84 d ephemeris predicts no eclipse there: the predicted primary falls in the sector 47 gap and both predicted secondaries are flat. Only two eclipses are observed, 733.4 d apart. |
| 2 | TIC 86182628 | 2459662.032 | 22 ppt / 5.2 h | Primary eclipse in sector 49. Event #2 (17.5 ppt, 12.9 d earlier) is the secondary: the two are 0.505 apart in phase, as the fitted secondary phase (0.495), but shifted by a period error that accumulates from sector 22. |
| 3 | TIC 117516791 | 2460173.383 | 16 ppt / 2.5 h | Primary eclipse in sector 68, 0.45 d after the fitted ephemeris predicts it. The flux at the predicted time is flat (0.0 ± 0.4 ppt against 9.5 ppt modelled). |
| 4, 5 | TIC 191965113 | 2458863.212, 2460289.614 | 4.4 ppt / 4 h | Secondary eclipse of an eccentric binary with P = 16.981 d (not the catalog 20.83 d, which the fit aliased to 20.826 d). All four sector windows at phase 0.654 show the same ~5 ppt dip, a third (event #6, S/N 11.9) included; all four 82 ppt primaries align at 16.981 d. |

**Possible tertiary eclipses** (`tertiary_candidates.csv`): TIC 318825030 (34 and 46 ppt, 0.4 d apart, no centroid coverage). TIC 142865103, listed before, is rejected: its fitted model eclipse is 5 ppt while 72–109 ppt eclipses remain in the residuals.

**Known recoveries** (`known_recoveries.csv`): one event on TIC 269701147 on the TOI 1339 ephemeris. HD 191939 is a single planet host misclassified as an EB, not a circumbinary system.

## Follow-up and caveats

- **Binary ephemerides.** Many catalog periods rest on one sector. A wrong period leaves the binary's own eclipses in the residuals, where they pass every per-event veto. The misfit check catches eclipse-shaped residuals, but a better fix is upstream: refit each binary's period from all sectors before the search, and treat a covered predicted eclipse that is not observed as a failed fit.
- The prior-survey epochs in `references/prior_survey_events.csv` were transcribed from text summaries; with an empty shortlist their unverified time system does not affect the result.
- 51 of the 1541 catalog targets have a binary period matching a confirmed planet; the step 1 catalog should exclude them in its next version.
