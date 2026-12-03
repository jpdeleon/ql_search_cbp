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
| Strictly periodic below the stability limit (TIC 76758733, background EB at 15.57 d) | 4 | 8 |
| Deeper than 30 ppt → `tertiary_candidates.csv` | 3 | **5** |

## Ranked shortlist (`shortlist.csv`)

All five events are previously unreported: no confirmed circumbinary host, TOI or CTOI event, or prior-survey host on these TICs. Depths and durations below are the box-fit values; panels in `results/v20261202/figures/`.

| Rank | Target | t0 (BJD_TDB) | Depth | Duration | S/N | Binary period | Manual vetting |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | TIC 192111972 | 2459598.591 | 15 ppt | 4.4 h | 148 | 22.84 d | Smooth V-shaped dip, about 20 ppt and 9 h first-to-last contact, identical in raw and both reductions. Ingress is about half the event: more like a grazing stellar (tertiary or background) eclipse than a planet. |
| 2 | TIC 86182628 | 2459662.032 | 22 ppt | 5.2 h | 90 | 26.54 d | About 28 ppt, 7–8 h, long ingress; near the 30 ppt planet limit. Likely stellar; needs pixel-level check. |
| 3 | TIC 117516791 | 2460173.383 | 16 ppt | 2.5 h | 28 | 19.45 d | About 20 ppt, 3 h, noisy but clear in raw and both reductions. Plausible giant-planet single transit. |
| 4 | TIC 191965113 | 2458863.212 | 4.4 ppt | 4.6 h | 14.5 | 20.83 d | Two dips of the same depth and duration 1426 d apart (sectors 20 and 73), both in raw and both reductions, centroid within 2.3σ. **Best circumbinary candidate.** |
| 5 | TIC 191965113 | 2460289.614 | 4.4 ppt | 3.9 h | 12.8 | 20.83 d | Second event of rank 4. |

**Possible tertiary eclipses** (`tertiary_candidates.csv`): TIC 142865103 (72 ppt, 5.7 h, S/N 382) and TIC 318825030 (34 and 46 ppt, 0.4 d apart, no centroid coverage).

**Known recoveries** (`known_recoveries.csv`): one event on TIC 269701147 on the TOI 1339 ephemeris. HD 191939 is a single planet host misclassified as an EB, not a circumbinary system.

## Follow-up and caveats

- Pixel-level difference imaging for all five events; the centroid test uses pipeline centroids only.
- Radial-velocity or archival photometry (ASAS-SN, WASP, ZTF) to search for further tertiary eclipses of TIC 192111972 and TIC 86182628.
- TIC 191965113: predict the next conjunctions from the two epochs and the binary period range, and search later TESS sectors.
- The prior-survey epochs in `references/prior_survey_events.csv` were transcribed from text summaries. No shortlisted TIC appears there, so their unverified time system does not affect this list.
- 51 of the 1541 catalog targets have a binary period matching a confirmed planet; the step 1 catalog should exclude them in its next version.
