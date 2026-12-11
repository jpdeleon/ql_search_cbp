# End-to-end detector comparison

**Keep the current detector and vetoes.** The frozen local-noise variant increased raw recovery on the independent sample by four plants but lost one high-priority finalist and gained none. Both policies yielded zero shortlisted candidates on the nulls. The candidate missed the prespecified requirement for a positive net shortlist gain. [Frozen design](FREEZE.md) · [Paired results by depth, duration and placement](fresh/comparison.csv)

| Endpoint | Pilot baseline | Pilot local noise | Independent baseline | Independent local noise |
| --- | ---: | ---: | ---: | ---: |
| Raw trigger matched an attributable plant | 13/70 | 13/70 | 39/143 | 43/143 |
| Plant reached the shortlist | 3/70 | 3/70 | 8/143 | 7/143 |
| Plant reached high priority | 2/70 | 2/70 | 7/143 | 6/143 |
| Null realization produced any finalist | 0/16 | 0/16 | 0/32 | 0/32 |

All eight pilot controls fitted. Across 63 planted trials, eight unchanged controls and 16 nulls, the baseline emitted 176 raw triggers and the variant 138 across search passes. One of 71 plants coincided with an unchanged-control trigger. The same three attributable plants survived both policies. The [loss audit](AUDIT.md) accounts for all 70 attributable windows, compares same-star planet-free noise, and traces both individual veto exceptions through the remaining production gates. [Pilot trial records](pilot/trial_pairs.csv)

On the fresh sample, 16 of 20 unchanged controls fitted. All four deliberately included historical fit failures again failed the resolved-eclipse check. One planned placement had no eligible center. The 127 planted trials contained 143 events across four depths (1–8 ppt), four durations (1–10 h), and clear and contact placements. All 143 entered the common attributable denominator. Across 175 completed controls, plants and nulls, the detectors emitted 103 and 107 raw triggers respectively. Six plants gained a raw match and two lost one. None of the six gained matches reached the shortlist. [Target sample](fresh_sample.csv) · [Trial statuses and failures](fresh/trial_pairs.csv) · [Event-level changes](fresh/plant_pairs.csv)

The one lost finalist was the 1-hour, 4-ppt clear injection on TIC 124651804. Its prewhitened S/N fell from 12.32 to 10.52, crossing the frozen survey cut of 12. Its local systematics ΔBIC remained 57.15. Both policies used the same fitted photometry and the same background population for the common-time veto. [Changed triggers](fresh/changed_triggers.csv)

![Pilot retained depth and blind-grid scores; independent shortlist retention by depth](recovery.png)

The independent shortlist rates were 5.6% and 4.9%, a paired difference of −0.7 percentage points. Only 16 independent fitted stars contribute, so these rates have broad uncertainty. The conservative host-weighted 95% bounds are 0–39.6% for baseline and 0–38.9% for local noise. With two null realizations per fitted host, the corresponding per-realization bounds are 0–34.0%. The comparison table also reports the paired change interval allowing dependence among trials on each star. The cohort was stratified by previously measured properties. The results measure automated flux-level retention in this cohort; pixel-level source attribution and human-review retention remain open in [issue 11](https://github.com/jpdeleon/ql_search_cbp/issues/11). [Independent null outcomes](fresh/null_pairs.csv)

The candidate was frozen in `2ebf434` before scoring the independent sample. Reference-detector replay checked the production trigger counts, times, depth, duration, S/N, ΔBIC and contact annotations in all 134 pilot and 262 independent source archives. The scored tables were cross-checked against the saved original and candidate ZIPs. [Pilot archive pairs](pilot/archive_pairs.csv) · [Independent archive pairs](fresh/archive_pairs.csv) · [Scoring revisions](fresh/provenance.json) · [Reproduction commands](README.md)
