# Step 5: vetting, novelty and the ranked shortlist

Run only after `config/thresholds.yaml` has been frozen (step 4).

```bash
uv run cbps vet references                      # NASA CBP table, ExoFOP TOI and CTOI lists
uv run cbps vet shortlist runs/tess_v20261202 \
    --catalog catalog/v20261202/selected_tess_detached.csv \
    --criteria config/thresholds.yaml --out results/tess_v20261202
```

## Rejection funnel

Each event in `events.csv` is tested in this fixed order and counted at the first step it fails (`shortlist_summary.json → funnel`):

1. Overlaps a fitted stellar eclipse.
2. Contact-recurrent residual.
3. Repeats at a fixed binary phase in another cycle (`repeated_phase`).
4. Coincides with events on at least 3 other targets (`common_time`, spacecraft systematics).
5. S/N below the frozen minimum.
6. ΔBIC versus the systematics model below the frozen minimum.
7. Missing from the independent eclipse-masked reduction, when the frozen criteria require it.
8. The box runs into a data gap or edge (`dist_to_gap` < duration/2): one side has no baseline. This veto is part of the frozen criteria and is applied identically to injected and null events.

## Vetting rejections

Events that pass the criteria and are not known recoveries then face six vetting rules, in this order. Each rule is counted in `shortlist_summary.json → vetting`, and each rejected event gets a reason in `vetting_status`.

1. **The binary period is a known planet's.** The catalog period is within 1% of ½, 1 or 2 times the period of a confirmed or known planet (TOI disposition CP or KP) on the same TIC, so the "eclipses" are planet transits and the target is a single planet host misclassified as an eclipsing binary (e.g. TIC 269701147 = HD 191939, whose 8.88 d "binary" period is planet b). Candidate and false-positive TOIs are ignored: on these targets they are mostly the eclipsing binary itself, first flagged as a transit. In catalog v20261202, 51 of 1541 targets match a CP/KP planet. These go to `vetting_rejected.csv`.
2. **Centroid shift > 3σ.** The in-transit centroid moves, which points to an off-target source. These go to `vetting_rejected.csv`. Missing centroid coverage is not a rejection.
3. **Binary model misses an eclipse.** Some event on the target, at any S/N and including the candidate itself, lies outside the fitted eclipses with at least half the depth of the model's deepest eclipse and between 1/3 and 3 times its duration (first to last contact, read from the archived `binary_model`). That dip is the binary's own eclipse, left in the residuals because the fitted ephemeris (period, epoch or eccentricity) is wrong, so every event on the target is rejected. This happens when the catalog period rests on one sector and the joint fit to sectors years apart settles on an alias: all five events of the first v20261202 shortlist were such eclipses (see [results](results.md)). A real transit as deep and as long as the binary's eclipse would also be rejected; these are listed with the reason in `vetting_rejected.csv` for inspection.
4. **Strictly periodic below the stability limit.** At least 3 events (one per conjunction: events within max(2 durations, 1 d) are merged) lie within 0.05 d of a linear ephemeris whose period is below the target's minimum stable circumbinary period (`period_min_days`). The train includes the target's sub-threshold events outside the fitted eclipses whose depth is within a factor 2 of the candidates', so a secondary eclipse left by a wrong binary period is caught even when one of its dips falls below the S/N cut. A second train is tested for each candidate: the target's events of similar depth (within a factor 2) and duration (2/3 to 1.5 times), **including those that overlap the model eclipses**. This catches a second binary blended into the aperture, whose repeats fall partly inside the target's model eclipses (TIC 317863971, 3.73 d), and a model whose eclipses sit at the wrong times (TIC 89614511, 4.14 d). A circumbinary planet can neither orbit that fast nor transit strictly periodically, so either train points to a background eclipsing binary or a mis-fitted one. These go to `vetting_rejected.csv`.
5. **Dip absent from the raw aperture.** The depth measured in the raw aperture photometry (`raw_depth` in `events.csv`) is below a quarter of the detected depth, so the light-curve correction or the detrending made the dip (TIC 288525633: 0.2 ppt raw, 7.4 ppt detected). A missing raw depth is not a rejection. These go to `vetting_rejected.csv`.
6. **Deeper than 30 ppt.** Implausible for a planet in the binary's combined light. These events are kept, as possible tertiary (stellar) eclipses, in `tertiary_candidates.csv`.

## Vetting diagnostics on survivors

| Diagnostic | Source | Effect |
| --- | --- | --- |
| Both reductions | Quicklook residual and eclipse-masked passes | ×1.5 score; required for high priority |
| Detrending dependence | masked/residual depth ratio within 0.5–2 | required for high priority |
| Centroid motion | flux-weighted `MOM_CENTR1/2` in event vs. linear baseline (±1.5 durations) | shift ≥ 3σ: ×0.3 score, low priority |
| Contamination | `CROWDSAP` from the light-curve header | reported |
| Data gap | event within one duration of a gap | ×0.7 score |
| Variability | out-of-eclipse scatter after detrending over the point-to-point noise (`variability_ratio`) | above 5: ×0.7 score, priority at most medium |
| Distinct conjunctions | events more than one binary period apart | ≥ 2: ×1.3 score |
| Orbit linking | Quicklook `orbit_search` period bounds and the hypotheses that use the event | reported |

The score starts from the event S/N. Follow-up **priority** depends only on the three pass/fail checks: both reductions, a robust depth, and a clean centroid.
- **high**: all three pass.
- **medium**: two pass. A missing centroid measurement counts as a failure.
- **low**: fewer than two pass.

The centroid test uses mission-pipeline centroids from the cached light curves. It is a screening proxy, not a substitute for pixel-level difference imaging of shortlisted targets.

## Novelty

Every surviving event is compared against these references. Each row records the retrieval date of the reference tables used.

| Reference | Match | Status |
| --- | --- | --- |
| NASA Exoplanet Archive `pscomppars`, `cb_flag = 1` | TIC, or within 5″ | `known_cbp_host` |
| ExoFOP TOI and CTOI lists | same TIC; event on the published ephemeris (± half durations + 0.1 d) | `known_toi_event`; otherwise `toi_host` |
| `references/prior_survey_events.csv` (Davies et al. 2026; Oddo et al. 2026) | same TIC; epoch within tolerance | `prior_survey_event`; otherwise `prior_survey_host` |

The prior-survey epochs were transcribed from text summaries of the papers. The time system of Oddo et al. was not confirmed, so these rows carry wide tolerances and are marked for verification.

Events with status `known_cbp_host`, `known_toi_event` or `prior_survey_event` go to `known_recoveries.csv`. Everything else faces the vetting rejections, and the survivors are ranked in `shortlist.csv`.

## Outputs

- `shortlist.csv` and `shortlist.json`, with one row per event:
  - rank, priority, score
  - IDs and coordinates
  - t0 ± error (BJD_TDB), depth ± error, duration ± error, S/N, ΔBIC
  - binary period and phase, segment
  - diagnostics, number of distinct conjunctions, planet-period range and hypotheses
  - novelty status and notes, vetting notes, figure paths
- `known_recoveries.csv`: the same columns, for events on known systems.
- `vetting_rejected.csv` and `tertiary_candidates.csv`: the same columns plus `vetting_status`, the reason for each event.
- `shortlist_summary.json`: frozen criteria, rejection funnel, vetting counts, counts by priority, and the reference-table manifest (URL, sha256, retrieval time).
- `figures/<event>/`: event, eclipse and light-curve panels taken from the Quicklook archive.

An empty `shortlist.csv` is a valid result. It is interpreted together with the funnel counts and the step 4 sensitivity.
