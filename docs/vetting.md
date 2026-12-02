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

## Vetting diagnostics on survivors

| Diagnostic | Source | Effect |
| --- | --- | --- |
| Both reductions | Quicklook residual and eclipse-masked passes | ×1.5 score; required for high priority |
| Detrending dependence | masked/residual depth ratio within 0.5–2 | required for high priority |
| Centroid motion | flux-weighted `MOM_CENTR1/2` in event vs. linear baseline (±1.5 durations) | shift ≥ 3σ: ×0.3 score, low priority |
| Contamination | `CROWDSAP` from the light-curve header | reported |
| Data gap | event within one duration of a gap | ×0.7 score |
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

Events with status `known_cbp_host`, `known_toi_event` or `prior_survey_event` go to `known_recoveries.csv`. Everything else is ranked in `shortlist.csv`.

## Outputs

- `shortlist.csv` and `shortlist.json`, with one row per event:
  - rank, priority, score
  - IDs and coordinates
  - t0 ± error (BJD_TDB), depth ± error, duration ± error, S/N, ΔBIC
  - binary period and phase, segment
  - diagnostics, number of distinct conjunctions, planet-period range and hypotheses
  - novelty status and notes, vetting notes, figure paths
- `known_recoveries.csv`: the same columns, for events on known systems.
- `shortlist_summary.json`: frozen criteria, rejection funnel, counts by priority, and the reference-table manifest (URL, sha256, retrieval time).
- `figures/<event>/`: event, eclipse and light-curve panels taken from the Quicklook archive.

An empty `shortlist.csv` is a valid result. It is interpreted together with the funnel counts and the step 4 sensitivity.
