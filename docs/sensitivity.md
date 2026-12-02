# Step 4: sensitivity before ranking

Thresholds are chosen on a validation sample and frozen in `config/thresholds.yaml` before the survey event list is examined. The known-planet controls and injections use exactly the same code path and Quicklook revision as the survey.

```bash
uv run cbps sensitivity benchmark-catalog catalog/v20261202      # binary-only rows for the controls
uv run cbps sensitivity known --out runs/known_v20261202 --workers 3
uv run cbps sensitivity inject catalog/v20261202/selected_tess_detached.csv \
    --out runs/inject_v20261202 --size 50 --workers 50
uv run cbps sensitivity freeze runs/inject_v20261202 --output config/thresholds.yaml
uv run cbps sensitivity score-known runs/known_v20261202 --criteria config/thresholds.yaml
```

## Known-planet controls (withheld timings)

| System | Data | Search input |
| --- | --- | --- |
| Kepler-34 (KIC 8572936) | Kepler long cadence, Q4–Q8 | Kirk et al. 2016 binary row only |
| Kepler-35 (KIC 9837578) | Kepler long cadence, Q4–Q8 | Kirk et al. 2016 binary row only |
| TOI-1338 (TIC 260128333) | Every TESS-SPOC/SPOC 120-s sector | Prša et al. 2022 binary row only |

`benchmarks/published_transits.csv` holds the published windows, which never enter the search:

- **Kepler-34/35:** centers of the planet-transit panels (`A/b`, `B/b`) in Welsh et al. 2012 Supplementary Figures 9–10, extracted with `scripts/extract_welsh2012_transits.py`. Tick labels round these to 0.01 d.
- **TOI-1338:** observed mid-times and durations from Wang & Liu 2024, Table 1. The damaged sector-30 transit is not tabulated, so an event there is reported as an extra event.

A window counts as **covered** when there are at least 3 cadences within 0.15 d on each side of the published center. It is **recovered** when an event center lies within half the larger of the event and published durations, plus the timing uncertainty and 0.05 d. Missed windows, recoveries and extra events (with how many overlap stellar eclipses) are reported with and without the frozen criteria.

## Injections and simulated nulls

The validation sample is 50 targets drawn by a seeded random choice (seed 80081) from `selected_tess_detached.csv`, fixed before any survey event is examined. Each target uses up to four sectors.

- **Injections.** Exposure-integrated trapezoids (20% ingress/egress) are injected into the mission flux **before** binary fitting and flattening. Depths are 1, 2, 4 and 8 ppt, durations 4 and 10 h. Each duration has one center clear of eclipse and one straddling a stellar contact, and the same center is reused across depths. That gives 16 trials per light curve. A **new recovery** is a returned event within half the injected duration of the center, with no trigger at that window in the unmodified control.
- **Nulls.** Four planet-free realizations per target reuse the observed timestamps, fitted binary and phase-binned eclipse residual. They add robust out-of-eclipse scatter with lag-one correlation that resets at gaps.

Injection profile, window selection and nulls follow Quicklook's `scripts/benchmark_circumbinary.py`. The nulls omit complex stellar and instrumental variability, so real systematics are handled in vetting (step 5).

## Criteria

A candidate event must pass all of the following:

- S/N ≥ `snr_min`
- ΔBIC versus the systematics model ≥ `delta_bic_min`
- no overlap with a fitted stellar eclipse
- no contact-recurrent residual
- optionally, detection in the independent eclipse-masked reduction

The grid covers S/N 7–15, ΔBIC 10–40 and the masked requirement on or off. The frozen choice maximizes recovery of clear-placement injections with **zero passing null events**. Ties go to the stricter criteria. With N null curves and zero passes, the 95% upper limit on false alarms per light curve is 3/N. The full grid is written to `criteria_grid.json` in the injection run.
