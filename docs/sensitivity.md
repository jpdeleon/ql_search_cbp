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

### Offline Quicklook CLI recovery test

The [exoplanet.eu target list](../catalog/exoplanet_eu_circumbinary_targets.csv) marks 12 systems for transit recovery. The real-data pytest benchmark selects these rows, runs `ql run --circumbinary-search` on cached FITS files with binary-only priors, and matches the saved events against published times after the search. Currently Kepler-34, Kepler-35 and TOI-1338 have reference windows here. Pytest reports the other nine systems as skipped.

From the repository root, with the search extra installed and the benchmark FITS files under `data/lightcurves`, run:

```bash
source scripts/limits.sh
export CBPS_RECOVERY_CACHE="$PWD/data/lightcurves"
MEMORY_PER_CPU_GB=16 capped 1 uv run --extra search pytest -rs -s tests/test_catalog_recovery.py
```

The test prints recovered/covered windows per system and checks each rate against the blind-search baseline in the known-planet results below. It checks minimum coverage separately, so missing data cannot improve the rate by silently dropping a difficult window. These are raw CLI detections before survey vetting. To score another transit host, add its published windows and source to `benchmarks/published_transits.csv`, its binary-only row to `benchmarks/benchmark_catalog.csv`, and cache the corresponding observations.

The expanded [TESS circumbinary benchmark](../benchmarks/tess_circumbinary/README.md) runs all eligible eclipsing hosts on TESS photometry with published binary ephemerides. It reports transit-window recovery separately from binary fit diagnostics.

## Injections and simulated nulls

The validation sample is 50 targets drawn by a seeded random choice (seed 80081) from `selected_tess_detached.csv`, fixed before any survey event is examined. Each target uses up to four sectors.

- **Injections.** Exposure-integrated trapezoids (20% ingress/egress) are injected into the mission flux **before** binary fitting and flattening. Depths are 1, 2, 4 and 8 ppt, durations 4 and 10 h. Each duration has one center clear of eclipse and one straddling a stellar contact, and the same center is reused across depths. That gives 16 trials per light curve. A **new recovery** is a returned event within half the injected duration of the center, with no trigger at that window in the unmodified control.
- **Nulls (`two-scale-surrogate-3d`).** Four planet-free realizations per target reuse the observed timestamps, fitted binary and phase-binned eclipse residual. The observed residual slower than 3 d (the search's own biweight window) is kept as is. The faster part is replaced, per chunk, by a phase-randomized surrogate with the same power spectrum. Eclipse windows are filled by interpolation and each chunk is mirror-extended before the FFT, so eclipses and chunk ends do not leak power. Nulls use their own random stream (`NULL_STREAM`).

Injection profile and window selection follow Quicklook's `scripts/benchmark_circumbinary.py`.

### Search settings shared by survey, controls and injections

Two wrappers around Quicklook are applied to every search (`src/cbpsurvey/search/edges.py`, `rednoise.py`) and recorded in each run config:

- **Edge cutoff (`edge_cutoff_days = 0.5`).** Flattened flux within 0.5 d of a segment edge (segments split at gaps > 1.5 d) is blanked, because the biweight is unconstrained there.
- **Red-noise rule (`red_scale_rule = fail-closed`).** Quicklook's box S/N uses the larger of white and red noise. The red scale needs at least 10 box depths; in short chunks it previously fell back silently to white noise, which let long dips in short chunks reach S/N 40–70. The red scale is now infinite (no detection) when it cannot be measured.

### Null-model history

| Version | Null | Result |
| --- | --- | --- |
| v1 | single-scale AR(1) scatter | 0 passing nulls, but too smooth: real residual structure missing |
| v2 | two-scale, slow part kept with a window shorter than the search's | slow real dips were copied into the nulls; freeze impossible |
| v3/v4 | two-scale, slow part kept above 3 d, fail-closed red noise, edge cutoff | freeze possible with 0 passing null events |

On TIC 178352046 the v3 surrogate is about 1.5× noisier than the observed residual, so the false-alarm limit is conservative there.

## Criteria

A candidate event must pass all of the following:

- S/N ≥ `snr_min`
- ΔBIC versus the systematics model ≥ `delta_bic_min`
- no overlap with a fitted stellar eclipse
- no contact-recurrent residual
- no repetition at a fixed binary phase in another cycle
- the box does not run into a data gap (`dist_to_gap` ≥ duration/2)
- optionally, detection in the independent eclipse-masked reduction

The grid covers S/N 7–15, ΔBIC 10–40 and the masked requirement on or off. The frozen choice maximizes recovery of clear-placement injections with **zero passing null events**. Ties go to the stricter criteria. With N null curves and zero passes, the 95% upper limit on false alarms per light curve is 3/N. The full grid is written to `criteria_grid.json` in the injection run.

## Results (validation run `runs/inject_v20261202_v4`)

Frozen criteria (`config/thresholds.yaml`): **S/N ≥ 12, ΔBIC ≥ 40, masked detection not required**, with all four vetoes on.

- 50 targets drawn; 44 searchable (6 have no resolved binary eclipse in the fitted model: TIC 122682776, 177175199, 202134374, 25156751, 364107753, 439366537).
- 680 scored injection trials (16 with a control trigger at the same window excluded), 176 null curves.
- **0 null events pass**, so the false-alarm rate is below 3/176 = **0.017 per light curve** (95%).
- Recovery: 19.5% of clear-placement injections, 0.9% of those straddling a stellar contact, 10.3% overall.

| Depth | 4 h, clear | 10 h, clear | 10 h, at contact |
| --- | --- | --- | --- |
| 1 ppt | 0.00 | 0.00 | 0.00 |
| 2 ppt | 0.09 | 0.05 | 0.00 |
| 4 ppt | 0.30 | 0.14 | 0.00 |
| 8 ppt | 0.54 | 0.44 | 0.07 |

The survey is therefore sensitive to single transits deeper than about 4 ppt away from stellar eclipses, roughly Saturn- to Jupiter-sized planets around sunlike binaries, and blind to transits that coincide with stellar eclipses. Adding the gap veto (v3 → v4) changed none of these numbers.

### Known-planet controls (`runs/known_v20261202_v3`, scored with the frozen criteria)

| System | Covered windows | Recovered | Pass frozen criteria | Extra passing events |
| --- | --- | --- | --- | --- |
| Kepler-34 | 3 | 3 | 2 | 0 |
| Kepler-35 | 4 | 2 | 1 | 0 |
| TOI-1338 | 7 | 2 | 0 | 1 |

Every system is recovered blind. The misses that fail the cut are at S/N 7–12 (TOI-1338 b transits are only a few ppt deep) or have low ΔBIC (Kepler-34, 2455508.33). The extra TOI-1338 event (t0 2460836.861, S/N 13.7, 12 h, 3 ppt) is a smooth dip that the controls cannot rule out.

## End-to-end recovery

[Held-out IJspeert experiment](../benchmarks/shortlist_injections/README.md) documents the full-trial injection mode, the paired veto comparison, and the command for replaying saved fits through the production shortlist.
