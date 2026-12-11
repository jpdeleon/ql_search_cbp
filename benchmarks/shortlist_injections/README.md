# Held-out IJspeert shortlist calibration

[Measured recovery and false alarms](RESULTS.md) · [Fixed sample](sample.csv) · [Production regression events](regression.csv)

## Experiment

The pilot uses eight IJspeert binaries. The seeded draw takes two stars from each combination of SPOC or TESS-SPOC photometry and quiet or strongly variable residuals. Eligibility requires a successful original fit and at most 20,000 cadences across all selected sectors. The draw excludes previous injection samples, the earlier prewhitening comparison and manually reviewed hosts. The sample file records the shortest sector cadence and count of finite centroid measurements. The results describe this balanced, previously fitted sample.

For each target the experiment first searches the unchanged photometry. The planted and null trials then start independently from the same input. The planted grid covers 1, 2, 4 and 10 hours at clear and stellar-contact placements. Each target gets all four depths (1, 2, 4 and 8 ppt), rotated across placements and targets. One clear placement per target asks for two transits separated by more than a day. A placement without enough eligible centers is recorded. Both aperture fluxes receive the exposure-integrated signal with their own per-sector normalization.

Each planet-free realization uses the two-timescale surrogate on the corrected flux. The raw aperture shares that stellar signal and adds a surrogate of its normalized difference from the corrected channel in each source. The centroid measurements come from the original FITS files. These flux-level injections measure the behavior of the automated shortlist with those observed centroids. Pixel-level blend validation and blinded manual review are separate parts of [issue 11](https://github.com/jpdeleon/ql_search_cbp/issues/11).

Each trial uses the production search, computes variability on the first-pass residuals, and runs the prewhitened search when the ratio exceeds five. Each pass replaces the target's full event list in that pass's survey. All other targets supply contemporaneous events. The replay recomputes common-time flags, vets candidates using that trial's model and all its events, and ranks the survivors across that pass. The paired comparison uses the shorter member of each duration pair to calculate the phase window. The survey uses the longer duration by default.

Only after ranking does scoring match a planted center to a trigger within half the planted duration. An event surviving either search pass counts once. Coincidences with unchanged-control triggers are recorded and excluded from attributable recovery. The null outcome counts whether a target realization has any shortlisted event across either pass. Independent target counts accompany every interval.

## Reproduce

From a checkout containing the two production runs, novelty references and cached FITS files, use a fresh output directory. The held-out target IDs and the injection seed are fixed separately.

```bash
source scripts/limits.sh
export MPLBACKEND=Agg
capped 8 uv run --extra search cbps sensitivity inject \
  catalog/ijspeert2024_v20261207/selected_ijspeert_detached.csv \
  --end-to-end --sample benchmarks/shortlist_injections/sample.csv \
  --baseline-run runs/ijspeert2024_v20261207 --variable-run runs/ijspeert2024_sines \
  --seed 61211 --nulls 2 --workers 8 --out runs/ijspeert_end_to_end_reproduction
```

To score the retained trial archives again, run the following command. Each ZIP includes the fitted time series, all events, orbit search and plots. The archive manifest records its relative path and SHA-256 digest.

```bash
capped 1 uv run --extra search cbps sensitivity replay runs/ijspeert_end_to_end \
  --baseline-run runs/ijspeert2024_v20261207 --variable-run runs/ijspeert2024_sines
```

[Sample selection](sample.py) reproduces the draw from the survey and historical exclusion lists. [Regression replay](regression.py) checks dispositions, priorities, rejection reasons and shortlist ranks against the original survey tables.
