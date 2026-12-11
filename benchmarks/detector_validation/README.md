# Blind detector validation

[Loss and veto audit](AUDIT.md) · [Frozen comparison design](FREEZE.md) · [Independent results](RESULTS.md)

## Inputs

The [pilot](../shortlist_injections/README.md) contains complete searches on eight stars. The [independent draw](fresh_sample.csv) adds 20 stars. Both samples use binary-only priors, exposure-integrated flux injections before binary fitting, unchanged-control searches, and same-star planet-free surrogates. Prewhitening is selected independently for each trial. No planet reference or injection truth enters the blind grid, peak refinement, production vetoes or ranking.

The candidate uses the existing fitted and prewhitened light curves. It exchanges only the grid noise estimate. Event refinement, local BIC, masked/residual pairing, contact-recurrence annotation and orbit linking use the pinned Quicklook implementation. Comparing the reference replay with each original archive checks event counts, times, scores, durations, depths, BIC and contact flags. The candidate ZIPs contain the full input/reduced light curves, fit, new event records and recomputed orbit hypotheses. Per-event plots from the original detector refer to its original triggers.

## Reproduce

Use the pinned `uv` environment, cached FITS files, survey events, and references described in the pilot report. The independent generation command writes a new run directory and checks the sampled IDs against the committed list. The experimental detector can resume a run with the same detector fingerprint and input manifest. Run the fresh cohort through both detection and scoring policies only after freezing the variant.

```bash
source scripts/limits.sh
export MPLBACKEND=Agg
work=benchmarks/detector_validation
plain=runs/ijspeert2024_v20261207
variable=runs/ijspeert2024_sines
capped 12 uv run --extra search python "$work/fresh.py" runs/detector_fresh --workers 12
capped 8 uv run --extra search python "$work/detector.py" runs/ijspeert_end_to_end runs/detector_pilot --verify --workers 8
capped 8 uv run --extra search python "$work/detector.py" runs/detector_fresh runs/detector_fresh_local --verify --workers 8
for run in runs/detector_pilot runs/detector_fresh runs/detector_fresh_local; do
  capped 1 uv run --extra search cbps sensitivity replay "$run" --baseline-run "$plain" --variable-run "$variable"
done
capped 1 uv run --extra search python "$work/compare.py" runs/ijspeert_end_to_end runs/detector_pilot "$work/pilot"
capped 1 uv run --extra search python "$work/compare.py" runs/detector_fresh runs/detector_fresh_local "$work/fresh"
capped 1 uv run --extra search python "$work/figure.py"
```

The comparison reads the frozen phase-veto policy from both replays. Trial IDs, centers, durations, depths and placements must pair exactly. An injection with a sham trigger under either detector is excluded from the common attributable denominator. The all-planted rows also retain those trials. The local-rate intervals use the host-weighted dependence bound from the parent calibration. The common-time background for all other targets is the original production catalog in both experiments. The verdict applies to target substitution into that fixed survey background.
