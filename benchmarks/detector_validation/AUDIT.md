# Where the pilot lost planted transits

The unchanged control matches one of the 71 plants. Across the other 70, 13 produced a matching trigger, eight had no finite in-window cadence in either archived search channel, one had no testable grid box, 47 had a peak below seven, and one selected peak failed the local systematics comparison. Three reached the production shortlist. Among the 61 plants with a testable grid location or a raw detection, raw recovery was 13/61 and final recovery was 3/61. The end-to-end denominators remain 13/70 and 3/70. [Per-plant losses](losses.csv) · [Original outcomes](../shortlist_injections/plants.csv)

The audit runs the blind detector on complete source chunks with the frozen red-noise guard. Truth is used afterward to read the scores within half the planted duration. A searchable box requires the pinned coverage rule and a measurable duration-specific noise scale. The channel table distinguishes finite cadences, supported grid locations, peak selection, refinement, local BIC and final event emission. For the 2-hour TIC 317050129 miss, the masked grid reached 9.71 and the refined center lay 0.46 h from truth. Its systematics ΔBIC was −149.14, below the detector's minimum of 10. [Channel measurements](channels.csv)

Signal transfer is measured by fitting an exposure-integrated trapezoid plus a linear baseline to the difference between planted and unchanged flux on common cadences. The neighborhood extends 2.5 planted durations to each side. Across the 47 subthreshold plants, the median of the best available retained depth fraction was 1.002. Across all 129 measurable channel/pass windows for misses, the median was 0.993. The table also reports transfer in input flux, normalized flux, and after binary subtraction. Differences in pass selection or inadequate common coverage leave the corresponding measurements empty. At matched centers and durations, the median trial-to-null noise ratio was 0.76 across 199 finite comparisons of missed-signal channels; repeated channels and null draws share stars. These surrogates can be noisier than the real data. [Signal transfer and matched null noise](channels.csv)

## Veto exceptions

TIC 448313205's 15.79-S/N trigger coincided with three other stars' events in sector 38. The planted target fell on camera 2 and the other stars on cameras 3 and 4. The observed signatures ranged from large eclipse-like target dips to a residual brightening at the planted center. A shared single-camera artifact has little support in these data; temporal coincidence alone cannot exclude a spacecraft-wide disturbance. Clearing only this event's common-time flag led to rejection by the existing centroid measurement at 4.5 sigma. The flux injections retain the observed centroids, so this test measures the pipeline decision and cannot identify a physical off-target source. [Simultaneous light curves](coincidences.png) · [Coincident light-curve measurements](coincidences.csv) · [Full veto replay](veto_exceptions.csv)

TIC 262696097's 14.33-S/N eclipse-overlap trigger had a residual depth of 3.68 ppt. The same epoch in the unchanged control measured 0.34 ppt. Ten other sampled cycles in the planted trial ranged from −0.30 to +0.23 ppt, with a median of −0.03 ppt. Clearing only this event's overlap flag exposed the common-time veto. Neither single exception recovered a finalist. [Residuals at matched binary phases](same_phase.png) · [Same-phase windows](same_phase.csv) · [Full veto replay](veto_exceptions.csv)

## Reproduce

From the repository root with the cached pilot and production surveys:

```bash
source scripts/limits.sh
capped 1 uv run --extra search python benchmarks/detector_validation/loss_audit.py runs/ijspeert_end_to_end benchmarks/detector_validation
capped 1 uv run --extra search python benchmarks/detector_validation/veto.py runs/ijspeert_end_to_end benchmarks/detector_validation
capped 1 uv run --extra search python benchmarks/detector_validation/veto_figure.py runs/ijspeert_end_to_end benchmarks/detector_validation
```
