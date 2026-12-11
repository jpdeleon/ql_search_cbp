# TESS circumbinary benchmark

This is a blind Quicklook CLI search of the 26 hosts in the [coverage audit](../../catalog/exoplanet_eu_tess_coverage.csv) with a documented eclipsing binary and a supported TESS light curve. The selection includes timing and radial-velocity discoveries. KIC 3853259 had only QLP among the audited products. Eight more hosts lacked verified stellar eclipses, and five had field coverage only.

## Measured results

[Trace the nine covered windows through detection and the S/N cut](window_audit.md).

[Browse all 166 PNGs by target](figures/README.md). There are 152 baseline plots and 14 diagnostic plots. A successful fit has a light-curve and folded-eclipse plot even when it yields zero triggers. A failed fit produces no archive or PNG.

Quicklook completed 21 of 26 baseline fits and produced 110 raw triggers. Among the two hosts with independent TESS timing references, it recovered **2 of 9 covered planetary transit windows (22.2%)**. Both matched events are on TOI-1338 b. This small positive-control sample does not measure population completeness.

| System | Published windows | Covered | Recovered | Details |
| --- | ---: | ---: | ---: | --- |
| TOI-1338 b | 9 | 7 | 2 | Sectors 10 and 65, at S/N 9.24 and 8.32. Sectors 3 and 62 had no usable cadences at the reference times. Both matches fall below the survey's frozen S/N minimum of 12. |
| TIC 172900988 b | 2 | 2 | 0 | Both sector-21 windows had data (19 and 13 in-window cadences). Neither produced a trigger. Their descriptive residual depths were 6.64 and 1.62 ppt. |

The median absolute period correction over successful baseline fits was **0.68 ppm** and the largest was **4.50 ppm**. These fits start at the published period. The median absolute eccentricity difference relative to the independent catalog column was **0.079**, and 10 of the 21 fits differed by more than 0.1. A precise period match alone is insufficient evidence that the binary subtraction is physically accurate.

DP Leo, Kepler-38, Kepler-413, and Kepler-64 failed the resolved-eclipse check. KIC 9028474 had no data in an expected eclipse window in the selected light curves. The 17.996-day published Kepler ephemeris yielded a successful fit for KIC 7177553, with 22 measured eclipse times.

### Published-geometry diagnostic retries

[Compare measured eclipse timing and subtraction residuals](eclipse_audit.md).

Five targets were re-run on identical photometry with [additional published stellar parameters](diagnostic_priors.csv). These are separate diagnostic runs. Kepler-38, Kepler-413, and Kepler-64 still failed the resolved-eclipse check. The two fitted outliers illustrate the sensitivity of the model to its starting geometry.

| Host | Catalog eccentricity | Baseline fit | Geometry-seeded fit | Baseline → diagnostic triggers |
| --- | ---: | ---: | ---: | ---: |
| BEBOP-3 | 0.063 | 0.531 | 0.065 | 18 → 10 |
| Kepler-1661 | 0.112 | 0.916 | 0.129 | 0 → 0 |

The diagnostic fits use literature geometry as input, so their closer agreement does not constitute an independent measurement. See [diagnostic results](diagnostic_results.csv) and [diagnostic triggers](diagnostic_events.csv). To reproduce a retry, pass its TIC with `--priors benchmarks/tess_circumbinary/diagnostic_priors.csv --out runs/exoplanet_eu_tess/diagnostic/archives` to the runner and save its log under `runs/exoplanet_eu_tess/diagnostic/logs/<tic>.log`. Run `score.py --diagnostic` to regenerate the tables.

## Inputs and scoring

[Follow reference windows through the production shortlist and compare synthetic controls](shortlist_audit.md).

- [Binary priors](binary_priors.csv) gives the published binary period in days, reference primary epoch in BJD, and the source of each row. The Kepler binaries use the Kirk catalog, including the 17.996-day eclipsing pair in the multiple system KIC 7177553. Four systems use the Prša TESS catalog. The remaining systems use individual published ephemerides. Available geometry from the archived EB catalog accompanies those rows. Quicklook receives only binary information.
- [Observations](observations.csv) identifies the exact 225 FITS products at MAST. Each TIC and sector has one light curve, using 120-second SPOC where available and TESS-SPOC elsewhere. Sector 21 of TIC 172900988 uses TESS-SPOC. The runner verifies TIC and sector against the FITS header. The CLI uses PDCSAP and its default quality mask.
- [Observed planet transits](observed_transits.csv) gives independently published centers for two systems. Planet timing enters only after detection. The nine TOI-1338 b windows come from Wang & Liu (2024), Table 1. The two sector-21 crossings of TIC 172900988 b come from Kostov et al. (2021). The latter centers were reported to 0.01 day, so their matching tolerance includes 0.005 day for rounding. Future transit predictions and Kepler-era observations are excluded from TESS recovery.
- [Per-window results](window_results.csv) use the repository's standard coverage and matching rules. Coverage requires at least three cadences on each side of the center within 0.15 day. A recovery requires a blind trigger within half the larger of the observed and detected durations, plus timing uncertainty and 0.05 day. The descriptive residual depth is the median of the two adjacent half-to-one-and-a-half-duration shoulders combined minus the in-window median, in ppt. This is a post-search measurement at a known time.
- [Per-host results](results.csv) include fit failures, the period correction, the fitted primary epoch's phase offset against the published ephemeris, geometry, timing counts, and numbers of triggers and orbit hypotheses. Empty recovery fields indicate no score. [Events](events.csv) are raw detections, before survey vetting. Positive counts do not establish planets.
- [Binary eccentricity reference](binary_geometry_reference.csv) is the binary eccentricity column of Philippe Thébault's exoplanet.eu table. Zero is the catalog value and can represent an assumed circular orbit. Quicklook refines the supplied period within a narrow range, so agreement measures consistency with the published ephemeris. The eccentricity comparison checks a separate aspect of the model.

## Reproduce

Use the pinned Quicklook revision `4ba01b97d3f901fd547fa968f6aa21254f90dc81`. From the repository root:

```bash
uv sync --extra search
source scripts/limits.sh
capped 3 uv run --no-sync python benchmarks/tess_circumbinary/fetch.py
mkdir -p runs/exoplanet_eu_tess/logs
export MPLBACKEND=Agg
cut -d, -f4 benchmarks/tess_circumbinary/binary_priors.csv | tail -n +2 |
  MEMORY_PER_CPU_GB=4 capped 8 xargs -P8 -n1 bash -c '
    uv run --no-sync python benchmarks/tess_circumbinary/run_target.py "$1" \
      > "runs/exoplanet_eu_tess/logs/$1.log" 2>&1' benchmark
capped 1 uv run --no-sync python benchmarks/tess_circumbinary/score.py
```

Use a fresh output directory for a new run. Per-target ZIP archives with the complete search JSON, reduced light curves and figures are written to `runs/exoplanet_eu_tess/archives/`. The expected scientific fit failures give xargs a nonzero status. Inspect the target logs before scoring.

[Source list](https://exoplanet.eu/planets_binary_circum/) · [Kirk binary catalog](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/151/68) · [TESS EB catalog](https://stdatu.stsci.edu/hlsp/tess-ebs) · [TIC 172900988 discovery paper](https://doi.org/10.3847/1538-3881/ac223a)
