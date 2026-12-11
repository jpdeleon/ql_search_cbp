# Run results

Each local run under `runs/` has a `RESULTS.md` with its supporting files. Counts below apply to the individual run. Repeat fits, sector runs and diagnostics can share targets.

| Run under `runs/` | Recorded outcome |
| --- | --- |
| [`detector_pilot`](../benchmarks/detector_validation/RESULTS.md) | 8/8 fitted pilot hosts, 138 raw triggers with local noise, 3/70 attributable plants shortlisted and 0/16 nulls. |
| [`detector_fresh`](../benchmarks/detector_validation/fresh/comparison.csv) | Independent baseline, 16/20 fitted controls, 103 raw triggers, 8/143 attributable plants shortlisted and 0/32 nulls. |
| [`detector_fresh_local`](../benchmarks/detector_validation/RESULTS.md) | Same independent cohort, 16/20 fitted controls, 107 raw triggers, 7/143 plants shortlisted and 0/32 nulls. |
| [`ijspeert_end_to_end`](../benchmarks/shortlist_injections/RESULTS.md) | 8/8 controls fitted. 176 raw triggers across 87 control, planted and null trials (both passes). 3/70 attributable plants shortlisted, 2 high priority, 0/16 null realizations shortlisted. The shorter phase window changed neither outcome. |
| `exoplanet_eu_tess` | 21/26 binary fits succeeded. 110 raw triggers. 2/9 covered reference windows recovered. |
| `exoplanet_eu_tess/diagnostic` | 2/5 binary fits succeeded. 10 raw triggers. |
| `ijspeert2024_sine_test` | 768 paired trials. 35 recovered at baseline and 116 with prewhitening. |
| `ijspeert2024_sines` | 628/631 targets searched. 2954 raw events. Two unconfirmed events on TIC 391461666 survived manual review. |
| `ijspeert2024_sines_inject` | 98/100 target records succeeded. 1544 injection trials. 424 new recoveries before survey criteria. At frozen criteria, clear and contact injection recovery was 12.6% and 1.9%, with zero passing events in 392 null curves. |
| `ijspeert2024_v20261207` | 1900/2010 targets searched. 5584 raw events. One weak candidate on TIC 6997783 survived vetting. |
| `inject_v20261202` | 44/50 target records succeeded. 696 injection trials. At S/N ≥ 12 and ΔBIC ≥ 40, 10.8% of 668 scored trials recovered and 13 passing events across 176 null curves. |
| `inject_v20261202_edge05` | 44/50 target records succeeded. 696 injection trials. At S/N ≥ 12 and ΔBIC ≥ 40, 9.9% of 680 scored trials recovered and 20 passing events across 176 null curves. |
| `inject_v20261202_v3` | 44/50 target records succeeded. 696 injection trials. At S/N ≥ 12 and ΔBIC ≥ 40, 10.3% of 680 scored trials recovered and 0 passing events across 176 null curves. |
| `inject_v20261202_v4` | 44/50 target records succeeded. 696 injection trials. At S/N ≥ 12 and ΔBIC ≥ 40, 10.3% of 680 scored trials recovered and 0 passing events across 176 null curves. |
| `inject_young_spoc` | 39/41 target records succeeded. 544 injection trials. At S/N ≥ 12 and ΔBIC ≥ 40, 4.1% of 532 scored trials recovered and 0 passing events across 156 null curves. |
| `inject_young_spoc_slow` | 11/12 target records succeeded. 152 injection trials. At S/N ≥ 12 and ΔBIC ≥ 40, 0.0% of 144 scored trials recovered and 0 passing events across 44 null curves. |
| `inject_young_spoc_slowest` | 0/4 target records succeeded. 0 injection trials. |
| `inject_young_tglc` | 17/21 target records succeeded. 260 injection trials. At S/N ≥ 12 and ΔBIC ≥ 40, 0.0% of 260 scored trials recovered and 0 passing events across 68 null curves. |
| `known_v20261202` | Covered transit windows recovered: Kepler-34 3/3, Kepler-35 2/4, TOI-1338 2/7. |
| `known_v20261202_edge05` | Covered transit windows recovered: Kepler-34 3/3, Kepler-35 2/4, TOI-1338 2/7. |
| `known_v20261202_v3` | Covered transit windows recovered: Kepler-34 3/3, Kepler-35 2/4, TOI-1338 2/7. |
| `tess_v20261202` | 28/1541 targets searched. 291 raw events. MAST rate limiting caused 1,510 failures. The survey result uses the v3 run. |
| `tess_v20261202_v3` | 1344/1541 targets searched. 10538 raw events. Zero new planet candidates after vetting. |
| `trial` | 3/4 targets searched. 2 raw events. |
| `young_perren2023` | 56/176 targets searched. 165 raw events. Across the young-sample runs, zero events passed the frozen criteria. |
| `young_perren2023_fits_tic` | 1/2 targets searched. 0 raw events. |
| `young_perren2023_fits_tic_tls_x1` | TIC 385165656 — failed (No resolved binary eclipse in the fitted model). |
| `young_perren2023_fits_tic_tls_x2` | TIC 385165656 — failed (No resolved binary eclipse in the fitted model). |
| `young_perren2023_persector` | 7/7 target-sector fits succeeded across 6 sector runs. |
| `young_perren2023_persector/s100` | 1/1 targets searched. 0 raw events. |
| `young_perren2023_persector/s102` | 1/1 targets searched. 0 raw events. |
| `young_perren2023_persector/s103` | 1/1 targets searched. 0 raw events. |
| `young_perren2023_persector/s11` | 2/2 targets searched. 0 raw events. |
| `young_perren2023_persector/s65` | 1/1 targets searched. 2 raw events. |
| `young_perren2023_persector/s99` | 1/1 targets searched. 0 raw events. |
| `young_perren2023_tglc` | 21/85 targets searched. 0 raw events. |
| `young_perren2023_tglc_tls_x1` | 0/53 targets searched. 0 raw events. |
| `young_perren2023_tglc_tls_x2` | 1/53 targets searched. 0 raw events. |
| `young_perren2023_tls_x1` | 0/27 targets searched. 0 raw events. |
| `young_perren2023_tls_x2` | 1/27 targets searched. 0 raw events. |
