# IJspeert held-out shortlist calibration

The frozen shortlist retained **3 of 70 attributable planted transits (4.3%)**, including two high-priority events. All three were 8 ppt deep. The prewhitened search recovered the 1- and 2-hour events on TIC 262696097, and the first-pass search recovered the 1-hour event on TIC 448313205. The shorter phase window gained zero planted events and produced zero additional null survivors. This pilot provides no recovery gain to justify changing the production veto. [Paired outcomes](paired.csv)

Of the 70 attributable plants, 57 had no matching raw trigger, four first failed the common-time veto, four overlapped stellar eclipses, and two fell below S/N 12. The eight two-transit trials yielded zero systems with both events shortlisted. One of 71 plants coincided with an unchanged-control trigger. One planned 10-hour clear placement on TIC 339397374 lacked an eligible center. Centroid measurements were available at 69 of the 71 planted centers. [Per-event losses and cadence counts](plants.csv) · [Two-event systems](systems.csv)

Eight targets were attempted and all eight control searches succeeded. The experiment completed 63 planted trials and 16 planet-free trials with zero fit failures. Controls emitted 17 raw triggers across the search passes.
Seed 61211. Across controls, planted trials and nulls, the searches emitted 176 triggers. A trigger can appear in both production passes.

| Policy | Quantity | Successes / denominator | 95% interval |
| --- | --- | ---: | ---: |
| frozen | detected | 13/70 | 0.0%–66.6% |
| frozen | shortlisted | 3/70 | 0.0%–52.4% |
| frozen | high | 2/70 | 0.0%–50.9% |
| frozen | both_shortlisted | 0/8 | 0.0%–48.0% |
| frozen | null_any | 0/16 | 0.0%–48.0% |
| frozen | host_any_null | 0/8 | 0.0%–36.9% |
| shorter | detected | 13/70 | 0.0%–66.6% |
| shorter | shortlisted | 3/70 | 0.0%–52.4% |
| shorter | high | 2/70 | 0.0%–50.9% |
| shorter | both_shortlisted | 0/8 | 0.0%–48.0% |
| shorter | null_any | 0/16 | 0.0%–48.0% |
| shorter | host_any_null | 0/8 | 0.0%–36.9% |

Rates exclude injections coincident with unchanged-control triggers. The denominator includes planted events in failed trial fits. Null rates use completed null searches. Intervals use independent targets and allow dependence among all trials on a star (weighted Hoeffding bounds). The any-null-per-host interval is exact binomial across hosts.

[Trials](trials.csv) · [Plant outcomes](plants.csv) · [Raw triggers](events.csv) · [Recovery by stratum](rates.csv) · [Two-event systems](systems.csv) · [Paired veto comparison](paired.csv) · [Experiment manifest](experiment.json)

No null realization reached the shortlist. With only eight independent stars, the 95% upper confidence limit for the fraction of stars yielding a survivor across their two null realizations is 36.9%. The pilot selected previously fitted light curves and deliberately balanced product and variability groups. These data support a paired comparison on the selected stars. Population completeness, pixel-level rejection and manual-review retention require separate measurements.

The pilot generated the trial archives from a working tree based on the revision in the experiment manifest. The implementation was committed in `cbe7c06`. The recorded replay revision was `b8bfefa`, with Quicklook pinned at `4ba01b97d3f901fd547fa968f6aa21254f90dc81`. The archive manifest lists all 134 local ZIPs, including their fitted light curves and plots. Replaying the original production archives reproduced all 20 published post-funnel dispositions and priorities and all four shortlist ranks across the two passes.

[Sample and method](README.md) · [Catalog rows](sample.csv) · [Archive and plot locations](archives.csv) · [Scoring input digests](replay.json) · [Production regression](regression.csv)
