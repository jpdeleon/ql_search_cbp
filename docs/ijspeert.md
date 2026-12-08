# IJspeert et al. (2024) OBAF eclipsing binaries

A second search sample: TESS OBAF eclipsing binaries from VizieR `J/A+A/691/A242/obaf-eb1`, run on 2026-12-07/08 with the same search and the same frozen criteria as the [main survey](results.md).

```bash
uv run cbps catalog ijspeert --config config/selection_ijspeert_detached.yaml \
    --out catalog/ijspeert2024_v20261207 \
    --surveyed catalog/v20261202/selected_tess_detached.csv
```

## Sample

A period is adopted only when at least two TESS datasets agree within 0.1% **and** it can be refined over at least 180 d between their eclipse times with an unambiguous cycle count. Single-sector periods caused the false shortlist of the main survey.

| Cut | Stars |
| --- | --- |
| Catalog | 69,057 |
| Two or more datasets agree on the period | 21,754 |
| Period refined over a baseline of 180 d or more | 11,434 |
| Not sine-like, no wide eclipses | 11,237 |
| 1–50 d | 9,664 |
| Tmag ≤ 11 | 2,605 |
| Not multiply eclipsing or contact candidates | 2,597 |
| Not in the main survey | 2,418 |

Of the 2,418, **408 have no SPOC or TESS-SPOC light curve**. 2,010 were searched: 1,900 succeeded and 110 failed (98 without a resolved eclipse in the fit, 10 where the FITS file belongs to another TIC, 2 without convergence). Stars fainter than Tmag 11 (up to 13) are not yet searched.

## Candidates

5,584 events; 15 pass the frozen criteria; vetting rejects 14 (planet-host period 1, centroid 5, strictly periodic 7, absent from the raw aperture 1).

**One event remains, and it is weak: TIC 6997783 #1** (3.5 ppt, 1.6 h, S/N 12.5, BJD 2461061.482). It is a single dip in a short, noisy TESS-SPOC segment labelled s1751, 1.5 d before the data end. The same binary phase is flat in 7 other orbits.

Three events of the first automatic shortlist were false on inspection and led to two new [vetting rules](vetting.md): a blended second binary (TIC 317863971), the target's own eclipses with a mis-fitted model (TIC 89614511) and a dip made by the light-curve correction (TIC 288525633). The thresholds of those rules were chosen on these runs, and their effect on real transits has not been measured with injections.

## Stellar variability

The search does not model variability between eclipses. In 623 of 1,880 targets (33%) the scatter after the 3-day detrending is more than 5 times the point-to-point noise (`variability_ratio`).

A prototype that removes up to 10 sinusoids per sector (binary harmonics plus the strongest periodogram peaks, 2 h to 6 d, fitted outside eclipses) before the search was compared with the current search on the same injected transits (1, 2, 4, 8 ppt; 4 and 10 h; one window clear of eclipses and one on a contact):

| | 40 variable targets (ratio > 5) | 9 quiet targets (ratio < 1.5) |
| --- | --- | --- |
| Median scatter, now → sines removed | 7.88 → 1.18 ppt | 0.95 → 0.70 ppt |
| Injections recovered, now | 0 of 624 | 35 of 144 (24%) |
| Injections recovered, sines removed | 85 of 624 (14%) | 31 of 144 (22%) |
| Passing events in the unmodified data, now / sines | 0 / 1 | 0 / 0 |

- On variable targets the current search recovered none of the injections, so **its non-detection says nothing about that third of the sample**.
- Recovery with sines removed rises with depth: 1% at 1 ppt, 8% at 2 ppt, 18% at 4 ppt, 28% at 8 ppt.
- On quiet targets the removal gave no gain and possibly a small loss (95% interval −7.6 to +1.4 points), so it should be applied to variable targets only.

Not yet measured: the false-alarm rate on planet-free simulations with sine removal, and how the vetting rules (in particular the raw-aperture rule) treat injected transits on variable stars. The prototype is not part of the pipeline.

## Sensitivity

No injection or null run has been done for this sample beyond the comparison above. The criteria are those frozen on the main survey.
