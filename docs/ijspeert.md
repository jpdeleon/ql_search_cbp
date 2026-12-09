# IJspeert et al. (2024) OBAF eclipsing binaries

A second search sample: TESS OBAF eclipsing binaries from VizieR `J/A+A/691/A242/obaf-eb1`, run on 2026-12-07 to 09 with the same search and the same frozen criteria as the [main survey](results.md).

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

**One event remains from this first pass, and it is weak: TIC 6997783 #1** (3.5 ppt, 1.6 h, S/N 12.5, BJD 2461061.482). It is a single dip in a short, noisy TESS-SPOC segment labelled s1751, 1.5 d before the data end. The same binary phase is flat in 7 other orbits.

Three events of the first automatic shortlist were false on inspection and led to two new [vetting rules](vetting.md): a blended second binary (TIC 317863971), the target's own eclipses with a mis-fitted model (TIC 89614511) and a dip made by the light-curve correction (TIC 288525633). The thresholds of those rules were chosen on these runs, and their effect on real transits has not been measured with injections.

## Stellar variability

The first pass does not model variability between eclipses. In 631 of 1,900 searched targets the scatter after the 3-day detrending is more than 5 times the point-to-point noise (`variability_ratio`). Injections on such targets were never recovered (0 of 624 on 40 targets), so they were searched again with sinusoids removed:

```bash
uv run cbps search variable runs/ijspeert2024_v20261207 \
    --catalog catalog/ijspeert2024_v20261207/selected_ijspeert_detached.csv \
    --out runs/ijspeert2024_sines/variable.csv
uv run cbps sensitivity inject runs/ijspeert2024_sines/variable.csv \
    --out runs/ijspeert2024_sines_inject --size 100 --prewhiten
uv run cbps search run runs/ijspeert2024_sines/variable.csv \
    --out runs/ijspeert2024_sines --prewhiten
```

`--prewhiten` removes up to 10 sinusoids per sector (binary harmonics plus the strongest periodogram peaks, 2 h to 6 d, fitted outside eclipses) from the flux and, with a separate fit, from the raw aperture flux, then searches again. On quiet targets it gains nothing (35 → 31 of 144 injections on 9 targets), so use it only on variable ones.

### False alarms and recovery

100 variable targets drawn at random (98 succeeded), frozen criteria:

| | |
| --- | --- |
| Passing events in 392 planet-free simulations | 0 (< 0.8% per target, 95%) |
| Injections recovered, clear of eclipses / on a contact | 12.6% / 1.9% |
| Recovery at 1, 2, 4, 8 ppt | 0 / 2 / 8 / 19% |
| Recovered injections the raw-aperture rule would reject | 5 of 111 |

The other vetting rules were not tested on injections. **Sensitivity on variable targets stays low**, so a non-detection there rules out little.

### Second-pass candidates

628 of 631 searches succeeded. 2,954 events; 5 pass the criteria; vetting rejects 2 for centroid shifts; 3 are shortlisted.

- **TIC 391461666 #1 and #2** (Tmag 8.5, binary period 3.08 d): two V-shaped dips of about 1.5 h and 4–5 ppt, at BJD 2459786.453 (sector 54) and 2459434.648 (sector 41). Both are in the raw aperture (4.5 ppt) and in both reductions, with centroid shifts of 1.0 and 1.5 sigma. Sectors 41 and 54 hold no other such dip, and no period of 351.8 d / n below the stability limit (9.2 d) fits the data. **Unconfirmed**: the shape suggests a grazing crossing, the size of the transiting body is not constrained, and a long-period stellar companion or a blended binary is not excluded. Sector 14 is too noisy to help.
- **TIC 230128667 #3**: rejected by eye. It is leftover pulsation, with oscillations as large as the dip throughout the window.

### A weakness of the repeated-phase veto

The first pass also detected both TIC 391461666 dips (S/N 17.8 and 14.3) and rejected them as repeating at a fixed binary phase. The matching event was a 21 h noise feature in sector 14: the veto takes the **longer** of two durations as the phase window, here about 0.29 of the orbit on each side. Using the shorter duration instead would pass 3 more events in this first pass, 3 in the second pass and 6 in the main survey. The rule has not been changed; those events are not vetted.

## Sensitivity

There is no injection or null run for the first pass of this sample. Its criteria are those frozen on the main survey.
