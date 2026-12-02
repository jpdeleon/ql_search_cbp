# Step 1: versioned EB target table

`cbps catalog` builds one merged table of cataloged eclipsing binaries, then applies versioned selection cuts to produce Quicklook `--eb-catalog` inputs.

```bash
uv run cbps catalog fetch                      # download inputs into data/raw (cached, checksummed)
uv run cbps catalog build --version v20261202  # merge into catalog/v20261202/eb_catalog.csv.gz
uv run cbps catalog select catalog/v20261202 \
    --config config/selection_tess_detached.yaml \
    --config config/selection_kepler_detached.yaml
uv run python scripts/summarize_snapshot.py catalog/v20261202
```

Raw downloads stay out of git. Each snapshot directory is committed and holds:

| File | Contents |
| --- | --- |
| `eb_catalog.csv.gz` | All merged rows, with provenance and flag columns |
| `snapshot.json` | Build time, code revision, row counts, provenance and flag tallies, and the source manifest (URL, retrieval time, SHA-256, rows) |
| `selected_<name>.csv` | Rows passing a selection, in Quicklook `--eb-catalog` format |
| `cutflow_<name>.json` | Rows remaining after each cut, with the exact config text |

## Inputs

| Source | Use |
| --- | --- |
| Prša et al. 2022 (MAST HLSP `tess-ebs` v1.0) | Base TESS rows: TIC, position, Tmag, morphology, period, BTJD epoch, eclipse depths, widths and positions, sectors |
| Kirk et al. 2016 (`J/AJ/151/68/catalog`) | Base Kepler rows: KIC, position, Kp, morphology, period, BJD−2400000 epoch, cadence availability |
| Graczyk et al. 2019 (`J/ApJ/872/85/sample`) | e, ω (radians in source), i, r₁+r₂, r₂/r₁, q, V-band light ratio, with uncertainties. Matched by position (15″) |
| Justesen & Albrecht 2021 (`J/ApJ/912/123`, tables 2–3) | ecosw, esinw, i, k, a/R₁, TESS-band light ratio, secondary phase. Matched by TIC |
| DEBCat (`V/152/debcat`) | Mass ratio from log masses. Matched by position |
| IJspeert et al. 2024 (`J/A+A/691/A242/obaf-eb1`) | Independent period cross-check only |
| Shi et al. 2022 | EA-type membership flag |
| Zasche et al. 2022 | Multiply eclipsing flag |
| Ding et al. 2024; Pesta & Pejcha 2023 | Contact-binary candidate flags (Pesta: contact probability ≥ 0.5) |

The VizieR release of IJspeert et al. 2024 contains only per-year SPOC/QLP periods, epochs and ECLIPSR scores. It has no eccentricities or scaled separations, so it cannot initialize the eccentric model as the survey plan assumed.

## Rules

- **Time system.** Every epoch is stored as full BJD in TDB (`time_system = BJD_TDB`). TESS epochs add 2457000 and Kepler epochs add 2400000.
- **Provenance.** `<parameter>_source` names the catalog that supplied each value. Missing values stay empty, with no default filled in.
- **Priority.** For shared parameters: base catalog > Graczyk > Justesen > DEBCat. Literature values are adopted only when the periods agree within 0.1%. Disagreements are listed in `flags_period_conflict`.
- **Conventions.** Justesen `ecosw`/`esinw` are kept as published alongside the derived `eccentricity` and `omega_deg`. Quicklook uses these only as starting values for its two-star fit.
- **Secondary phase.** Computed as `(sec_pos − prim_pos) mod 1` from the Prša two-Gaussian model, falling back to the polyfit model. Values within 0.02 of the primary are discarded.
- **Duplicates.** One row per TIC/KIC. Extra Prša signals are counted in `n_catalog_signals`. Kepler and TESS rows within 4″ with consistent periods are cross-linked through `cross_mission_target`, `tic` and `kic`.
- **Suspect epochs.** `epoch_suspect` marks Prša rows whose polyfit primary is more than 0.02 in phase from zero, and Kepler epochs outside the mission baseline.
- **Period cross-check.** `period_check_ijspeert2024` is `match`, `half`, `double` or `conflict`. IJspeert may list half the orbital period for similar eclipses, so `half` is expected.

## Snapshot v20261202

| Selection | Input rows | Selected |
| --- | ---: | ---: |
| `tess_detached` (discovery sample) | 4578 TESS | 1541 |
| `kepler_detached` (benchmarks, injections) | 2863 Kepler | 1015 |

Kepler-34 (KIC 8572936), Kepler-35 (KIC 9837578) and TOI-1338 (TIC 260128333) are in the catalog. All 2556 selected rows parse with Quicklook's `catalog_row` (`scripts/check_quicklook_rows.py`).
