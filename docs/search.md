# Steps 2–3: blind search over the catalog

`cbps search run` sends each selected catalog row to Quicklook's circumbinary search. Quicklook is pinned in `pyproject.toml` (`uv sync --extra search`). Planet ephemerides never enter the search: each run receives only the binary row from `selected_<name>.csv`.

```bash
uv sync --extra search
scripts/run_survey.sh catalog/v20261202/selected_tess_detached.csv runs/tess_v20261202 50
# equivalent to
uv run cbps search run catalog/v20261202/selected_tess_detached.csv --out runs/tess_v20261202 --workers 50
uv run cbps search aggregate runs/tess_v20261202
```

## Per target

1. **Light curves.** For TESS, use SPOC 120-s light curves if any exist, otherwise TESS-SPOC FFI light curves. For Kepler, use long cadence. One product family per target, one file per sector or quarter, so cadences never overlap. Files are cached in `data/lightcurves/<target>/`. Archive matches more than 1″ away are rejected as neighbors. `--segments` restricts sectors or quarters, for example the Kepler Q4–Q8 benchmarks.
2. **Quicklook step 2.** The catalog row seeds `fit_binary`, which refines the period and epoch offset on the observed data and fits both eclipses with the exposure-integrated two-star model. Quicklook saves the original flux, binary model, flattened residuals, quality flags, eclipse mask and an independently flattened, eclipse-masked light curve. Its eclipse diagnostics mark contact-recurrent residuals.
3. **Quicklook step 3.** The single-event detector runs on both reductions. Events are paired across passes. `link_events` tests orbit-linked crossings of either star and records competing period and host assignments.
4. **Results.** Each target writes `archives/<target>_circumbinary.zip` (search JSON, light-curve CSV, figures) and `status/<target>.json`. Failures are recorded with their error and never stop the batch. Re-running a directory skips completed targets unless `--overwrite` is given.

## Resources

The runner follows the shared-server rule in `AGENTS.md`. It uses at most 50 worker processes (`MAX_WORKERS`), and larger requests are capped, as are requests above the job's cgroup CPU quota, CPU affinity, free cores or memory. Workers run single-threaded at niceness 18. Start heavy jobs with `scripts/limits.sh`'s `capped N`, which pins them to the N least-busy CPUs (a hard cap on every process and thread) and caps memory with `systemd-run`. A systemd `CPUQuota` is not used: this server does not delegate the cgroup `cpu` controller to users, so it would be silently ignored. A four-target trial took about 70 s per target.

## Survey tables

`cbps search aggregate <run>` writes:

| File | Contents |
| --- | --- |
| `targets.csv` | Status, data product, sectors, cadences, fitted binary parameters, event and orbit-hypothesis counts, failure reason |
| `events.csv` | One row per event: timing and uncertainties, depth, duration, S/N, ΔBIC, detection pass, masked confirmation, raw and masked depths, binary phase, sector, plus the survey flags below |
| `summary.json` | Run settings, code and Quicklook versions, failure counts by reason, and event counts by flag |

Survey-level flags:

| Column | Meaning |
| --- | --- |
| `repeated_phase` | Another event in the same target falls at the same binary phase (within the event duration) in a different binary cycle. A transiting planet does not recur at a fixed binary phase, but eclipse-model residuals do. |
| `common_time` | Two or more other targets have an event overlapping in time, which suggests a spacecraft or scattered-light systematic. |
| `masked_confirmed` | The event appears in the independent eclipse-masked reduction. |
| `depth_ratio_masked` | Masked-reduction depth divided by residual depth. |
| `clean` | Not `eclipse_overlap`, `recurrent_contact`, `repeated_phase` or `common_time`. This is the input to sensitivity-matched vetting. |
