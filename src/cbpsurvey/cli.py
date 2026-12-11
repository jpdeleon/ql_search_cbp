"""Command-line entry point: ``cbps <stage> <action>``."""

from __future__ import annotations

import argparse
import logging
import sys
from datetime import date
from pathlib import Path

from .search.edges import EDGE_CUTOFF_DAYS

EDGE_HELP = "Days at each segment edge excluded from the search"
PREWHITEN_HELP = "Remove sinusoids before searching (for strongly variable targets)"

log = logging.getLogger("cbpsurvey")


def _catalog_parser(sub: argparse._SubParsersAction) -> None:
    catalog = sub.add_parser("catalog", help="Step 1: build the versioned EB target table")
    actions = catalog.add_subparsers(dest="action", required=True)

    fetch = actions.add_parser("fetch", help="Download input catalogs into a raw cache")
    fetch.add_argument("--raw", type=Path, default=Path("data/raw"))
    fetch.add_argument("--refresh", action="store_true", help="Ignore cached downloads")

    build = actions.add_parser("build", help="Merge cached catalogs into a snapshot")
    build.add_argument("--raw", type=Path, default=Path("data/raw"))
    build.add_argument("--out", type=Path, default=Path("catalog"))
    build.add_argument("--version", default=date.today().strftime("v%Y%m%d"))

    select = actions.add_parser("select", help="Apply selection cuts to a snapshot")
    select.add_argument("snapshot", type=Path, help="Snapshot directory, e.g. catalog/v20261202")
    select.add_argument("--config", type=Path, action="append", required=True)

    young = actions.add_parser("young", help="EB-like members of young clusters from a TLS gallery")
    young.add_argument("gallery", type=Path, help="Quicklook TLS gallery, e.g. .../Perren2023")
    young.add_argument("--ucc", type=Path, required=True, help="UCC_cat.csv (cluster ages)")
    young.add_argument("--members", type=Path, required=True, help="UCC_members.parquet")
    young.add_argument("--eb-catalog", type=Path, required=True, help="eb_catalog.csv.gz")
    young.add_argument("--out", type=Path, required=True)
    young.add_argument("--max-age-myr", type=float, default=500.0)
    young.add_argument("--workers", type=int, default=4)

    obaf = actions.add_parser("ijspeert", help="TESS OBAF EBs of IJspeert et al. (2024)")
    obaf.add_argument("--raw", type=Path, default=Path("data/raw"))
    obaf.add_argument("--config", type=Path, required=True, help="Selection YAML")
    obaf.add_argument("--out", type=Path, required=True, help="Output catalog directory")
    obaf.add_argument(
        "--surveyed",
        type=Path,
        action="append",
        default=[],
        help="Selected catalog already searched (repeat); its TICs are skipped",
    )


def _run_catalog(args: argparse.Namespace) -> None:
    from .catalog import fetch, release

    if args.action == "fetch":
        manifest = fetch.fetch_all(args.raw, refresh=args.refresh)
        for name, entry in manifest.items():
            log.info("%-20s %7d rows  sha256=%s", name, entry["rows"], entry["sha256"][:12])
    elif args.action == "build":
        path = release.write_snapshot(args.raw, args.out, args.version)
        log.info("Wrote %s", path)
    elif args.action == "select":
        for config in args.config:
            log.info("Wrote %s", release.write_selection(args.snapshot, config))
    elif args.action == "young":
        from .catalog.young import write_young_selection

        path = write_young_selection(
            args.gallery,
            args.ucc,
            args.members,
            args.eb_catalog,
            args.out,
            args.max_age_myr,
            workers=min(args.workers, 8),
        )
        log.info("Wrote %s", path)
    elif args.action == "ijspeert":
        log.info("Wrote %s", _write_ijspeert(args))


def _write_ijspeert(args: argparse.Namespace) -> Path:
    import json

    from .catalog import fetch, ijspeert, normalize, sources

    names = ("ijspeert2024", "zasche2022_double", "zasche2022_quad", "ding2024")
    tables = fetch.load_tables(args.raw, [s for s in sources.SOURCES if s.name in names])
    manifest = json.loads((args.raw / "manifest.json").read_text())
    multiple = normalize.tic_set(tables["zasche2022_double"]) | normalize.tic_set(
        tables["zasche2022_quad"]
    )
    return ijspeert.write_selection(
        tables["ijspeert2024"],
        args.config,
        args.out,
        multiple=multiple,
        contact=normalize.tic_set(tables["ding2024"]),
        surveyed_catalogs=args.surveyed,
        sources={name: manifest.get(name) for name in names},
    )


def _search_parser(sub: argparse._SubParsersAction) -> None:
    search = sub.add_parser("search", help="Steps 2-3: run and aggregate Quicklook searches")
    actions = search.add_subparsers(dest="action", required=True)

    run = actions.add_parser("run", help="Search every pending target in a selection")
    run.add_argument("catalog", type=Path, help="selected_<name>.csv from `cbps catalog select`")
    run.add_argument("--out", type=Path, required=True, help="Run directory, e.g. runs/tess_v1")
    run.add_argument("--cache", type=Path, default=Path("data/lightcurves"))
    run.add_argument("--workers", type=int, default=1, help="Processes (capped at 50)")
    run.add_argument("--limit", type=int, help="Search at most this many pending targets")
    run.add_argument("--target", action="append", help="Search only these targets")
    run.add_argument("--segments", type=int, nargs="+", help="Restrict sectors or quarters")
    run.add_argument("--quality-bitmask", default="default")
    run.add_argument("--overwrite", action="store_true", help="Re-run completed targets")
    run.add_argument("--retry-failed", action="store_true", help="Re-run failed targets")
    run.add_argument("--prewhiten", action="store_true", help=PREWHITEN_HELP)
    run.add_argument("--edge-cutoff", type=float, default=EDGE_CUTOFF_DAYS, help=EDGE_HELP)
    run.add_argument(
        "--time-limit-min", type=float, help="Record a target as failed after this many minutes"
    )

    fetch = actions.add_parser("fetch", help="Download light curves before searching")
    fetch.add_argument("catalog", type=Path)
    fetch.add_argument("--cache", type=Path, default=Path("data/lightcurves"))
    fetch.add_argument("--threads", type=int, default=4, help="Archive threads (max 4)")

    stage = actions.add_parser(
        "stage-gallery", help="Stage TGLC light curves from a Quicklook TLS gallery (no archive)"
    )
    stage.add_argument("catalog", type=Path, help="Selection whose targets to stage")
    stage.add_argument("--gallery", type=Path, required=True, help="Gallery root directory")
    stage.add_argument("--summary", type=Path, required=True, help="gallery_tls_summary.csv.gz")
    stage.add_argument("--cache", type=Path, required=True, help="Separate cache directory")
    stage.add_argument("--target", action="append", help="Stage only these targets")

    variable = actions.add_parser("variable", help="Select the strongly variable targets of a run")
    variable.add_argument("run_dir", type=Path)
    variable.add_argument("--catalog", type=Path, required=True, help="Selection that was searched")
    variable.add_argument("--out", type=Path, required=True, help="Output selection CSV")

    agg = actions.add_parser("aggregate", help="Collect events from a run directory")
    agg.add_argument("run_dir", type=Path)


def minutes_to_seconds(minutes: float | None) -> float | None:
    if minutes is None:
        return None
    if minutes <= 0:
        raise ValueError("time limit must be positive")
    return 60.0 * minutes


def _run_search(args: argparse.Namespace) -> None:
    from .search import aggregate, runner

    if args.action == "run":
        config = runner.RunConfig(
            catalog=args.catalog,
            out_dir=args.out,
            cache_dir=args.cache,
            quality_bitmask=args.quality_bitmask,
            segments=tuple(args.segments) if args.segments else None,
            overwrite=args.overwrite,
            edge_cutoff_days=args.edge_cutoff,
            time_limit_s=minutes_to_seconds(args.time_limit_min),
            prewhiten=args.prewhiten,
        )
        records = runner.run_batch(config, args.workers, args.limit, args.target, args.retry_failed)
        failed = sum(r["status"] != "ok" for r in records)
        log.info("Searched %d targets, %d failed", len(records), failed)
    elif args.action == "fetch":
        import json

        import pandas as pd

        from .search.lightcurves import prefetch

        rows = pd.read_csv(args.catalog, usecols=["target", "mission"], dtype={"target": str})
        records = prefetch(
            list(zip(rows.target, rows.mission, strict=True)), args.cache, args.threads
        )
        log_path = Path(args.cache) / f"fetch_{Path(args.catalog).stem}.json"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(json.dumps(records, indent=1))
        failed = sum(r["status"] != "ok" for r in records)
        log.info("Fetched %d targets, %d failed; log %s", len(records), failed, log_path)
    elif args.action == "stage-gallery":
        import json

        import pandas as pd

        from .search import gallery

        rows = pd.read_csv(args.catalog, usecols=["target"], dtype={"target": str})
        targets = args.target or rows.target.tolist()
        summary = pd.read_csv(args.summary, dtype={"ticid": str}, low_memory=False)
        records = gallery.stage(targets, summary, args.gallery, args.cache)
        log_path = Path(args.cache) / f"stage_{Path(args.catalog).stem}.json"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(json.dumps(records, indent=1))
        failed = sum(r["status"] != "ok" for r in records)
        log.info("Staged %d targets, %d failed; log %s", len(records), failed, log_path)
    elif args.action == "variable":
        from .vetting.variable import variable_selection

        count = variable_selection(args.run_dir, args.catalog, args.out)
        log.info("Wrote %d strongly variable targets to %s", count, args.out)
    elif args.action == "aggregate":
        for path in aggregate.write_tables(args.run_dir):
            log.info("Wrote %s", path)


def _sensitivity_parser(sub: argparse._SubParsersAction) -> None:
    sens = sub.add_parser("sensitivity", help="Step 4: recovery, injections, frozen criteria")
    actions = sens.add_subparsers(dest="action", required=True)

    bench = actions.add_parser("benchmark-catalog", help="Binary-only rows for known CBP hosts")
    bench.add_argument("snapshot", type=Path)
    bench.add_argument("--out", type=Path, default=Path("benchmarks/benchmark_catalog.csv"))

    known = actions.add_parser("known", help="Blind search of the known-planet controls")
    known.add_argument("--catalog", type=Path, default=Path("benchmarks/benchmark_catalog.csv"))
    known.add_argument("--out", type=Path, required=True)
    known.add_argument("--cache", type=Path, default=Path("data/lightcurves"))
    known.add_argument("--workers", type=int, default=3)
    known.add_argument("--overwrite", action="store_true")
    known.add_argument("--edge-cutoff", type=float, default=EDGE_CUTOFF_DAYS, help=EDGE_HELP)

    score = actions.add_parser("score-known", help="Compare control events with publications")
    score.add_argument("run_dir", type=Path)
    score.add_argument("--criteria", type=Path, help="Frozen thresholds YAML")

    inj = actions.add_parser("inject", help="Injection-recovery and nulls on a seeded sample")
    inj.add_argument("catalog", type=Path)
    inj.add_argument("--out", type=Path, required=True)
    inj.add_argument("--cache", type=Path, default=Path("data/lightcurves"))
    inj.add_argument("--size", type=int, default=50)
    inj.add_argument("--seed", type=int, default=80081)
    inj.add_argument("--workers", type=int, default=24, help="Processes (capped at 50)")
    inj.add_argument("--edge-cutoff", type=float, default=EDGE_CUTOFF_DAYS, help=EDGE_HELP)
    inj.add_argument(
        "--time-limit-min", type=float, help="Record a target as failed after this many minutes"
    )

    inj.add_argument("--prewhiten", action="store_true", help=PREWHITEN_HELP)
    inj.add_argument("--nulls", type=int, default=4, help="Planet-free simulations per target")

    inj.add_argument(
        "--end-to-end", action="store_true", help="Archive and rank complete independent trials"
    )
    inj.add_argument(
        "--sample", type=Path, help="Fixed held-out CSV with target and mission columns"
    )
    replay = actions.add_parser("replay", help="Re-score complete end-to-end trial archives")
    replay.add_argument("out", type=Path)
    for parser in (inj, replay):
        parser.add_argument("--baseline-run", type=Path, help="Production first-pass run")
        parser.add_argument("--variable-run", type=Path, help="Production prewhitened run")
        parser.add_argument("--criteria", type=Path, default=Path("config/thresholds.yaml"))
        parser.add_argument("--references", type=Path, default=Path("data/raw/novelty"))

    renull = actions.add_parser("renull", help="Re-simulate nulls with the current null model")
    renull.add_argument("run_dir", type=Path)
    renull.add_argument("--workers", type=int, default=24, help="Processes (capped at 50)")

    freeze = actions.add_parser("freeze", help="Choose and freeze candidate criteria")
    freeze.add_argument("run_dir", type=Path)
    freeze.add_argument("--output", type=Path, default=Path("config/thresholds.yaml"))
    freeze.add_argument("--max-null-events", type=int, default=0)


def _run_sensitivity(args: argparse.Namespace) -> None:
    from .sensitivity import commands, thresholds

    if args.action == "benchmark-catalog":
        log.info("Wrote %s", commands.write_benchmark_catalog(args.snapshot, args.out))
    elif args.action == "known":
        commands.run_known(
            args.catalog, args.out, args.cache, args.workers, args.overwrite, args.edge_cutoff
        )
    elif args.action == "score-known":
        for path in commands.score_known(args.run_dir, args.criteria):
            log.info("Wrote %s", path)
    elif args.action == "replay" or (args.action == "inject" and args.end_to_end):
        from .sensitivity import experiment, replay
        from .sensitivity.report import summarize

        if not args.baseline_run or not args.variable_run:
            raise ValueError("Specify --baseline-run and --variable-run for production context")
        for directory in (args.baseline_run, args.variable_run):
            if not (directory / "events.csv").is_file():
                raise ValueError(f"Missing survey events in {directory}")
        if args.action == "inject":
            if args.prewhiten or args.sample is None:
                raise ValueError(
                    "Specify --sample for the held-out targets. Prewhitening is automatic."
                )
            experiment.generate_sample(
                args.catalog,
                args.sample,
                args.cache,
                args.out,
                args.workers,
                args.seed,
                args.edge_cutoff,
                args.nulls,
                minutes_to_seconds(args.time_limit_min),
            )
        replay.score(args.out, args.baseline_run, args.variable_run, args.criteria, args.references)
        summarize(args.out)
    elif args.action == "inject":
        if args.sample or args.baseline_run or args.variable_run:
            raise ValueError(
                "Use --end-to-end to score a fixed sample against production survey runs"
            )
        commands.run_injections(
            args.catalog,
            args.out,
            args.cache,
            args.size,
            args.workers,
            args.seed,
            args.edge_cutoff,
            minutes_to_seconds(args.time_limit_min),
            prewhiten=args.prewhiten,
            n_nulls=args.nulls,
        )
    elif args.action == "renull":
        records = commands.rerun_nulls(args.run_dir, args.workers)
        counts = {s: sum(r["status"] == s for r in records) for s in ("ok", "skipped", "failed")}
        log.info("Re-simulated nulls: %s", counts)
    elif args.action == "freeze":
        frozen = thresholds.freeze(args.run_dir, args.output, args.max_null_events)
        log.info("Froze %s -> %s", frozen["criteria"], args.output)


def _vet_parser(sub: argparse._SubParsersAction) -> None:
    vet = sub.add_parser("vet", help="Step 5: novelty checks, vetting and ranked shortlist")
    actions = vet.add_subparsers(dest="action", required=True)

    refs = actions.add_parser("references", help="Download novelty reference tables")
    refs.add_argument("--dir", type=Path, default=Path("data/raw/novelty"))
    refs.add_argument("--refresh", action="store_true")

    short = actions.add_parser("shortlist", help="Apply frozen criteria and rank candidates")
    short.add_argument("run_dir", type=Path)
    short.add_argument("--catalog", type=Path, required=True, help="selected_<name>.csv")
    short.add_argument("--criteria", type=Path, default=Path("config/thresholds.yaml"))
    short.add_argument("--refs", type=Path, default=Path("data/raw/novelty"))
    short.add_argument("--cache", type=Path, default=Path("data/lightcurves"))
    short.add_argument("--out", type=Path, required=True)


def _run_vet(args: argparse.Namespace) -> None:
    from .vetting import novelty

    if args.action == "references":
        for name, entry in novelty.fetch_references(args.dir, args.refresh).items():
            log.info("%-12s %7d rows  %s", name, entry["rows"], entry.get("retrieved_utc", ""))
    elif args.action == "shortlist":
        import pandas as pd

        from .sensitivity.thresholds import load_criteria
        from .vetting.shortlist import build_shortlist

        catalog = pd.read_csv(args.catalog, dtype={"target": str})
        summary = build_shortlist(
            args.run_dir,
            load_criteria(args.criteria),
            catalog,
            novelty.load_references(args.refs),
            args.cache,
            args.out,
        )
        log.info(
            "%d candidates after criteria: %d known, %d shortlisted",
            summary["candidates_after_criteria"],
            summary["known_recoveries"],
            summary["shortlist"],
        )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="cbps", description=__doc__)
    parser.add_argument("-v", "--verbose", action="store_true")
    sub = parser.add_subparsers(dest="stage", required=True)
    _catalog_parser(sub)
    _search_parser(sub)
    _sensitivity_parser(sub)
    _vet_parser(sub)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO, format="%(levelname)s %(message)s"
    )
    try:
        if args.stage == "catalog":
            _run_catalog(args)
        elif args.stage == "search":
            _run_search(args)
        elif args.stage == "sensitivity":
            _run_sensitivity(args)
        elif args.stage == "vet":
            _run_vet(args)
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        log.error("%s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
