"""Command-line entry point: ``cbps <stage> <action>``."""

from __future__ import annotations

import argparse
import logging
import sys
from datetime import date
from pathlib import Path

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


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="cbps", description=__doc__)
    parser.add_argument("-v", "--verbose", action="store_true")
    sub = parser.add_subparsers(dest="stage", required=True)
    _catalog_parser(sub)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO, format="%(levelname)s %(message)s"
    )
    try:
        if args.stage == "catalog":
            _run_catalog(args)
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        log.error("%s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
