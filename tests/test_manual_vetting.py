import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def identifiers(row):
    values = [row.get("target", ""), row.get("system", ""), *row.get("aliases", "").split(";")]
    for catalog in ("tic", "kic"):
        if row.get(catalog):
            values.append(f"{catalog}{row[catalog]}")
    return {re.sub(r"[\s_-]+", "", value.casefold()) for value in values if value.strip()}


def test_manual_queue_contains_only_new_nonbenchmark_candidates():
    benchmark_ids = set()
    for name in (
        "benchmarks/benchmark_catalog.csv",
        "benchmarks/published_transits.csv",
        "benchmarks/tess_circumbinary/binary_priors.csv",
        "catalog/exoplanet_eu_circumbinary_targets.csv",
        "catalog/exoplanet_eu_tess_coverage.csv",
    ):
        for row in rows(ROOT / name):
            benchmark_ids.update(identifiers(row))

    queue = ROOT / "for_manual_vetting"
    index = queue / "index.csv"
    expected = {index}
    for row in rows(index):
        assert row["tic"] or row["kic"]
        assert row["novelty"] == "new"
        assert row["manual_status"] in {"unconfirmed candidate", "weak candidate"}
        assert benchmark_ids.isdisjoint(identifiers(row)), row["event_id"]
        event = row["event_id"].replace(" ", "_").replace("#", "_")
        prefix = "weak" if row["manual_status"] == "weak candidate" else "candidate"
        plots = [ROOT / name for name in row["figures"].split(";")]
        assert {p.name for p in plots} == {
            f"{prefix}_{event}_{kind}.png" for kind in ("event", "eclipses", "lightcurve")
        }
        expected.update(plots)

    assert {p for p in queue.rglob("*") if p.is_file()} == expected
