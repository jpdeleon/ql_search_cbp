"""Offline, opt-in Quicklook CLI recovery benchmark on the exoplanet.eu target list."""

import csv
import os
import subprocess
import sys
from pathlib import Path

import pytest

from cbpsurvey.sensitivity.known import load_reference, read_run_target, score_target

ROOT = Path(__file__).resolve().parents[1]
with (ROOT / "catalog/exoplanet_eu_circumbinary_targets.csv").open(newline="") as stream:
    SYSTEMS = [
        row["target"] for row in csv.DictReader(stream) if row["review_role"] == "transit_recovery"
    ]

# Covered and recovered windows from the published survey benchmark (docs/sensitivity.md).
BASELINE = {"Kepler-34": (3, 3), "Kepler-35": (4, 2), "TOI-1338": (7, 2)}


def test_recovery_catalog_includes_benchmark_systems():
    assert set(BASELINE).issubset(SYSTEMS)


@pytest.mark.skipif(
    not os.environ.get("CBPS_RECOVERY_CACHE"),
    reason="set CBPS_RECOVERY_CACHE to a populated light-curve cache to run Quicklook",
)
@pytest.mark.parametrize("system", SYSTEMS)
def test_quicklook_recovers_published_windows(system, tmp_path):
    reference = load_reference()
    windows = reference[reference.system == system]
    if windows.empty and system not in BASELINE:
        pytest.skip(f"{system} has no published transit windows in the benchmark table")
    assert not windows.empty, f"Missing benchmark reference for {system}"
    (target,) = windows.target.unique()
    cache = Path(os.environ["CBPS_RECOVERY_CACHE"]) / target.replace(" ", "_")
    files = sorted(cache.glob("*.fits"))
    assert files, f"Missing cached photometry for {system} at {cache}"

    archive_dir = tmp_path / "archives"
    archive_dir.mkdir()
    cmd = [
        str(Path(sys.executable).with_name("ql")),
        "run",
        "--name",
        target,
        "--circumbinary-search",
        "--eb-catalog",
        str(ROOT / "benchmarks/benchmark_catalog.csv"),
        "--save",
        "--outdir",
        str(archive_dir),
    ]
    for path in files:
        cmd.extend(["--lc-file", str(path)])
    subprocess.run(cmd, check=True)
    events, time = read_run_target(tmp_path, target.replace(" ", ""))
    result = score_target(windows, events, time)
    covered, recovered = result["covered"], result["recovered"]
    print(f"{system}: {recovered}/{covered} covered published windows recovered")
    if system not in BASELINE:
        assert covered > 0, f"{system}: no covered reference windows"
        assert recovered > 0, f"{system}: no recovered transits"
        return
    min_coverage, min_recovery = BASELINE[system]
    assert covered >= min_coverage, f"{system}: incomplete photometric coverage"
    assert recovered * min_coverage >= min_recovery * covered, (
        f"{system}: {recovered}/{covered} recovery is below baseline {min_recovery}/{min_coverage}"
    )
