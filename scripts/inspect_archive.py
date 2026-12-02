"""Print the structure of a Quicklook circumbinary results archive.

Usage: uv run python scripts/inspect_archive.py runs/trial/archives/TIC_10057647_circumbinary.zip
"""

import json
import sys
import zipfile


def describe(value, depth=0, max_depth=2):
    pad = "  " * depth
    if isinstance(value, dict) and depth < max_depth:
        for key, item in value.items():
            summary = type(item).__name__
            if isinstance(item, (int, float, str, bool)) or item is None:
                summary = repr(item)[:60]
            elif isinstance(item, list):
                summary = f"list[{len(item)}]"
            print(f"{pad}{key}: {summary}")
            if isinstance(item, dict):
                describe(item, depth + 1, max_depth)


def main(path: str) -> None:
    with zipfile.ZipFile(path) as archive:
        print("files:", archive.namelist())
        data = json.loads(archive.read("search.json"))
    describe(data, max_depth=2)
    if data["events"]:
        print("\nfirst event:")
        describe(data["events"][0], 1, 3)
    hypotheses = data["orbit_search"].get("hypotheses", [])
    if hypotheses:
        print("\nfirst orbit hypothesis:")
        describe(hypotheses[0], 1, 3)


if __name__ == "__main__":
    main(sys.argv[1])
