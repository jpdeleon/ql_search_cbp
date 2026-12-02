"""Print the cut-flow and provenance summary for a catalog snapshot.

Usage: uv run python scripts/summarize_snapshot.py catalog/v20261202
"""

import json
import sys
from pathlib import Path


def main(snapshot: Path) -> None:
    summary = json.loads((snapshot / "snapshot.json").read_text())
    summary.pop("sources")
    print(json.dumps(summary, indent=1))
    for path in sorted(snapshot.glob("cutflow_*.json")):
        record = json.loads(path.read_text())
        print(f"\n{record['selection']}: {record['selected']} selected")
        for step in record["cutflow"]:
            print(f"  {step['remaining']:6d}  {step['cut']}")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
