"""List the known-planet entries in Quicklook's validation bundle.

Usage:
  uv run python scripts/inspect_validation_bundle.py \
      ../quicklook/docs/data/circumbinary-validation.zip
"""

import json
import sys
import zipfile


def main(path: str) -> None:
    with zipfile.ZipFile(path) as bundle:
        for name in ("kepler-priors.csv", "toi1338-prior.csv"):
            print(f"== {name}\n{bundle.read(name).decode()}")
        for name in bundle.namelist():
            if not name.startswith("two-pass/known/"):
                continue
            data = json.loads(bundle.read(name))
            print(f"== {name}: keys {list(data)[:12]}")
            for key in ("reference", "references", "published", "windows", "matches"):
                if key in data:
                    print(f"  {key}: {json.dumps(data[key])[:800]}")


if __name__ == "__main__":
    main(sys.argv[1])
