"""Extract planet-transit panel centers from Welsh et al. (2012) Supplementary Figures 9-10.

Each figure row has seven panels, labelled "A/B" (primary eclipse), "B/A"
(secondary eclipse), "A/b" (planet transits star A) or "B/b" (planet transits
star B), followed by a row of three axis ticks per panel. Panels are centered
on the event, so the middle tick is the event time in BJD - 2,455,000. Tick
labels are rounded to 0.01 d, so these windows carry about 0.01 d of rounding.

Usage:
  pdftotext -layout welsh2012.pdf welsh.txt
  uv run python scripts/extract_welsh2012_transits.py welsh.txt
"""

import re
import sys

LABEL = re.compile(r"\b([AB])/([ABb])\b")
NUMBER = re.compile(r"\d{3}\.\d{2}")
FIGURES = {"Supplementary Figure 9": "Kepler-34", "Supplementary Figure 10": "Kepler-35"}


def panels(lines):
    """Yield (label, center) for each panel in label/tick row pairs."""
    labels = None
    for line in lines:
        found = LABEL.findall(line)
        if len(found) >= 2:
            labels = [f"{a}/{b}" for a, b in found]
            continue
        ticks = NUMBER.findall(line)
        if labels and len(ticks) >= 3 * len(labels) - 1:
            for i, label in enumerate(labels):
                if 3 * i + 1 < len(ticks):
                    yield label, float(ticks[3 * i + 1])
            labels = None


def main(path: str) -> None:
    with open(path) as handle:
        text = handle.read().splitlines()
    figure_of = {name: key for key, name in FIGURES.items()}
    caption_rows = {
        i: name
        for i, line in enumerate(text)
        for key, name in FIGURES.items()
        if line.strip().startswith(f"{key} |")
    }
    print("system,star,bjd_minus_2455000,source")
    start = 0
    for end in sorted(caption_rows):
        system = caption_rows[end]
        for label, center in panels(text[start:end]):
            if label.endswith("/b"):
                print(f"{system},{label[0]},{center:.2f},Welsh2012 {figure_of[system]}")
        start = end


if __name__ == "__main__":
    main(sys.argv[1])
