from pathlib import Path

import pytest
from astropy.table import Table

from cbpsurvey.search import lightcurves


class FakeResult:
    def __init__(self, table: Table):
        self.table = table

    def __len__(self) -> int:
        return len(self.table)


def tess_table(sectors, distance=0.0):
    return Table(
        dict(
            sector=sectors,
            sequence_number=sectors,
            distance=[distance] * len(sectors),
            productFilename=[f"s{s:04d}_{i}_lc.fits" for i, s in enumerate(sectors)],
            dataURI=[f"mast:{s}" for s in sectors],
        )
    )


def fake_download(rows, directory: Path):
    return [directory / row["productFilename"] for row in rows]


def test_prefers_spoc_and_keeps_one_product_per_sector(tmp_path):
    seen = []

    def search(target, product):
        seen.append(product.author)
        return FakeResult(tess_table([1, 1, 2]))

    product, paths = lightcurves.fetch_lightcurves(
        "TIC 5", "TESS", tmp_path, search=search, download=fake_download
    )
    assert product.author == "SPOC" and seen == ["SPOC"]
    assert [p.name for p in paths] == ["s0001_0_lc.fits", "s0002_2_lc.fits"]
    assert paths[0].parent == tmp_path / "TIC_5"


def test_falls_back_to_tess_spoc_and_filters_segments(tmp_path):
    def search(target, product):
        if product.author == "SPOC":
            return FakeResult(tess_table([]))
        return FakeResult(tess_table([3, 4, 5]))

    product, paths = lightcurves.fetch_lightcurves(
        "TIC 5", "TESS", tmp_path, segments=[4], search=search, download=fake_download
    )
    assert product.author == "TESS-SPOC"
    assert [p.name for p in paths] == ["s0004_1_lc.fits"]


def test_rejects_neighbor_matches(tmp_path):
    with pytest.raises(ValueError, match="neighboring"):
        lightcurves.fetch_lightcurves(
            "TIC 5",
            "TESS",
            tmp_path,
            search=lambda t, p: FakeResult(tess_table([1], distance=5.0)),
            download=fake_download,
        )


def test_reports_all_products_tried(tmp_path):
    def search(target, product):
        return FakeResult(tess_table([1]))

    with pytest.raises(ValueError, match="no requested segments"):
        lightcurves.fetch_lightcurves(
            "TIC 5", "TESS", tmp_path, segments=[9], search=search, download=fake_download
        )


def test_unsupported_mission(tmp_path):
    with pytest.raises(ValueError, match="Unsupported mission"):
        lightcurves.fetch_lightcurves("X", "Gaia", tmp_path)


def test_segments_fall_back_to_sequence_number():
    table = Table(dict(sequence_number=[7, 8]))
    assert lightcurves._segments(table, "quarter").tolist() == [7, 8]
