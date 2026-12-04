import json

import pytest
import requests

from cbpsurvey.catalog import fetch
from cbpsurvey.catalog.sources import Source, get_source

TSV = """#RESOURCE=yCat
#Name: J/X/1/t1
_RA\t_DE\tTIC\tPer
deg\tdeg\t \td
---\t---\t---\t---
10.0\t-20.0\t  100\t 1.5
11.0\t-21.0\t  200\t
"""


def test_parse_vizier_tsv_reads_rows_and_renames_positions():
    frame = fetch.parse_vizier_tsv(TSV)
    assert list(frame.columns) == ["_RAJ2000", "_DEJ2000", "TIC", "Per"]
    assert frame.TIC.tolist() == ["100", "200"]
    assert frame.Per.iloc[1] is None


def test_parse_vizier_tsv_rejects_error_pages():
    with pytest.raises(ValueError, match="No VizieR table"):
        fetch.parse_vizier_tsv("<html>error</html>")


def test_vizier_urls_request_all_columns_with_bare_flag():
    url = fetch.vizier_urls("J/A+A/1/2", mirrors=["https://m/asu-tsv"])[0]
    assert url.endswith("&-out.all")
    assert "-out.all=" not in url
    assert "J%2FA%2BA%2F1%2F2" in url


def test_download_source_falls_back_to_second_mirror():
    calls = []

    def get(url):
        calls.append(url)
        if len(calls) == 1:
            raise requests.ConnectionError("down")
        return TSV

    url, text = fetch.download_source(Source("t", "vizier", "J/X/1/t1", "ref", "role"), get)
    assert len(calls) == 2 and text == TSV and url == calls[1]


def test_download_source_raises_when_all_mirrors_fail():
    def get(url):
        raise requests.ConnectionError("down")

    with pytest.raises(RuntimeError, match="All mirrors failed"):
        fetch.download_source(Source("t", "vizier", "J/X/1/t1", "ref", "role"), get)


def test_fetch_all_caches_and_records_checksums(tmp_path):
    sources = [
        Source("viz", "vizier", "J/X/1/t1", "ref", "role"),
        Source("csv", "url", "https://example/x.csv", "ref", "role"),
    ]
    calls = []

    def get(url):
        calls.append(url)
        return TSV if "asu-tsv" in url else "a,b\n1,2\n3,\n"

    manifest = fetch.fetch_all(tmp_path, sources, get)
    assert manifest["viz"]["rows"] == 2 and manifest["csv"]["rows"] == 2
    assert len(manifest["csv"]["sha256"]) == 64
    fetch.fetch_all(tmp_path, sources, get)
    assert len(calls) == 2, "cached files must not be downloaded again"
    saved = json.loads((tmp_path / "manifest.json").read_text())
    assert saved["viz"]["url"] == calls[0]
    tables = fetch.load_tables(tmp_path, sources)
    assert tables["csv"].b.iloc[1] is None


def test_load_tables_requires_fetch(tmp_path):
    with pytest.raises(FileNotFoundError, match="cbps catalog fetch"):
        fetch.load_tables(tmp_path, [get_source("prsa2022")])


def test_get_source_unknown():
    with pytest.raises(KeyError):
        get_source("nope")
