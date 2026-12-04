"""Download input catalogs with local caching and a checksum manifest."""

from __future__ import annotations

import hashlib
import io
import json
import logging
from collections.abc import Callable, Iterable
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode

import pandas as pd
import requests

from .sources import SOURCES, VIZIER_MIRRORS, Source

log = logging.getLogger(__name__)

TIMEOUT_SECONDS = 300
Getter = Callable[[str], str]


def http_get(url: str) -> str:
    response = requests.get(url, timeout=TIMEOUT_SECONDS)
    response.raise_for_status()
    return response.text


def vizier_urls(table: str, mirrors: Iterable[str] = VIZIER_MIRRORS) -> list[str]:
    # VizieR treats a bare "-out.all" (all columns, including errors) differently
    # from "-out.all=" (default columns only), so it is appended unencoded.
    query = urlencode(
        {"-source": table, "-out.max": "unlimited", "-out.add": "_RA,_DE", "-oc.form": "d"}
    )
    return [f"{mirror}?{query}&-out.all" for mirror in mirrors]


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse one VizieR ASU-TSV table (header, units, dashes, then rows)."""
    lines = [line for line in text.splitlines() if line and not line.startswith("#")]
    try:
        dash = next(i for i, line in enumerate(lines) if set(line.replace("\t", "")) == {"-"})
    except StopIteration as exc:
        raise ValueError("No VizieR table found in response") from exc
    if dash < 2:
        raise ValueError("Malformed VizieR table header")
    header = [name.strip() for name in lines[dash - 2].split("\t")]
    body = "\n".join(lines[dash + 1 :])
    frame = pd.read_csv(io.StringIO(body), sep="\t", names=header, dtype=str, keep_default_na=False)
    frame = frame.apply(lambda column: column.str.strip())
    # Computed positions arrive as _RA/_DE or _RAJ2000/_DEJ2000 by table.
    frame = frame.rename(columns={"_RA": "_RAJ2000", "_DE": "_DEJ2000"})
    if frame.columns.duplicated().any():
        raise ValueError("Duplicate VizieR column names")
    return frame.replace({"": None})


def download_source(source: Source, get: Getter = http_get) -> tuple[str, str]:
    """Return ``(url, text)`` for the first mirror that answers."""
    urls = [source.ident] if source.kind == "url" else vizier_urls(source.ident)
    errors = []
    for url in urls:
        try:
            text = get(url)
        except requests.RequestException as exc:
            log.warning("Download failed for %s from %s: %s", source.name, url, exc)
            errors.append(f"{url}: {exc}")
            continue
        if source.kind == "vizier":
            parse_vizier_tsv(text)  # reject error pages before caching them
        return url, text
    raise RuntimeError(f"All mirrors failed for {source.name}: " + "; ".join(errors))


def read_source(source: Source, text: str) -> pd.DataFrame:
    if source.kind == "url":
        return pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False).replace({"": None})
    return parse_vizier_tsv(text)


def raw_path(directory: Path, source: Source) -> Path:
    suffix = ".csv" if source.kind == "url" else ".tsv"
    return Path(directory) / f"{source.name}{suffix}"


def fetch_all(
    directory: Path,
    sources: Iterable[Source] = SOURCES,
    get: Getter = http_get,
    refresh: bool = False,
) -> dict:
    """Download every source into ``directory`` and write ``manifest.json``.

    Cached files are reused unless ``refresh`` is set; the manifest always
    records the checksum of the bytes actually used.
    """
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    manifest_path = directory / "manifest.json"
    previous = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    manifest = {}
    for source in sources:
        path = raw_path(directory, source)
        entry = previous.get(source.name, {})
        if refresh or not path.exists():
            url, text = download_source(source, get)
            path.write_text(text)
            entry = dict(url=url, retrieved_utc=datetime.now(timezone.utc).isoformat())
        text = path.read_text()
        manifest[source.name] = dict(
            entry,
            file=path.name,
            reference=source.reference,
            ident=source.ident,
            sha256=hashlib.sha256(text.encode()).hexdigest(),
            rows=len(read_source(source, text)),
        )
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True))
    return manifest


def load_tables(directory: Path, sources: Iterable[Source] = SOURCES) -> dict[str, pd.DataFrame]:
    tables = {}
    for source in sources:
        path = raw_path(directory, source)
        if not path.exists():
            raise FileNotFoundError(f"{path} missing; run `cbps catalog fetch` first")
        tables[source.name] = read_source(source, path.read_text())
    return tables
