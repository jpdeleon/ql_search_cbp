"""Cache the frozen MAST products before starting any Quicklook workers."""

import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile

import requests
from astropy.io import fits
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

HERE = Path(__file__).resolve().parent


def cache(row):
    uri = row["uri"]
    path = HERE.parents[1] / "data/lightcurves" / f"TIC_{row['tic']}" / uri.rsplit("/", 1)[1]
    if path.is_file():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    retry = Retry(total=3, backoff_factor=2, status_forcelist=(429, 500, 502, 503, 504))
    with requests.Session() as session:
        session.mount("https://", HTTPAdapter(max_retries=retry))
        with session.get(
            "https://mast.stsci.edu/api/v0.1/Download/file",
            params={"uri": uri},
            stream=True,
            timeout=(15, 100),
        ) as response:
            response.raise_for_status()
            with NamedTemporaryFile(dir=path.parent, delete=False) as sink:
                tmp = Path(sink.name)
                try:
                    for chunk in response.iter_content(1024 * 1024):
                        sink.write(chunk)
                    sink.flush()
                    header = fits.getheader(tmp)
                    if str(header["TICID"]) != row["tic"] or int(header["SECTOR"]) != int(
                        row["sector"]
                    ):
                        raise ValueError(f"MAST returned a different target or sector for {uri}")
                    tmp.replace(path)
                finally:
                    tmp.unlink(missing_ok=True)


if __name__ == "__main__":
    with (HERE / "observations.csv").open() as stream, ThreadPoolExecutor(3) as pool:
        list(pool.map(cache, csv.DictReader(stream)))
