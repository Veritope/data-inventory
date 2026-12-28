"""Check an NCI/GEO/Cellosaurus cache. Request missing public inputs with --fetch.

New snapshots must be reviewed separately. This tool never extracts ZIP files.
The role field distinguishes obsolete controls from current datasets.
"""
import argparse
from pathlib import Path
import re
import time
from urllib.parse import urlsplit
from urllib.request import Request, urlopen
from audit import REVIEW, rows, verified

HOSTS = {
    "sclccelllines.cancer.gov": "/sclc/files/",
    "ftp.ncbi.nlm.nih.gov": "/geo/series/",
    "api.cellosaurus.org": "/search/cell-line",
}


def acquire(cache, review, fetch):
    seen = set()
    for name in ("nci-files.tsv", "nci-cellosaurus.tsv"):
        for record in rows(review / name):
            key, url, n = record["object_name"], record["url"], int(record["bytes"])
            u = urlsplit(url)
            if (u.scheme != "https" or u.netloc not in HOSTS or
                    not u.path.startswith(HOSTS[u.netloc]) or u.fragment or not 0 < n <= 220_000_000):
                raise ValueError("Unexpected source")
            if (not re.fullmatch(r"(?:cvcl/)?[A-Za-z0-9][A-Za-z0-9_.-]+", key) or key in seen):
                raise ValueError("Unexpected cache path")
            p = cache / key
            if not p.resolve().is_relative_to(cache.resolve()) or p.is_symlink():
                raise ValueError("Invalid destination")
            seen.add(key)
            if not p.exists() and fetch:
                p.parent.mkdir(parents=True, exist_ok=True)
                headers = {"User-Agent": "Veritope-Inventory/1.0 (https://github.com/Veritope/data-inventory)"}
                time.sleep(2)
                with urlopen(Request(url, headers=headers), timeout=300) as response:
                    if response.status != 200 or urlsplit(response.url).netloc != u.netloc:
                        raise ValueError("Unexpected HTTP response")
                    body = response.read(n + 1)
                import hashlib
                if len(body) != n or hashlib.sha256(body).hexdigest() != record["sha256"]:
                    raise ValueError(f"Provider response changed for {key}. Keep refreshes separate.")
                with p.open("xb") as f:
                    f.write(body)
            verified(cache, record)
    print("Verified", len(seen), "response files")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache", type=Path)
    ap.add_argument("--review", type=Path, default=REVIEW)
    ap.add_argument("--fetch", action="store_true", help="Request missing files after checking terms")
    args = ap.parse_args()
    acquire(args.cache, args.review, args.fetch)
