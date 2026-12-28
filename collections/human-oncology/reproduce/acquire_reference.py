"""Fetch pinned HPA, Broad DepMap, PRISM and GWAS files from the public sources.

The default is to require an explicit selection. --plan makes no requests or
changes. Existing data are verified in place. A changed file stops the import.
Use Python 3.11 or later. No credentials or third-party modules are required.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
from http.client import IncompleteRead
import json
from pathlib import Path
import re
import shutil
import tempfile
import time
from urllib import error, parse, request
import zipfile

from gwas.verify_volumes import load, require, verify

ROOT = Path(__file__).resolve().parent
CC0 = "https://creativecommons.org/publicdomain/zero/1.0/"
ATTRIBUTION = "https://creativecommons.org/licenses/by/4.0/"
HPA = "https://www.proteinatlas.org/"
FIG = "https://ndownloader.figshare.com/files/"
GWAS = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
AGENT = "Veritope-data-inventory/1.0 (+https://github.com/Veritope/data-inventory)"


def read_tsv(p):
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def valid(row):
    require(0 < int(row["bytes"]) <= 3_000_000_000, "Invalid source length")
    require(re.fullmatch("[0-9a-f]{64}", row["sha256"]), "Invalid SHA-256")
    if "provider_md5" in row:
        require(re.fullmatch("[0-9a-f]{32}", row["provider_md5"]), "Invalid provider MD5")


def identity(path, row):
    valid(row)
    require(not path.is_symlink() and path.is_file() and path.stat().st_size == int(row["bytes"]),
            "Wrong source type or length for " + path.name)
    md5 = hashlib.md5(usedforsecurity=False)
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        while data := stream.read(4 << 20):
            md5.update(data)
            sha.update(data)
    require(sha.hexdigest() == row["sha256"], "SHA-256 mismatch for " + path.name)
    if row.get("provider_md5"):
        require(md5.hexdigest() == row["provider_md5"], "Provider MD5 mismatch for " + path.name)


def retrieve(path, row, check_only=False):
    if path.exists() or path.is_symlink() or check_only:
        identity(path, row)
        return "verified existing"
    path.parent.mkdir(exist_ok=True, parents=True)
    size = int(row["bytes"])
    require(shutil.disk_usage(path.parent).free > size, "Insufficient space for " + path.name)
    headers = {"Accept-Encoding": "identity", "User-Agent": AGENT}
    # Close and verify a complete temporary object before publishing it.
    with tempfile.TemporaryDirectory(dir=path.parent) as work:
        tmp = Path(work) / path.name
        for attempt in range(4):
            try:
                time.sleep(0.55)
                req = request.Request(row["url"], headers=headers)
                with request.urlopen(req, timeout=180) as response, tmp.open("wb") as out:
                    require(response.status == 200 and parse.urlsplit(response.geturl()).scheme == "https",
                            "Expected a complete HTTPS response")
                    while block := response.read(2 << 20):
                        require(out.tell() + len(block) <= size, "Unexpected size for " + path.name)
                        out.write(block)
                    if out.tell() < size:
                        raise IncompleteRead(b"", size - out.tell())
                break
            except (TimeoutError, error.URLError, IncompleteRead, ConnectionError) as exc:
                code = getattr(exc, "code", None)
                if attempt == 3 or (code and code not in {429, 500, 502, 503, 504}):
                    raise
                delay = getattr(exc, "headers", {}).get("Retry-After", "")
                time.sleep(max(2 ** (attempt + 1), int(delay) if delay.isdigit() else 0))
        identity(tmp, row)
        if path.exists() or path.is_symlink():
            raise FileExistsError(path)
        tmp.replace(path)
    return "downloaded and verified"


def gwas_files():
    groups = load(ROOT / "gwas" / "verified-files.tsv")
    for group in groups.values():
        for name, row in group.items():
            valid(row)
            require(row["license_url"] == CC0, "Unexpected GWAS terms")
            suffix = r"GCST[0-9]+-GCST[0-9]+/" + row["accession"] + "/" + re.escape(name)
            require(re.fullmatch(re.escape(GWAS) + suffix, row["url"]), "Unexpected GWAS URL")
    return groups


def primary_files(kind):
    items = {}
    if kind == "atlas":
        for r in read_tsv(ROOT / "atlas" / "source_files.tsv"):
            if r["file_scope"] != "HPA primary table":
                continue
            name = r["object_name"]
            valid(r)
            require(r["release"] == "26.0" and r["license_url"] == HPA + "about/licence", "Unexpected HPA release")
            require(re.fullmatch(r"[a-z0-9_]+\.tsv\.zip", name) and r["url"] == HPA + "download/tsv/" + name,
                    "Unexpected HPA URL")
            require(name not in items, "Duplicate HPA object")
            items[name] = (Path("sources") / name, r)
        require(len(items) == 17, "Expected the 17 primary HPA archives")
    elif kind == "models":
        for r in read_tsv(ROOT / "models" / "files.tsv"):
            valid(r)
            name = r["object_name"]
            key = r["file_id"]
            require(r["license"] == "CC BY 4.0" and r["license_url"] == ATTRIBUTION, "Unexpected DepMap license")
            require(re.fullmatch(r"[A-Za-z0-9_-]+\.(csv|txt)", name) and r["release"] in {"24Q2", "24Q4"},
                    "Unexpected DepMap object")
            require(key.isdigit() and key not in items and r["url"] == FIG + key, "Unexpected Figshare file")
            items[key] = (Path(r["release"]) / name, r)
        require(len(items) == 23, "Expected the 23 pinned DepMap files")
    elif kind == "prism":
        for r in read_tsv(ROOT / "response" / "files.tsv"):
            valid(r)
            name = r["object_name"]
            key = r["file_id"]
            require(r["license"] == "CC BY 4.0" and r["license_url"] == ATTRIBUTION, "Unexpected PRISM license")
            require(r["rights_url"] == "https://api.datacite.org/dois/" + r["doi"], "Missing rights source")
            require(re.fullmatch(r"[a-z0-9.-]+", name) and name not in (".","..")
                    and r["release"] in {"19Q4", "20Q2"}, "Unexpected PRISM object")
            require(key.isdigit() and key not in items and r["url"] == FIG + key, "Unexpected PRISM file")
            items[key] = (Path(r["release"]) / name, r)
        require(len(items) == 33, "Expected the 33 PRISM files")
    elif kind == "gwas":
        for group in gwas_files().values():
            for name, r in group.items():
                items[r["accession"]] = (Path(name), r)
    else:
        raise ValueError("Unknown source")
    require(len(items) == len({p for p, _ in items.values()}), "Duplicate output path")
    return items


def provenance(row):
    result = {k: row[k] for k in ("accession", "catalog_id", "member", "volume", "license", "license_url",
                                  "url", "pmid", "sha256", "assembly")}
    result.update(bytes=int(row["bytes"]), md5=row["provider_md5"], columns=json.loads(row["columns_json"]),
                  rows_after_header=int(row["rows_after_header"]), checked_at=row["checked_utc"],
                  rebuilt_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
    return json.dumps(result, indent=2) + "\n"


def volume(dest, items, check_only):
    if dest.exists() or dest.is_symlink() or check_only:
        require(not dest.is_symlink(), "Expected a regular volume")
        verify(dest, items)
        return "verified existing"
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as work:
        tmp = Path(work) / dest.name
        with zipfile.ZipFile(tmp, "x", allowZip64=True) as z:
            for name, row in sorted(items.items()):
                source = Path(work) / name
                retrieve(source, row)
                mode = zipfile.ZIP_STORED if name.endswith(".gz") else zipfile.ZIP_DEFLATED
                z.write(source, name, compress_type=mode, compresslevel=5 if mode == zipfile.ZIP_DEFLATED else None)
                z.writestr("provenance/" + row["accession"] + ".json", provenance(row))
                source.unlink()  # Temporary input in the private staging directory only.
                print(row["accession"], "verified", flush=True)
        verify(tmp, items)
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        tmp.replace(dest)
    return "rebuilt and verified"


def run(args):
    if args.plan and args.check_only:
        raise ValueError("Select only one of --plan and --check-only")
    items = primary_files(args.source)
    if args.volume:
        require(args.source == "gwas", "--volume applies to GWAS only")
        groups = gwas_files()
        requested = set(args.volume)
        require(requested <= groups.keys(), "Unknown GWAS ZIP name")
        selected = [r for k in sorted(requested) for r in groups[k].values()]
    else:
        keys = set(items) if args.all else set(args.id)
        require(keys <= items.keys(), "Unexpected identifier " + ", ".join(sorted(keys - items.keys())))
        selected = [items[k][1] for k in sorted(keys)]
    print(len(selected), "original files,", sum(int(r["bytes"]) for r in selected), "bytes", flush=True)
    if args.plan:
        return
    if args.volume:
        for name in sorted(requested):
            print(name, volume(args.directory / name, groups[name], args.check_only), flush=True)
    else:
        for key in sorted(keys):
            path, row = items[key]
            print(key, retrieve(args.directory / path, row, args.check_only), flush=True)
        if args.source == "atlas" and args.all:
            dest = args.directory / "source_files.tsv"
            manifest = (ROOT / "atlas" / "source_files.tsv").read_bytes()
            if dest.exists() or dest.is_symlink() or args.check_only:
                require(not dest.is_symlink() and dest.read_bytes() == manifest, "Different HPA manifest")
            else:
                with dest.open("xb") as f:
                    f.write(manifest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=["atlas", "models", "prism", "gwas"])
    parser.add_argument("directory", type=Path)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--all", action="store_true", help="All original files as separate objects")
    selection.add_argument("--id", action="append", help="HPA object name, Figshare file ID or GWAS accession")
    selection.add_argument("--volume", action="append", help="Rebuild a complete GWAS ZIP by name")
    parser.add_argument("--plan", action="store_true", help="Report original size and count only")
    parser.add_argument("--check-only", action="store_true", help="Check existing files without downloading")
    try:
        run(parser.parse_args())
    except (OSError, ValueError, zipfile.BadZipFile, IncompleteRead) as exc:
        parser.error(str(exc))
