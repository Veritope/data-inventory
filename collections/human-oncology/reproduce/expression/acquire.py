"""Fetch selected, pinned CELLxGENE expression inputs with size and digest checks.

Example
    python acquire.py ./raw --version 7ce226c8-98ba-47b5-af16-3f88fbbb695f
Pass --panel reference or --panel stratified to use a different source manifest.
Data are distributed by CZ CELLxGENE. Keep the source metadata with all derivatives.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import tempfile
import urllib.parse
import urllib.request
import uuid

ROOT = Path(__file__).resolve().parent


def read_manifest(panel, versions, catalogs):
    inputs = json.loads((panel/"sources.json").read_text(encoding="utf-8"))
    unknown = (set(versions)-{r["version"] for r in inputs}) | (set(catalogs)-{r["catalog_id"] for r in inputs})
    if unknown:
        raise ValueError("Unknown ID in the chosen panel: "+", ".join(sorted(unknown)))
    selected = [r for r in inputs if (not versions and not catalogs) or
                r["version"] in versions or r["catalog_id"] in catalogs]
    if not selected or len(selected) != len({r["version"] for r in selected}):
        raise ValueError("Missing or repeated file version")
    for row in selected:
        v = str(uuid.UUID(row["version"]))
        if (row["file"] != v+".h5ad" or row["license"] != "CC BY 4.0"
            or row["source_url"] != "https://datasets.cellxgene.cziscience.com/"+v+".h5ad"
            or not re.fullmatch("[0-9a-f]{64}",row["sha256"]) or row["bytes"] <= 0):
            raise ValueError("Unexpected source record")
    return selected


def validate(path, r):
    if path.is_symlink() or not path.is_file() or path.stat().st_size != r["bytes"]:
        raise ValueError("Unexpected file size for "+path.name)
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest() != r["sha256"]:
            raise ValueError("Unexpected digest for "+path.name)


def fetch(directory, row):
    dest = directory/row["file"]
    if dest.exists() or dest.is_symlink():
        validate(dest,row)
        return "verified existing"
    if shutil.disk_usage(directory).free < row["bytes"]:
        raise OSError("Not enough space to download "+row["file"])
    with tempfile.TemporaryDirectory(dir=directory) as scratch:
        path = Path(scratch)/row["file"]
        uri = row["source_url"]
        req = urllib.request.Request(uri,headers={"Accept-Encoding":"identity",
            "User-Agent":"Veritope-data-inventory/1.0 (+https://github.com/Veritope/data-inventory)"})
        with urllib.request.urlopen(req, timeout=150) as response, path.open("xb") as f:
            if response.status != 200 or urllib.parse.urlsplit(response.geturl()).scheme != "https":
                raise ValueError("Expected a complete HTTPS response")
            count = 0
            digest = hashlib.sha256()
            while block := response.read(4 << 20):
                count += len(block)
                if count > row["bytes"]:
                    raise ValueError("Source is larger than recorded")
                f.write(block)
                digest.update(block)
            if count != row["bytes"] or digest.hexdigest() != row["sha256"]:
                raise ValueError("Download size or digest differs from the reviewed file")
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        path.replace(dest)
    return "downloaded and verified"


def write_subset(folder, panel, rows):
    folder.mkdir(parents=True,exist_ok=True)
    selected = {s["version"] for s in rows}
    meta = folder/"sources.json"
    if meta.exists() and json.loads(meta.read_text(encoding="utf-8")) != rows:
        raise FileExistsError("Choose a new --out directory for a different selection")
    if not meta.exists():
        with meta.open("x",encoding="utf-8") as f:
            json.dump(rows,f,ensure_ascii=False,indent=2)
            f.write("\n")
    assays = panel/"assays.tsv"
    if not assays.exists():
        assays = panel.parent/"assays.tsv"
    with assays.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f,delimiter="\t")
        subset = [r for r in reader if r["version"] in selected]
        if selected != {r["version"] for r in subset}:
            raise ValueError("Assay metadata missing for the selection")
        if not (folder/"assays.tsv").exists():
            with (folder/"assays.tsv").open("x",encoding="utf-8",newline="") as target:
                w = csv.DictWriter(target,fieldnames=reader.fieldnames,delimiter="\t",lineterminator="\n")
                w.writeheader()
                w.writerows(subset)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--panel",choices=["main","stratified","reference"],default="main")
    parser.add_argument("--version",action="append",default=[])
    parser.add_argument("--catalog",action="append",default=[])
    parser.add_argument("--all",action="store_true",help="All versions in the chosen panel")
    parser.add_argument("--out",type=Path,help="New folder for a subset sources.json and assays.tsv")
    parser.add_argument("--plan",action="store_true",help="Print total size without writing or downloading")
    args=parser.parse_args()
    if args.all == bool(args.version or args.catalog):
        parser.error("Pass --version or --catalog, or select the whole panel with --all")
    panel=ROOT if args.panel=="main" else ROOT/args.panel
    rows=read_manifest(panel,args.version,args.catalog)
    print(len(rows),"source files,",sum(s["bytes"] for s in rows),"bytes")
    if args.plan:
        return
    args.directory.mkdir(parents=True,exist_ok=True)
    if args.out:
        write_subset(args.out,panel,rows)
    for row in rows:
        print(row["version"],fetch(args.directory,row),flush=True)


if __name__=="__main__":
    main()
