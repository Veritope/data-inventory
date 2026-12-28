"""Verify eight colorectal and lung GEO series, including nine processed files.
Default checks are offline. --live downloads GEO family and ENA metadata.
Use --supplements to check all nine files, including nested archive names.
"""
import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re
import tarfile

import verify_promoter_runs as geo

ROOT = Path(__file__).resolve().parent
PROJECTS = {
    "GSE60052": "PRJNA257389", "GSE118131": "PRJNA484631",
    "GSE142186": "PRJNA596178", "GSE204749": "PRJNA842078",
    "GSE251666": "PRJNA1055035", "GSE254832": "PRJNA1072042",
    "GSE254833": "PRJNA1072041", "GSE280217": "PRJNA1177391",
}
COUNTS = {"GSE60052": 86, "GSE118131": 30, "GSE142186": 6, "GSE204749": 12,
          "GSE251666": 16, "GSE254832": 4, "GSE254833": 4, "GSE280217": 6}
TOKEN = "f92aa4e472e6ce4c818508bb1cb650faea6d70dfd000d77bc024a3a021f01995"


def read(filename):
    with (ROOT / filename).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def rebuild(fetch):
    """Keep only public study, accession and measurement fields."""
    assert not set(geo.STUDIES).intersection(PROJECTS)
    output = []
    geo.STUDIES.update(PROJECTS)
    try:
        for gse in sorted(PROJECTS):
            for item in geo.derive(gse, fetch):
                output.append({k: x for k, x in item.items()
                               if k not in ("title", "run_project") and not k.startswith("ncbi_")})
    finally:
        for gse in PROJECTS:
            del geo.STUDIES[gse]
    return output


def url(gse, name):
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/{name}"


def inspect(data, gse, name, runs):
    if name.endswith(".tar"):
        with tarfile.open(fileobj=io.BytesIO(data)) as arc:
            files = [t for t in arc if t.isfile()]
            ids = {Path(t.name).name.split("_")[0] for t in files}
            assert len(ids) == len(files) == COUNTS[gse]
            assert ids == {r["gsm"] for r in runs if r["geo"] == gse}
            assert all(t.size > 0 and t.name.endswith(".gz") for t in files)
        members = str(len(files))
    else:
        assert data[:2] == (b"PK" if name.endswith(".xlsx") else b"\x1f\x8b")
        members = ""
    return dict(geo=gse, filename=name, bytes=str(len(data)), tar_members=members,
                sha256=hashlib.sha256(data).hexdigest(), https=url(gse, name))


def fingerprint(rows, files):
    h = hashlib.sha256()
    for record in rows + files:
        h.update(("\t".join(record[k] for k in sorted(record)) + "\n").encode())
    return h.hexdigest()


def check(rows, files):
    assert len(rows) == 164
    assert all(len({t[k] for t in rows}) == len(rows) for k in ("run", "gsm", "experiment"))
    assert {k: sum(t["geo"] == k for t in rows) for k in PROJECTS} == COUNTS
    assert sum(int(t["spots"]) for t in rows) == 9059563900
    assert sum(int(t["bases"]) for t in rows) == 1632366611031
    assert sum(int(t["fastq_bytes"]) for t in rows) == 1331082222467
    paths = []
    for t in rows:
        assert t["project"] == PROJECTS[t["geo"]] and t["join"] == "SRX+BioSample"
        assert t["strategy"] == "RNA-Seq"
        n = {"SINGLE": 1, "PAIRED": 2}[t["layout"]]
        links = t["fastq_https"].split(";")
        md5s = t["fastq_md5"].split(";")
        assert n == int(t["fastq_files"]) == len(links) == len(md5s)
        assert all(re.fullmatch("[0-9a-f]{32}", s) for s in md5s)
        for link in links:
            assert link.startswith("https://ftp.sra.ebi.ac.uk/vol1/fastq/")
            assert f"/{t['run']}/{t['run']}" in link and link.endswith(".fastq.gz")
        paths.extend(links)
    assert len(paths) == len(set(paths)) == 308
    assert set(PROJECTS) == {t["geo"] for t in files}
    assert len(files) == len({t["filename"] for t in files}) == 9
    assert sum(int(t["tar_members"] or 0) for t in files) == 22
    for f in files:
        assert f["https"] == url(f["geo"], f["filename"])
        assert int(f["bytes"]) > 0 and re.fullmatch("[a-f0-9]{64}", f["sha256"])
    assert fingerprint(rows, files) == TOKEN
    print("Verified 164 human runs across eight series, 308 FASTQ paths and nine GEO files.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--supplements", action="store_true")
    args = parser.parse_args()
    current = read("contrast-runs.tsv")
    supplements = read("contrast-files.tsv")
    check(current, supplements)
    if args.live:
        fresh = rebuild(geo.fetch)
        if current != fresh:
            raise SystemExit("GEO or ENA metadata have changed.")
        print("All linked run fields agree.")
    if args.supplements:
        for f in supplements:
            if inspect(geo.fetch(f["https"]), f["geo"], f["filename"], current) != f:
                raise SystemExit("Supplement differs from snapshot " + f["filename"])
        print("All GEO supplements match the checked digests.")
