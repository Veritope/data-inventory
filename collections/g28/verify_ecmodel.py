"""Check the ecDNA model crosswalk offline. Supply --files DIR to check local downloads too.

The FASTQ digests are as listed by ENA. No sequencing data or participant identifiers
are needed for default validation. Download provenance and units are in README.md.
"""
from collections import Counter, defaultdict
import argparse
import csv
import hashlib
from pathlib import Path
import re
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
ACCESSIONS = {
    "PRJNA1259562": ("SRP583433", 7, 1251034136),
    "PRJNA1472115": ("SRP704672", 8, 2599961070),
    "PRJEB113036": ("ERP193462", 10, 1506111816),
}
ARTICLES = {"PMC12830899": "41422275", "PMC13547322": "42702596",
            "PMC13402033": "41506267", "PMC13550473": "42706270"}


def read(label):
    with (ROOT / ("ecmodel-" + label + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def unique(rows, key):
    lookup = {r[key]: r for r in rows}
    assert len(lookup) == len(rows) and all(lookup)
    return lookup


def validate(archive=None):
    runs = unique(read("runs"), "run")
    sources = read("sources")
    fastq = read("fastq")
    tables = unique(read("processed"), "filename")
    files = unique(read("publications"), "filename")
    members = read("members")
    sheets = read("worksheets")
    assert len(runs) == 25 and len(fastq) == 50 and len(tables) == 14
    assert len(files) == 27 and len(sources) == 6
    assert len(unique(runs.values(), "experiment")) == 25
    assert len(unique(fastq, "https")) == 50
    for p, (study, count, spots) in ACCESSIONS.items():
        subset = [r for r in runs.values() if r["project"] == p]
        assert len(subset) == count and {r["study"] for r in subset} == {study}
        assert sum(int(r["ena_read_count"]) for r in subset) == spots
        assert {r["role"] for r in sources if r["project"] == p} == {
            "ena", "sdrf" if p == "PRJEB113036" else "sra"}
    pairs = defaultdict(set)
    links = set()
    for run, r in runs.items():
        assert r["layout"] == "PAIRED"
        mates = [f for f in fastq if f["run"] == run]
        assert len(mates) == 2 and {f["mate"] for f in mates} == {"1", "2"}
        for f in mates:
            assert f["https"].startswith("https://ftp.sra.ebi.ac.uk/vol1/fastq/")
            assert f["https"].endswith("/" + run + "/" + run + "_" + f["mate"] + ".fastq.gz")
            assert int(f["bytes"]) > 0 and re.fullmatch("[0-9a-f]{32}", f["md5"])
        n = int(r["ena_read_count"])
        if r["project"] == "PRJEB113036":
            assert r["strategy"] == "AMPLICON" and int(r["ena_bases"]) == 76*n
            assert not r["sra_bases"] and not r["sra_read_lengths"]
            for name in r["processed_files"].split(";"):
                links.add((name, run))
        else:
            dims = list(map(int, r["sra_read_lengths"].split(",")))
            assert n * sum(dims) == int(r["sra_bases"])
            delta = sum(dims)*n - int(r["ena_bases"])
            if r["strategy"] == "ATAC-seq":
                assert len(dims) == 3 and dims[1] == 24 and delta == 24*n
            else:
                assert len(dims) == 2 and delta == 0
            if r["project"] == "PRJNA1472115":
                pairs[r["biosample"], r["model_label"]].add(r["strategy"])
            else:
                assert r["strategy"] == "Hi-C"
    assert len(pairs) == 4 and all(v == {"RNA-Seq", "ATAC-seq"} for v in pairs.values())
    assert len(links) == 12
    assert links == {(name, s) for name, r in tables.items() if name.endswith(".csv")
                     for s in r["runs"].split(";")}
    for name, t in tables.items():
        if name.endswith(".csv"):
            assert 0 < int(t["distinct_BC"]) <= int(t["data_rows"])
            assert "BC" in t["columns"].split(",")
    h = tables["Fig2_H2170_clones.csv"]
    assert (h["data_rows"], h["distinct_BC"], h["distinct_clone"]) == ("5090", "5078", "21")
    assert {r["pmc"]: r["pmid"] for r in files.values()} == ARTICLES
    assert Counter(r["pmc"] for r in files.values()) == {
        "PMC12830899": 12, "PMC13547322": 9, "PMC13402033": 5, "PMC13550473": 1}
    for name, r in files.items():
        assert r["https"] == "https://pmc-oa-opendata.s3.amazonaws.com/" + r["pmc"] + ".1/" + name
        assert r["doi"].startswith("10.") and re.fullmatch(r"[0-9a-f]{32}(-[0-9]+)?", r["etag"])
    blobs = {(x["archive"], x["member"]): x for x in members}
    assert len(blobs) == len(members) and {k for k, v in blobs} == {k for k in files if k.endswith(".zip")}
    group = defaultdict(list)
    for row in sheets:
        name = row["filename"]
        assert name in files and int(row["xml_rows"]) >= 0
        if row["member"]:
            assert (name, row["member"]) in blobs
        else:
            assert name.endswith(".xlsx")
        group[name, row["member"]].append(int(row["ordinal"]))
    assert all((name, "") in group for name in files if name.endswith(".xlsx"))
    assert all(v == list(range(1, len(v)+1)) for v in group.values())
    for r in list(tables.values()) + sources + list(files.values()):
        assert r["https"].startswith("https://") and int(r["bytes"]) > 0
        assert re.fullmatch("[0-9a-f]{64}", r["sha256"])
    for (name, member), r in blobs.items():
        assert re.fullmatch("[0-9a-f]{64}", r["sha256"]) and int(r["expanded_bytes"]) >= 0
    matched = 0
    if archive is not None:
        for name, row in {**tables, **files}.items():
            assert Path(name).name == name
            path = archive / name
            if not path.is_file():
                continue
            assert path.stat().st_size == int(row["bytes"]), name
            with path.open("rb") as f:
                assert digest(f) == row["sha256"], name
            if name.endswith(".zip"):
                with ZipFile(path) as z:
                    for (src, member), q in blobs.items():
                        if src == name:
                            assert z.getinfo(member).file_size == int(q["expanded_bytes"])
                            with z.open(member) as f:
                                assert digest(f) == q["sha256"], member
            matched += 1
        if matched < 1:
            raise ValueError("No files found under their source names")
    print(len(runs), "runs,", len(fastq), "listed FASTQs,", len(tables), "processed and metadata files,",
          len(files), "supplements,", len(sheets), "worksheets,", matched, "local source files rehashed")


def digest(f):
    sha = hashlib.sha256()
    for chunk in iter(lambda: f.read(1024*1024), b""):
        sha.update(chunk)
    return sha.hexdigest()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable the checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--files", type=Path)
    validate(parser.parse_args().files)
