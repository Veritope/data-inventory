"""Recheck the GEO start-site supplemental files without fetching the sequencing runs."""
import argparse
import collections
import csv
import gzip
import hashlib
import io
import re
from pathlib import Path
from urllib.parse import unquote
from urllib.request import Request, urlopen


HERE = Path(__file__).resolve().parent
TOTALS = {
    "GSE88257": (15, 66505917),
    "GSE263449": (9, 33999344),
    "GSE290597": (4, 6741819),
    "GSE294673": (27, 184358034),
}


def read(folder, file):
    with (folder / file).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def check(folder=HERE):
    rows = read(folder, "start-files.tsv")
    runs = read(folder, "promoter-runs.tsv")
    ids = {(r["geo"], r["gsm"]) for r in runs}
    assert len(rows) == len({v["url"] for v in rows}) == len({v["file"] for v in rows}) == 55
    assert {v["geo"] for v in rows} == set(TOTALS)
    for v in rows:
        g, s = v["geo"], v["sample"]
        assert s == g or (g, s) in ids, s
        kind = "series" if s == g else "samples"
        root = "https://ftp.ncbi.nlm.nih.gov/geo/"
        assert v["source"] == f"{root}series/{g[:-3]}nnn/{g}/soft/{g}_family.soft.gz"
        assert v["url"].startswith(f"{root}{kind}/{s[:-3]}nnn/{s}/suppl/")
        assert v["file"] == unquote(v["url"].split("/")[-1])
        assert v["file"].startswith(s + "_") and "/" not in v["file"] and int(v["bytes"]) > 0
        for name in ["sha256", "source_sha256"]:
            assert re.fullmatch("[0-9a-f]{64}", v[name])
        assert v["utc"].startswith("2026-12-28T")
    for g, (n, size) in TOTALS.items():
        block = [v for v in rows if v["geo"] == g]
        assert len(block) == n and sum(int(v["bytes"]) for v in block) == size
        assert len({v["source_sha256"] for v in block}) == 1
        if g != "GSE263449":
            assert {v["sample"] for v in block} - {g} == {s for study, s in ids if study == g}
    ramps = [v["file"] for v in rows if v["geo"] == "GSE88257"]
    assert sum("GRCh38.bigWig" in s for s in ramps) == 8 and not any("hg19" in s for s in ramps)
    assert all("results_uniq_" in r["file"] for r in rows if r["geo"] == "GSE263449")
    assert sum("denovo.removed.gtf.gz" in r["file"] for r in rows) == 3
    return rows


def verify(rows, directory=None):
    def get(url):
        if directory:
            return (directory / unquote(url.split("/")[-1])).read_bytes()
        with urlopen(Request(url, headers={"User-Agent": "G28 public GEO file verification"}), timeout=180) as f:
            assert f.status == 200
            return f.read()

    for g in TOTALS:
        block = [v for v in rows if v["geo"] == g]
        raw = get(block[0]["source"])
        assert hashlib.sha256(raw).hexdigest() == block[0]["source_sha256"], g
        links = set()
        current = g
        for line in gzip.decompress(raw).decode("utf-8", "replace").splitlines():
            if line.startswith("^SAMPLE = "):
                current = line.split()[-1]
            if "_supplementary_file" in line and "ftp.ncbi.nlm.nih.gov/geo/" in line:
                url = line.split(" = ", 1)[1].replace("ftp://", "https://").strip()
                links.add((current, url))
        for v in block:
            assert (v["sample"], v["url"]) in links, v["file"]
            content = get(v["url"])
            assert len(content) == int(v["bytes"])
            assert hashlib.sha256(content).hexdigest() == v["sha256"], v["file"]
            if v["file"].endswith(".gz"):
                with gzip.GzipFile(fileobj=io.BytesIO(content)) as f:
                    first = f.readline().rstrip()
                    if not first and v["file"].endswith("_README.txt.gz"):
                        first = next((line.strip() for line in f if line.strip()), b"")
                    assert first
                    if g == "GSE294673":
                        assert first == b",chr,pos,strand,ref_base,softclip_bases,Count,Softclip_size,COMMENT"
                    if g == "GSE263449":
                        assert b"chr\tstart\tend\tstrand" in first
                    while f.read(1 << 20):
                        pass
            else:
                assert v["file"].endswith(".bigWig") and int.from_bytes(content[:4], "little") == 0x888FFC26
        print(g, len(block), "full files verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run without -O to retain the assertions.")
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--live", action="store_true")
    group.add_argument("--cache", type=Path, help="Local flat directory of GEO files, including the four family SOFT files")
    args = parser.parse_args()
    selection = check()
    if args.live or args.cache:
        verify(selection, args.cache)
    print("Checked", len(selection), "file records in", len(TOTALS), "series.")
