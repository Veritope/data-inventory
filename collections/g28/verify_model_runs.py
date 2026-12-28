"""Recheck colorectal model runs, GEO supplements and the GSE280041 replicate map.
No network by default. Use --live for GEO family and ENA metadata. Use --files DIR
to check the contents of locally downloaded supplements and both transcript matrices.
"""
import argparse
import csv
from collections import Counter, defaultdict
import gzip
import hashlib
from pathlib import Path
import re
import tarfile

import verify_promoter_runs as geo

ROOT = Path(__file__).resolve().parent
PROJECTS = {
    'GSE184566': 'PRJNA765041', 'GSE216379': 'PRJNA893370',
    'GSE216380': 'PRJNA893371', 'GSE216381': 'PRJNA893372',
    'GSE219418': 'PRJNA30709', 'GSE249656': 'PRJNA1049897',
    'GSE275702': 'PRJNA1152593', 'GSE280041': 'PRJNA1176011',
    'GSE308712': 'PRJNA1332584', 'GSE348203': 'PRJNA1532994'}
COUNTS = dict(zip(PROJECTS, [1, 63, 29, 24, 4, 8, 20, 156, 12, 9]))
SAMPLES = dict(COUNTS, GSE219418=2, GSE280041=104)
PAIRS = 'GSE280041'
TOKEN = '61800b521ce5f02ee6b355e54537a22e58e2827471c1e8130db482b38a0d36f8'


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
                row = {k: x for k, x in item.items()
                               if k not in ("title", "run_project") and not k.startswith("ncbi_")}
                if gse == PAIRS:
                    m = re.fullmatch(r"(pb|ilmn)_(.+)_rep([12])", item["title"])
                    assay = {"pb": "PacBio", "ilmn": "Illumina"}[m[1]]
                    row.update(line=m[2], rep=m[3], assay=assay)
                else:
                    row.update(line="", rep="", assay="")
                row["join"] = row.pop("join")
                output.append(row)
    finally:
        for gse in PROJECTS:
            del geo.STUDIES[gse]
    return output


def url(gse, name):
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/{name}"


def digest(f):
    h = hashlib.sha256()
    for chunk in iter(lambda: f.read(1 << 20), b""):
        h.update(chunk)
    return h.hexdigest()


def inspect(path, gse, runs):
    name = path.name
    parts = []
    with path.open("rb") as f:
        sha = digest(f)
    if name.endswith(".tar"):
        with tarfile.open(path) as arc:
            for entry in arc:
                if not entry.isfile():
                    continue
                assert entry.size > 0 and Path(entry.name).name == entry.name
                m = re.fullmatch(r"(GSM\d+)_(.*)", entry.name)
                assert m
                with arc.extractfile(entry) as h:
                    token = digest(h)
                parts.append(dict(geo=gse, filename=name, gsm=m[1], member=entry.name,
                                  bytes=str(entry.size), sha256=token))
        assert len(set(t["member"] for t in parts)) == len(parts)
        if gse == PAIRS:
            linked = {t["gsm"]: t["line"] + "_" + t["rep"] for t in runs
                      if t["geo"] == PAIRS and t["assay"] == "Illumina"}
            assert len(linked) == len(parts) == 52
            for p in parts:
                assert p["member"] == f"{p['gsm']}_{linked[p['gsm']]}.MPAQT.SR.tsv.gz"
        else:
            n = {"GSE249656": 2, "GSE219418": 3}.get(gse, 1)
            assert Counter(t["gsm"] for t in parts) == {
                t["gsm"]: n for t in runs if t["geo"] == gse}
        if gse == "GSE249656":
            assert all(p["member"].endswith(("_minus.bw", "_plus.bw")) for p in parts)
            assert len({p["member"].rsplit("_", 1)[0] for p in parts}) == 8
    else:
        assert name.endswith(".gz")
        with gzip.open(path, "rb") as f:
            assert f.read(1)
            while f.read(1 << 20):
                pass
    return dict(geo=gse, filename=name, bytes=str(path.stat().st_size),
                tar_members=str(len(parts)) if parts else "", sha256=sha,
                https=url(gse, name)), parts


def pair_index(path, rows, members):
    inputs = defaultdict(list)
    for r in rows:
        if r["geo"] == PAIRS:
            inputs[r["line"] + "_" + r["rep"]].append(r)
    columns = defaultdict(list)
    with gzip.open(path / (PAIRS + "_counts_transcript.txt.gz"), "rt") as f:
        names = next(f).rstrip().split("\t")
        assert names[:2] == ["TXNAME", "GENEID"]
        for name in names[2:]:
            m = re.fullmatch(r"[^.]+\.(.*)\.flnc\.sorted", name)
            columns[m[1]].append(name)
    with gzip.open(path / (PAIRS + "_c2l2.counts_transcript.processed.csv.gz"), "rt") as f:
        processed = next(f).strip().split(",")
        assert processed[0] == "transcript_id"
    assert set(inputs) == set(columns) == set(processed[1:])
    assert len(inputs) == 52 and len(processed) == 53 and len(set(names)) == 106
    parts = {r["gsm"]: r["member"] for r in members if r["geo"] == PAIRS}
    out = []
    for key in sorted(columns):
        rows = inputs[key]
        short, = [r for r in rows if r["assay"] == "Illumina"]
        long = [r for r in rows if r["assay"] == "PacBio"]
        assert len(long) == len(columns[key]) == 2
        assert long[0]["gsm"] == long[1]["gsm"]
        assert long[0]["experiment"] == long[1]["experiment"]
        out.append(dict(line=short["line"], replicate=short["rep"], matrix_label=key,
                        short_gsm=short["gsm"], short_run=short["run"],
                        short_member=parts[short["gsm"]], long_gsm=long[0]["gsm"],
                        long_runs=";".join(sorted(r["run"] for r in long)),
                        long_columns=";".join(sorted(columns[key]))))
    return out


def verify_sum(path, pairs):
    """Verify all processed transcript values against the two technical columns."""
    with gzip.open(path / (PAIRS + "_c2l2.counts_transcript.processed.csv.gz"), "rt") as f:
        labels = next(f).strip().split(",")[1:]
        target = {}
        for line in f:
            name, values = line.rstrip().split(",", 1)
            assert name not in target
            target[name] = values
    lookup = {t["matrix_label"]: t["long_columns"].split(";") for t in pairs}
    seen = set()
    maximum = 0.
    count = 0
    with gzip.open(path / (PAIRS + "_counts_transcript.txt.gz"), "rt") as f:
        head = next(f).rstrip().split("\t")[2:]
        index = [[head.index(n) for n in lookup[t]] for t in labels]
        for line in f:
            name, _, vals = line.rstrip().split("\t", 2)
            assert name not in seen
            seen.add(name)
            if name not in target:
                continue
            data = list(map(float, vals.split("\t")))
            expected = list(map(float, target.pop(name).split(",")))
            assert len(data) == 104 and len(expected) == 52
            for value, (a, b) in zip(expected, index):
                delta = abs(data[a] + data[b] - value)
                assert 0 <= delta < 1e-7, (name, a, b, delta)
                maximum = max(maximum, delta)
                count += 1
    assert not target and count == 100965 * 52 and len(seen) == 263072
    print(f"Verified {count:,} individual values, maximum error {maximum:.4g}.")


def fingerprint(*args):
    h = hashlib.sha256()
    for table in args:
        for record in table:
            h.update(("\t".join(record[k] for k in sorted(record)) + "\n").encode())
    return h.hexdigest()


def check(rows, files, members, pairs):
    assert len({t["run"] for t in rows}) == len(rows) == 326
    assert all(len({t[k] for t in rows}) == 272 for k in ("gsm", "experiment"))
    assert Counter(t["geo"] for t in rows) == COUNTS
    assert {k: len({t["gsm"] for t in rows if t["geo"] == k}) for k in PROJECTS} == SAMPLES
    assert sum(int(t["spots"]) for t in rows) == 10936945494
    assert sum(int(t["bases"]) for t in rows) == 3288446899959
    assert sum(int(t["fastq_bytes"]) for t in rows) == 1419322456080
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
    assert len(paths) == len(set(paths)) == 544
    assert set(PROJECTS) == {t["geo"] for t in files}
    assert len(files) == len({t["filename"] for t in files}) == 14
    assert sum(int(x["bytes"]) for x in files) == 851775158
    assert sum(int(x["tar_members"] or 0) for x in files) == len(members) == 95
    assert len({x["member"] for x in members}) == 95
    for f in files:
        assert f["https"] == url(f["geo"], f["filename"])
        assert int(f["bytes"]) > 0 and re.fullmatch("[a-f0-9]{64}", f["sha256"])
    for t in members:
        assert t["gsm"] in {r["gsm"] for r in rows if r["geo"] == t["geo"]}
        assert re.fullmatch("[a-f0-9]{64}", t["sha256"]) and int(t["bytes"]) > 0
    assert len(pairs) == 52 and len({t["line"] for t in pairs}) == 26
    assert len({t["matrix_label"] for t in pairs}) == 52
    for t in pairs:
        assert t["replicate"] in ("1", "2")
        for name, runs in [("short_gsm", [t["short_run"]]),
                           ("long_gsm", t["long_runs"].split(";"))]:
            assert set(runs) == {r["run"] for r in rows if r["gsm"] == t[name]}
    assert fingerprint(rows, files, members, pairs) == TOKEN
    print("Verified 326 runs, 544 FASTQ paths, 14 files, 95 members and 52 replicate labels.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--files", type=Path)
    args = parser.parse_args()
    current, supplements, parts, labels = [read(x + ".tsv") for x in (
        "model-runs", "model-files", "model-members", "c2l2")]
    check(current, supplements, parts, labels)
    if args.live:
        if current != rebuild(geo.fetch):
            raise SystemExit("GEO or ENA metadata have changed.")
        print("All linked run fields agree.")
    if args.files:
        linked = []
        for f in supplements:
            verified, table = inspect(args.files / f["filename"], f["geo"], current)
            if verified != f:
                raise SystemExit("Supplement differs from snapshot " + f["filename"])
            linked.extend(table)
        assert linked == parts and labels == pair_index(args.files, current, parts)
        verify_sum(args.files, labels)
