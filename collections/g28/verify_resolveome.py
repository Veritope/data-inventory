"""Verify the GSE354912 library map. The offline checks need only Python 3.10+.
--live replays the GEO family, ENA run report, public SRA XML and GEO workbook.
--files DIR verifies the nine GEO supplements already present under DIR.
No FASTQ or SRA body is requested by this script.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re
import time
import xml.etree.ElementTree as ET
import zipfile

from verify_promoter_runs import fetch, FIELDS, one

ROOT = Path(__file__).resolve().parent
STUDY = "GSE354912"
PROJECT = "PRJNA1563310"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE354nnn/GSE354912/"
FAMILY = GEO + "soft/GSE354912_family.soft.gz"
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession="
       f"{PROJECT}&result=read_run&fields={FIELDS}&format=tsv")
LOOKUP = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id="
SRA = "https://sra-pub-run-odp.s3.amazonaws.com/sra/"
COUNTS = {"COLO320DM": 192, "COLO320HSR": 192, "KATOIII": 224,
          "NCI-H2170": 288, "SKGT2": 256, "SNU16": 215}
EMPTY = dict(zip(COUNTS, (42, 42, 53, 61, 70, 47)))


def read(name):
    with (ROOT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_file(data, record):
    assert len(data) == int(record["bytes"])
    assert hashlib.sha256(data).hexdigest() == record["sha256"], record["filename"]


def workbook(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        table = ET.fromstring(z.read("xl/worksheets/sheet1.xml")).find("{*}sheetData")
        rows = []
        for r in table:
            values = {}
            for cell in r:
                v = cell.findtext("{*}v")
                if v is not None:
                    assert cell.get("t") == "s"
                    values[re.sub("[0-9]+$", "", cell.get("r"))] = strings[int(v)]
            rows.append(values)
    header, *rows = rows
    assert [header[k] for k in "FJKLMNSTU"] == [
        "cell line", "batch", "well_id", "cell_id", "FACS_sorting_phenotype",
        "processed_sample_name", "processed data file", "Raw Data File R1", "Raw Data File R2"]
    assert len(rows) == len(set(q["N"] for q in rows)) == 1367
    assert all(q["D"] == "Homo sapiens" and q["C"] == "scRNA-seq" and q["P"] == "paired-end" for q in rows)
    mapping = {(q["T"], q["U"]): q for q in rows}
    assert len(mapping) == len(rows)
    return mapping


def family(data):
    text = gzip.decompress(data).decode("utf-8").replace("\r", "")
    samples = {}
    for part in text.split("^SAMPLE = ")[1:]:
        gsm = part.splitlines()[0]
        assert one(r"^!Sample_geo_accession = (.+)", part) == gsm
        assert one(r"^!Sample_organism_ch1 = (.+)", part) == "Homo sapiens"
        srx, = set(re.findall(r"\bSRX\d+\b", part))
        assert srx not in samples
        samples[srx] = {
            "gsm": gsm, "title": one(r"^!Sample_title = (.+)", part),
            "cell_line": one(r"^!Sample_characteristics_ch1 = cell line: (.+)", part),
            "batch": one(r"^!Sample_characteristics_ch1 = batch: (.+)", part),
            "biosample": one(r"^!Sample_relation = BioSample: .*?/(SAMN\d+)$", part)}
    assert set(q["gsm"] for q in samples.values()) == set(re.findall(r"^!Series_sample_id = (GSM\d+)", text, re.M))
    assert len(samples) == 26
    return samples


def derive(routes, files, get):
    samples = family(get(FAMILY))
    book, = [f for f in files if f["filename"].endswith(".xlsx")]
    data = get(book["https"])
    check_file(data, book)
    match = workbook(data)
    ena = list(csv.DictReader(io.StringIO(get(ENA).decode()), delimiter="\t"))
    runs = {q["run_accession"]: q for q in ena}
    assert len(runs) == len(ena) == len(match)
    result = []
    for route in routes:
        srx = route["srx"]
        geo = samples.pop(srx)
        root = ET.fromstring(get(route["efetch"]))
        expt, = root.findall(".//EXPERIMENT")
        assert expt.get("accession") == srx and expt.find("STUDY_REF").get("accession") == "SRP756848"
        assert expt.findtext(".//LIBRARY_NAME") == geo["gsm"]
        assert expt.findtext(".//LIBRARY_STRATEGY") == "RNA-Seq"
        assert root.find(".//SAMPLE").get("alias") == geo["gsm"]
        assert root.findtext(".//SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']") == geo["biosample"]
        assert root.findtext(".//STUDY/IDENTIFIERS/EXTERNAL_ID[@namespace='BioProject']") == PROJECT
        entries = root.findall(".//RUN")
        assert len(entries) == int(route["libraries"])
        for item in entries:
            run = item.get("accession")
            assert item.get("is_public") == item.get("load_done") == "true"
            assert item.find("EXPERIMENT_REF").get("accession") == srx
            parts = item.findall(".//SRAFile")
            norm, = [x for x in parts if x.get("semantic_name") == "SRA Normalized"]
            assert norm.get("filename") == run
            a, b = sorted([x.attrib for x in parts if x.get("semantic_name") == "fastq"],
                          key=lambda x: x["filename"])
            q = match.pop((a["filename"], b["filename"]))
            e = runs.pop(run)
            assert e["study_accession"] == PROJECT and e["secondary_study_accession"] == "SRP756848"
            assert e["experiment_accession"] == srx and e["sample_accession"] == geo["biosample"]
            assert e["library_layout"] == "PAIRED" and e["library_strategy"] == "RNA-Seq"
            assert e["sample_title"] == geo["title"] and e["library_source"] == "TRANSCRIPTOMIC SINGLE CELL"
            assert q["F"] == geo["cell_line"] and q["J"] == geo["batch"], (srx, q["J"], geo)
            result.append(dict(
                run=run, srx=srx, **geo, well=q["K"], cell_id=q["L"], sort=q.get("M", ""),
                sample=q["N"], workbook_rds=(STUDY + "_" + q["S"]) if q.get("S") else "",
                r1=a["filename"], r1_md5=a["md5"], r2=b["filename"], r2_md5=b["md5"],
                spots=item.get("total_spots"), bases=item.get("total_bases"),
                ena_spots=e["read_count"], ena_bases=e["base_count"],
                ena_fastq_bytes=e["fastq_bytes"], ena_fastq_md5=e["fastq_md5"], ena_fastq_ftp=e["fastq_ftp"],
                sra_bytes=norm.get("size"), sra_md5=norm.get("md5"), sra_https=norm.get("url")))
    assert not match and not samples and not runs
    return sorted(result, key=lambda q: q["run"])


def check(rows, routes, files):
    assert len(files) == len({q["filename"] for q in files}) == 9
    for f in files:
        assert f["https"] == GEO + "suppl/" + f["filename"]
        assert int(f["bytes"]) > 0 and re.fullmatch(r"[a-f0-9]{64}", f["sha256"])
    assert len(rows) == 1367 and len(routes) == 26
    assert len({r["efetch"] for r in routes}) == len({r["srx"] for r in routes}) == 26
    assert Counter(q["srx"] for q in rows) == {r["srx"]: int(r["libraries"]) for r in routes}
    for route in routes:
        assert re.fullmatch(r"SRX\d+", route["srx"]) and route["uid"].isdigit()
        assert route["efetch"] == LOOKUP + route["uid"] + "&retmode=xml"
        assert re.fullmatch(r"[a-f0-9]{64}", route["xml_sha256"])
    for field in ["run", "sample", "r1", "r2", "sra_https"]:
        assert len({q[field] for q in rows}) == len(rows), field
    assert len({(q["batch"], q["well"]) for q in rows}) == len(rows)
    assert len({(q["srx"], q["gsm"], q["biosample"], q["title"]) for q in rows}) == 26
    assert len({q["gsm"] for q in rows}) == len({q["biosample"] for q in rows}) == 26
    assert {q["workbook_rds"] for q in rows if q["workbook_rds"]} == {
        f["filename"] for f in files if f["filename"].endswith(".rds")}
    assert Counter(q["cell_line"] for q in rows) == COUNTS
    assert Counter(q["cell_line"] for q in rows if not q["workbook_rds"]) == {"SKGT2": 128}
    zeros = []
    for q in rows:
        assert q["sample"].startswith(q["batch"] + "-" + q["well"] + "-")
        assert q["r1"].startswith((q["sample"] + "_S", q["sample"] + "-_S"))
        assert q["r1"].replace("_R1_", "_R2_") == q["r2"]
        assert q["sort"] in ("Low", "Med", "High", "")
        assert re.fullmatch(r"SRR\d+", q["run"]) and re.fullmatch(r"[A-P]([1-9]|1\d|2[0-4])", q["well"])
        assert q["sra_https"] == SRA + q["run"] + "/" + q["run"]
        assert int(q["sra_bytes"]) > 0 and 0 < int(q["spots"]) < int(q["bases"])
        for field in ("r1_md5", "r2_md5", "sra_md5"):
            assert re.fullmatch(r"[a-f0-9]{32}", q[field])
        if q["ena_spots"] == "0":
            assert q["ena_bases"] == "0" and not any(q["ena_fastq_" + k] for k in ["md5", "ftp", "bytes"])
            zeros.append(q)
        else:
            assert q["ena_spots"] == q["spots"] and q["ena_bases"] == q["bases"]
            for key in ("md5", "ftp", "bytes"):
                a, b = q["ena_fastq_" + key].split(";")
                for i, val in enumerate([a, b], 1):
                    if key == "md5":
                        assert re.fullmatch(r"[0-9a-f]{32}", val)
                    elif key == "ftp":
                        assert val.startswith("ftp.sra.ebi.ac.uk/") and val.endswith(f"/{q['run']}_{i}.fastq.gz")
                    else:
                        assert int(val) > 0
    assert Counter(q["cell_line"] for q in zeros) == EMPTY
    for data, expected in [(rows, (251057198, 25580481772, 9331902087)), (zeros, (57584225, 5864830974, 2129319127))]:
        assert tuple(sum(int(q[k]) for q in data) for k in ("spots", "bases", "sra_bytes")) == expected
    print(f"Verified {len(rows):,} RNA library links across {len(routes)} experiments. "
          f"{len(zeros)} have positive SRA spots and zero ENA reads in this snapshot.")


def parse_rds(path):
    # Import optional readers only for --rds. Handle masked or floating-point R factor codes.
    import numpy as np
    import pandas as pd
    import rdata
    from rdata.conversion._conversion import DEFAULT_CLASS_MAP
    import warnings

    def factor(obj, attrs, ordered=False):
        levels = list(attrs["levels"])
        codes = np.asarray(np.ma.asarray(obj).filled(-1), dtype=float)
        use = np.isfinite(codes) & (codes > 0)
        assert (codes[use].astype(int) == codes[use]).all() and max(codes[use], default=0) <= len(levels)
        return pd.Categorical.from_codes(np.where(use, codes, 0).astype(int) - 1,
                                         categories=levels, ordered=ordered)

    ctors = {**DEFAULT_CLASS_MAP, "factor": factor, "ordered": lambda o, a: factor(o, a, True)}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        t = rdata.read_rds(path, constructor_dict=ctors)
    matrix = t.assays["RNA"].counts
    metadata = vars(t)["meta.data"]
    genes, labels = matrix.Dimnames
    assert np.array_equal(labels, metadata.barcodes.to_numpy())
    assert tuple(matrix.Dim) == (len(set(genes)), len(set(labels)))
    for k, (barcode, depth) in enumerate(zip(labels, metadata.mean_coverage), 1):
        yield dict(assay_column=str(k), rna_barcode=str(barcode),
                   has_mean_coverage=str(int(pd.notna(depth))), rna_genes=str(len(genes)))


def barcode_map(rows, tables):
    mapping = {q["sample"].replace("-", "."): q for q in rows}
    assert len(mapping) == len(rows)
    out = []
    for f, entries in sorted(tables.items()):
        for t in entries:
            name = t["rna_barcode"]
            key = name.removesuffix(".")
            q = mapping.pop(key)
            assert name == key + ("." if q["batch"] == "AAG7YVWM5" else "")
            assert q["workbook_rds"] == f
            out.append(dict(run=q["run"], filename=f, **t))
    return sorted(out, key=lambda x: x["run"])


def check_columns(rows, files, columns):
    tables = {f["filename"]: [] for f in files if f["filename"].endswith(".rds")}
    for rec in columns:
        tables[rec["filename"]].append({k: v for k, v in rec.items() if k not in ("run", "filename")})
        assert rec["has_mean_coverage"] in ("0", "1")
    assert len(columns) == 1042 and sum(int(t["has_mean_coverage"]) for t in columns) == 1002
    assert barcode_map(rows, tables) == columns
    for group in tables.values():
        assert len({x["rna_genes"] for x in group}) == 1
        assert sorted(int(x["assay_column"]) for x in group) == list(range(1, len(group) + 1))
    available = {x["run"] for x in columns}
    assert sum(t["ena_spots"] == "0" and t["run"] in available for t in rows) == 224
    print(f"Matched {len(columns):,} processed RNA columns across eight RDS files.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--live", action="store_true")
    ap.add_argument("--files", type=Path)
    ap.add_argument("--rds", action="store_true", help="Replay the assay column map from --files using rdata 1.1.0.")
    args = ap.parse_args()
    if args.rds and not args.files:
        ap.error("--rds needs --files DIR")
    rows, routes, files = [read("resolveome-" + name + ".tsv") for name in ("runs", "experiments", "files")]
    check(rows, routes, files)
    columns = read("resolveome-columns.tsv")
    check_columns(rows, files, columns)
    if args.files:
        for f in files:
            check_file((args.files / f["filename"]).read_bytes(), f)
        print("All nine supplement hashes agree.")
    if args.rds:
        recovered = barcode_map(rows, {f["filename"]: parse_rds(args.files / f["filename"])
                                       for f in files if f["filename"].endswith(".rds")})
        assert recovered == columns
        print("All processed RNA barcodes and column indices agree.")
    if args.live:
        def get(url):
            if url.startswith(LOOKUP):
                time.sleep(0.6)
            return fetch(url)
        fresh = derive(routes, files, get)
        if fresh != rows:
            raise SystemExit("Live metadata changed. Check refreshed ENA fields and file identities before using.")
        print("All library fields agree with the current public metadata.")
