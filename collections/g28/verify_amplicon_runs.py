"""Check 38 public runs across five GEO series and 52 RNA or HiChIP archive members.
Run --live to repeat metadata joins, or --files /path/to/directory to verify the five
original GEO series downloads including both TARs. No raw FASTQs are downloaded.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re
import tarfile
import time

from verify_promoter_runs import FIELDS, fetch

ROOT = Path(__file__).resolve().parent
PANEL = {
    "GSE293274": ("PRJNA1243468", "SRP574032", "GRCh38", 2, 258447, 3379119792),
    "GSE293273": ("PRJNA1243469", "SRP574030", "GRCh38", 2, 1145392169, 121901416123),
    "GSE247056": ("PRJNA1036170", "SRP470345", "hg19", 4, 118783377, 35872579854),
    "GSE228246": ("PRJNA949128", "SRP429469", "hg19", 24, 1362780487, 206075161610),
    "GSE287607": ("PRJNA1213808", "SRP558794", "GRCh38", 6, 165362088, 49608626400),
}


def read(tag):
    with (ROOT / f"amplicon-{tag}.tsv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def family(gse):
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/soft/{gse}_family.soft.gz"


def report(prj):
    return ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=" + prj
            + "&result=read_run&fields=" + FIELDS + "&format=tsv")


def geo(gse, content):
    project, study, assembly, count, _, _ = PANEL[gse]
    text = gzip.decompress(content).decode("utf-8").replace("\r", "")
    assert f"^SERIES = {gse}\n" in text and f"/bioproject/{project}" in text
    url, = re.findall(r"^!Series_supplementary_file = (\S+)", text, re.M)
    parts = {}
    for chunk in text.split("^SAMPLE = ")[1:]:
        gsm = chunk.splitlines()[0].strip()
        title, = re.findall(r"^!Sample_title = (.*)$", chunk, re.M)
        assert "!Sample_taxid_ch1 = 9606\n" in chunk and re.fullmatch("GSM[0-9]+", gsm)
        accession, = re.findall(r"^!Sample_relation = SRA: .+?(SRX\d+)\s*$", chunk, re.M)
        biosample, = re.findall(r"^!Sample_relation = BioSample: .+?(SAMN\d+)\s*$", chunk, re.M)
        assert accession not in parts
        assert f"Assembly: {assembly}" in chunk
        names = re.findall(r"^!Sample_supplementary_file_\d+ = ftp://\S+/([^/\s]+)", chunk, re.M)
        assert all(p.startswith(gsm + "_") for p in names)
        parts[accession] = dict(gsm=gsm, sample=title, biosample=biosample, members=";".join(sorted(names)))
    assert len(parts) == count
    return parts, url.replace("ftp://", "https://")


def join(get):
    records, urls = [], {}
    for gse, (prj, study, assembly, *_rest) in PANEL.items():
        samples, urls[gse] = geo(gse, get(family(gse)))
        source = get(report(prj))
        for item in csv.DictReader(io.StringIO(source.decode("utf-8")), delimiter="\t"):
            srx = item["experiment_accession"]
            meta = samples.pop(srx)
            assert meta["biosample"] == item["sample_accession"] and item["study_accession"] == prj
            assert item["secondary_study_accession"] == study
            records.append(dict(series=gse, project=prj, study=study, assembly=assembly, **meta,
                                srx=srx, run=item["run_accession"], ena_sample=item["sample_title"],
                                strategy=item["library_strategy"], source=item["library_source"],
                                selection=item["library_selection"], layout=item["library_layout"],
                                spots=item["read_count"], bases=item["base_count"], fastq_bytes=item["fastq_bytes"],
                                fastq_md5=item["fastq_md5"], fastq_ftp=item["fastq_ftp"]))
        assert not samples
    return sorted(records, key=lambda t: (t["series"], t["gsm"])), urls


def archived(folder, files):
    result = []
    for info in files:
        src = folder / info["file"]
        assert src.stat().st_size == int(info["bytes"])
        with src.open("rb") as handle:
            assert hashlib.file_digest(handle, "sha256").hexdigest() == info["sha256"]
        if src.suffix != ".tar":
            continue
        with tarfile.open(src) as tar:
            for obj in tar:
                if obj.isdir():
                    continue
                assert obj.isfile() and obj.name.endswith(".gz") and Path(obj.name).name == obj.name
                member = tar.extractfile(obj).read()
                assert len(member) == obj.size and re.match("GSM[0-9]+_", obj.name)
                content = gzip.decompress(member)
                assert len(content) >= 10
                result.append(dict(series=info["series"], gsm=obj.name.split("_")[0], name=obj.name,
                                   bytes=str(len(member)), lines=str(len(content.splitlines())),
                                   sha256=hashlib.sha256(member).hexdigest()))
    return sorted(result, key=lambda t: t["name"])


def check(runs, files, members):
    for field in ["run", "srx", "gsm", "biosample"]:
        assert len({r[field] for r in runs}) == 38
    assert len(files) == len({r["file"] for r in files}) == 5
    assert {r["series"] for r in files} == set(PANEL)
    assert len(members) == len({r["name"] for r in members}) == 52
    assert Counter(r["series"] for r in members) == {"GSE247056": 4, "GSE228246": 48}
    index = {m["name"]: m for m in members}
    for tag, (prj, study, asm, n, spot_total, base_total) in PANEL.items():
        sub = [r for r in runs if r["series"] == tag]
        assert len(sub) == n and sum(int(r["spots"]) for r in sub) == spot_total
        assert sum(int(r["bases"]) for r in sub) == base_total
        assert all((r["project"], r["study"], r["assembly"]) == (prj, study, asm) for r in sub)
    for item in [*members, *files]:
        assert int(item["bytes"]) > 0 and re.fullmatch("[0-9a-f]{64}", item["sha256"])
    for item in files:
        tag = item["series"]
        assert item["family"] == family(tag) and item["ena"] == report(PANEL[tag][0])
        assert item["url"] == family(tag).split("/soft/")[0] + "/suppl/" + item["file"]
    assert len([r for r in runs if "2170" in r["sample"]]) == 20
    for row in runs:
        assert re.fullmatch("SRR[0-9]+", row["run"]) and re.fullmatch("SRX[0-9]+", row["srx"])
        assert re.fullmatch("GSM[0-9]+", row["gsm"]) and re.fullmatch("SAMN[0-9]+", row["biosample"])
        n = 1 if row["series"] == "GSE293274" else 2
        assert row["layout"] == ("SINGLE" if n == 1 else "PAIRED")
        assert len(row["fastq_ftp"].split(";")) == len(row["fastq_md5"].split(";")) == n
        assert len(row["fastq_bytes"].split(";")) == n and all(int(q) > 0 for q in row["fastq_bytes"].split(";"))
        for url, md in zip(row["fastq_ftp"].split(";"), row["fastq_md5"].split(";")):
            assert url.startswith("ftp.sra.ebi.ac.uk/") and ("/" + row["run"] + "/") in url
            assert re.fullmatch("[0-9a-f]{32}", md)
        linked = row["members"].split(";") if row["members"] else []
        assert len(linked) == {"GSE247056": 1, "GSE228246": 2}.get(row["series"], 0)
        for v in linked:
            m = index.pop(v)
            assert m["gsm"] == row["gsm"] and m["series"] == row["series"] and int(m["lines"]) > 0
            if "_d98_" in v:
                assert "_NT2_" in row["sample"]
            if "_d103_" in v:
                assert "_NT1_" in row["sample"]
    assert not index
    print("Verified 38 public runs, 20 from H2170, 74 FASTQ paths and 52 processed members.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--files", type=Path)
    options = parser.parse_args()
    rr, ff, mm = [read(q) for q in ("runs", "files", "members")]
    check(rr, ff, mm)
    if options.live:
        def download(url):
            time.sleep(.5)
            return fetch(url)
        live, sources = join(download)
        assert live == rr and all(sources[r["series"]] == r["url"] for r in ff)
        print("Live GEO and ENA fields agree.")
    if options.files:
        assert archived(options.files, ff) == mm
        print("All five series files and 52 members agree.")
