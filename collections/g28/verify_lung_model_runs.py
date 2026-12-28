"""Validate public lung model RNA metadata, attached processed members and exclusions.
Use --live for GEO family + ENA metadata. Use --files PATH for the seven GEO supplements.
This utility does not fetch raw sequencing data.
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
    "GSE292426": ("PRJNA1238384", "SRP571714", "hg38", 25, 841522724, 83817226560),
    "GSE283955": ("PRJNA1196386", "SRP550546", "GRCh38.p12", 12, 4797152, 1276965042),
    "GSE181673": ("PRJNA752996", "SRP331596", "GRCh38", 83, 1669176367, 125188227525),
    "GSE128956": ("PRJNA529485", "SRP189667", "hg19 (GRCh37)", 2, 74678489, 22403546700),
}
EXTRA = {f"SRR{i}" for i in range(15415204, 15415210)}


def read(tag):
    with (ROOT / f"lung-model-{tag}.tsv").open(encoding="utf-8") as f:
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
    urls = re.findall(r"^!Series_supplementary_file = (\S+)", text, re.M)
    parts = {}
    for chunk in text.split("^SAMPLE = ")[1:]:
        gsm = chunk.splitlines()[0].strip()
        title, = re.findall(r"^!Sample_title = (.*)$", chunk, re.M)
        assert "!Sample_taxid_ch1 = 9606\n" in chunk and re.fullmatch("GSM[0-9]+", gsm)
        accession, = re.findall(r"^!Sample_relation = SRA: .+?(SRX\d+)\s*$", chunk, re.M)
        biosample, = re.findall(r"^!Sample_relation = BioSample: .+?(SAMN\d+)\s*$", chunk, re.M)
        assert accession not in parts
        assert any(f"{tag}: {assembly}" in chunk for tag in ["Assembly", "Genome_build"])
        names = re.findall(r"^!Sample_supplementary_file_\d+ = ftp://\S+/([^/\s]+)", chunk, re.M)
        assert all(p.startswith(gsm + "_") for p in names)
        parts[accession] = dict(gsm=gsm, sample=title, biosample=biosample, members=";".join(sorted(names)))
    assert len(parts) == count
    return parts, sorted(x.replace("ftp://", "https://") for x in urls)


def join(get):
    records, urls, excluded = [], {}, []
    for gse, (prj, study, assembly, *_rest) in PANEL.items():
        samples, urls[gse] = geo(gse, get(family(gse)))
        source = get(report(prj))
        for item in csv.DictReader(io.StringIO(source.decode("utf-8")), delimiter="\t"):
            srx = item["experiment_accession"]
            if srx not in samples:
                assert item["study_accession"] == prj == "PRJNA752996"
                assert item["run_accession"] in EXTRA
                assert (item["library_strategy"], item["library_source"]) == ("AMPLICON", "GENOMIC")
                excluded.append(item)
                continue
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
    return sorted(records, key=lambda t: (t["series"], t["gsm"])), urls, sorted(excluded, key=lambda q: q["run_accession"])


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


def check(runs, files, members, extra):
    assert len(runs) == 122 and len(extra) == 6
    assert {r["run_accession"] for r in extra} == EXTRA
    assert all((q["study_accession"], q["library_strategy"], q["library_source"]) ==
               ("PRJNA752996", "AMPLICON", "GENOMIC") for q in extra)
    assert not {r["experiment_accession"] for r in extra} & {s["srx"] for s in runs}
    for field in ["run", "srx", "gsm", "biosample"]:
        assert len({r[field] for r in runs}) == 122
    assert len(files) == len({r["file"] for r in files}) == 7
    assert {r["series"] for r in files} == set(PANEL)
    assert len(members) == len({r["name"] for r in members}) == 95
    assert Counter(r["series"] for r in members) == {"GSE283955": 12, "GSE181673": 83}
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
    assert Counter(r["series"] for r in runs if "2170" in r["sample"]) == {
        "GSE292426": 6, "GSE283955": 6, "GSE181673": 20, "GSE128956": 2}
    assert Counter(r["series"] for r in files) == {g: (4 if g == "GSE292426" else 1) for g in PANEL}
    assert sum(len(r["fastq_ftp"].split(";")) for r in runs) == 161
    for row in runs:
        assert re.fullmatch("SRR[0-9]+", row["run"]) and re.fullmatch("SRX[0-9]+", row["srx"])
        assert re.fullmatch("GSM[0-9]+", row["gsm"]) and re.fullmatch("SAMN[0-9]+", row["biosample"])
        assert (row["strategy"], row["source"]) == ("RNA-Seq", "TRANSCRIPTOMIC")
        n = 1 if row["series"] == "GSE181673" else 2
        assert row["layout"] == ("SINGLE" if n == 1 else "PAIRED")
        assert len(row["fastq_ftp"].split(";")) == len(row["fastq_md5"].split(";")) == n
        assert len(row["fastq_bytes"].split(";")) == n and all(int(q) > 0 for q in row["fastq_bytes"].split(";"))
        for url, md in zip(row["fastq_ftp"].split(";"), row["fastq_md5"].split(";")):
            assert url.startswith("ftp.sra.ebi.ac.uk/") and ("/" + row["run"] + "/") in url
            assert re.fullmatch("[0-9a-f]{32}", md)
        linked = row["members"].split(";") if row["members"] else []
        assert len(linked) == {"GSE283955": 1, "GSE181673": 1}.get(row["series"], 0)
        for v in linked:
            m = index.pop(v)
            assert m["gsm"] == row["gsm"] and m["series"] == row["series"] and int(m["lines"]) > 0
            assert v.endswith(".featurecounts.genes.tsv.gz" if row["series"] == "GSE181673" else "_salmon_quant.sf.gz")
    assert not index
    print("Verified 122 RNA runs, 34 H2170 labels, 161 FASTQ paths, 95 processed members and 6 exclusions.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--files", type=Path)
    options = parser.parse_args()
    rr, ff, mm, ee = [read(q) for q in ("runs", "files", "members", "excluded")]
    check(rr, ff, mm, ee)
    if options.live:
        def download(url):
            time.sleep(.5)
            return fetch(url)
        live, sources, extra = join(download)
        assert live == rr and extra == ee
        assert all(sources[g] == sorted(r["url"] for r in ff if r["series"] == g) for g in PANEL)
        print("Live GEO and ENA fields agree.")
    if options.files:
        assert archived(options.files, ff) == mm
        print("All seven files and 95 members agree.")
