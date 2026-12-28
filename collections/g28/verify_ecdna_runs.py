"""Check public ecDNA genome and RNA records for PRJNA1110283 and PRJNA1346268.
Use --live to repeat the EFetch to ENA join. Does not download sequence archives.
"""
import argparse
from collections import Counter
import csv
import hashlib
import io
from pathlib import Path
import re
import time
import xml.etree.ElementTree as ET

from verify_promoter_runs import FIELDS, fetch

ROOT = Path(__file__).resolve().parent
PROJECTS = {"PRJNA1110283": "SRP507063", "PRJNA1346268": "SRP637432"}
PAIR = ("SRR28996237", "SRR35919084")
REPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession="
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id="


def table(name):
    with (ROOT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def report(project):
    return REPORT + project + "&result=read_run&fields=" + FIELDS + "&format=tsv"


def join(routes, get):
    ena = {}
    for project in PROJECTS:
        for d in csv.DictReader(io.StringIO(get(report(project)).decode()), delimiter="\t"):
            assert d["study_accession"] == project and d["secondary_study_accession"] == PROJECTS[project]
            k = d["run_accession"]
            assert k not in ena
            ena[k] = d
    results = []
    for src in routes:
        project = src["project"]
        doc = ET.fromstring(get(src["xml"]))
        experiments = doc.findall(".//EXPERIMENT_PACKAGE")
        assert len(experiments) == int(src["experiments"])
        for pack in experiments:
            expt = pack.find("EXPERIMENT")
            sample = pack.find("SAMPLE")
            library = expt.find(".//LIBRARY_DESCRIPTOR")
            platform, = list(expt.find("PLATFORM"))
            assert sample.findtext("SAMPLE_NAME/TAXON_ID") == "9606"
            assert pack.findtext(".//STUDY/IDENTIFIERS/EXTERNAL_ID[@namespace='BioProject']") == project
            study = expt.find("STUDY_REF").get("accession")
            assert study == PROJECTS[project]
            for run in pack.findall(".//RUN"):
                k = run.get("accession")
                assert run.get("is_public") == run.get("load_done") == "true"
                row = ena.pop(k)
                srx = expt.get("accession")
                assert row["experiment_accession"] == srx == run.find("EXPERIMENT_REF").get("accession")
                samn = sample.findtext("IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']")
                assert samn == row["sample_accession"] and project == row["study_accession"]
                layout, = list(library.find("LIBRARY_LAYOUT"))
                assert row["library_strategy"] == library.findtext("LIBRARY_STRATEGY")
                assert row["library_layout"] == layout.tag
                files = run.findall(".//SRAFile")
                archive, = [v for v in files if v.get("semantic_name") == "SRA Normalized"]
                assert archive.get("filename") == k
                submitted = sorted((v for v in files if v.get("semantic_name") not in ("SRA Normalized", "SRA Lite")),
                                   key=lambda x: x.get("filename"))
                kind, = {v.get("semantic_name") for v in submitted}
                results.append(dict(
                    project=project, study=study, srx=srx, run=k, biosample=samn, title=expt.findtext("TITLE"),
                    strategy=row["library_strategy"], layout=layout.tag, platform=platform.tag,
                    instrument=platform.findtext("INSTRUMENT_MODEL"), published=run.get("published")[:10],
                    original_type=kind, original_files=";".join(v.get("filename") for v in submitted),
                    original_md5=";".join(v.get("md5") for v in submitted), spots=run.get("total_spots"),
                    bases=run.get("total_bases"), ena_spots=row["read_count"], ena_bases=row["base_count"],
                    ena_fastq_md5=row["fastq_md5"], ena_fastq_bytes=row["fastq_bytes"], ena_fastq_ftp=row["fastq_ftp"],
                    sra_bytes=archive.get("size"), sra_md5=archive.get("md5"),
                    length_group=PAIR[0] if k in PAIR else k, source=src["id"], sra_https=archive.get("url")))
    assert not ena
    return sorted(results, key=lambda t: t["run"])


def check(rows, routes):
    assert {q["project"] for q in rows} == set(PROJECTS)
    assert Counter(q["project"] for q in rows) == {"PRJNA1110283": 12, "PRJNA1346268": 17}
    assert len(rows) == len({q["run"] for q in rows}) == len({q["srx"] for q in rows}) == 29
    assert len({q["biosample"] for q in rows}) == 16
    assert len({q["length_group"] for q in rows}) == 28
    assert len({(q["spots"], q["bases"]) for q in rows}) == 28
    assert len({q["id"] for q in routes}) == len({q["xml"] for q in routes}) == 4
    assert Counter(q["source"] for q in rows) == {t["id"]: int(t["experiments"]) for t in routes}
    for src in routes:
        assert re.fullmatch(re.escape(EFETCH) + r"\d+(,\d+)*&retmode=xml", src["xml"])
        assert re.fullmatch(r"[0-9a-f]{64}", src["xml_sha256"])
        assert src["project"] in PROJECTS
    for t in rows:
        run = t["run"]
        assert PROJECTS[t["project"]] == t["study"]
        assert re.fullmatch("SRR[0-9]+", run) and re.fullmatch("SRX[0-9]+", t["srx"])
        assert re.fullmatch(r"SAMN\d+", t["biosample"])
        assert t["strategy"] in ("WGS", "RNA-Seq") and t["layout"] in ("SINGLE", "PAIRED")
        assert t["platform"] in ("ILLUMINA", "OXFORD_NANOPORE")
        assert int(t["spots"]) > 0 and int(t["bases"]) >= int(t["spots"])
        assert int(t["sra_bytes"]) > 0 and re.fullmatch("[0-9a-f]{32}", t["sra_md5"])
        assert t["sra_https"].startswith(("https://sra-pub-run-odp.s3.amazonaws.com/sra/",
                                          "https://sra-downloadb.be-md.ncbi.nlm.nih.gov/"))
        assert re.search("/" + run + r"(\.\d+)?$", t["sra_https"])
        assert t["length_group"] == (PAIR[0] if run in PAIR else run)
        assert len(t["original_md5"].split(";")) == len(t["original_files"].split(";"))
        for md in (t["ena_fastq_md5"] + ";" + t["original_md5"]).split(";"):
            assert re.fullmatch("[0-9a-f]{32}", md)
        assert all(int(b) > 0 for b in t["ena_fastq_bytes"].split(";"))
        n = 2 if t["layout"] == "PAIRED" else 1
        assert all(len(t["ena_fastq_" + col].split(";")) == n for col in ["bytes", "ftp", "md5"])
        for path in t["ena_fastq_ftp"].split(";"):
            assert path.startswith("ftp.sra.ebi.ac.uk/") and "/" + run + "/" in path
    assert [q["run"] for q in rows if q["spots"] != q["ena_spots"] or q["bases"] != q["ena_bases"]] == ["SRR35919085"]
    pair = [q for q in rows if q["run"] in PAIR]
    assert len(pair) == 2 and {q["spots"] for q in pair} == {"1906845"}
    assert {q["bases"] for q in pair} == {"41090142790"}
    assert all(len({q[k] for q in pair}) == 2 for k in ("project", "biosample", "original_type", "original_md5", "sra_md5"))
    print("Verified 29 public runs across two ecDNA projects, including one shared length group.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    args = parser.parse_args()
    rows = table("ecdna-runs.tsv")
    routes = table("ecdna-sources.tsv")
    check(rows, routes)
    if args.live:
        def get(url):
            if url.startswith(EFETCH):
                time.sleep(.6)
            return fetch(url)
        if join(routes, get) != rows:
            raise SystemExit("Live source fields changed. Inspect discrepancies before using any new files.")
        print("All joined fields agree with current public metadata.")
