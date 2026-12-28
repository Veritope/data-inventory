"""Verify the human splicing, lineage and translation model run list.
Use --live to repeat GEO, ENA, NCBI RunInfo and public SRA metadata joins.
This is a run index. It contains no patient-level measurements or raw reads.
"""
import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re

import verify_promoter_runs as geo

ROOT = Path(__file__).resolve().parent
PROJECTS = {
    "GSE69393": "PRJNA285362", "GSE69394": "PRJNA285364", "GSE106858": "PRJNA418238",
    "GSE174462": "PRJNA730017", "GSE210104": "PRJNA863652", "GSE231560": "PRJNA966968",
    "GSE236625": "PRJNA991917", "GSE239702": "PRJNA1000593", "GSE240485": "PRJNA1003889",
    "GSE245341": "PRJNA1027849", "GSE249954": "PRJNA1051274", "GSE250117": "PRJNA1052057",
    "GSE250118": "PRJNA1052056", "GSE251665": "PRJNA1055037", "GSE270263": "PRJNA1125899",
    "GSE276143": "PRJNA1155178", "GSE278461": "PRJNA1167313", "GSE280218": "PRJNA1177392",
    "GSE282110": "PRJNA1187210", "GSE303043": "PRJNA1293407", "GSE342057": "PRJNA1505511",
    "GSE356491": "PRJNA1570160", "GSE356499": "PRJNA1570155",
}
RUNINFO = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={}&rettype=runinfo&retmode=text"
EXPERIMENT_IDS = (
    "39761926,39761927,40373701,40373703,40373713,40373716,41680721,42036732,42036733,"
    "42036735,42036741,45971410,47730849,48380210,48380212"
)
OTHER_IDS = "48380257,48380258"
TOKEN = "97ab1da14262fa4e211f8f03bca9e301f6731243e8981f814c5adf1b7204c381"


def records(filename):
    with (ROOT / filename).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def reports(read):
    index = {}
    for spec in (EXPERIMENT_IDS, OTHER_IDS):
        url = RUNINFO.format(spec)
        for row in csv.DictReader(io.StringIO(read(url).decode())):
            assert row["Run"] not in index
            index[row["Run"]] = (url, row)
    return index


def counts(item, entry):
    url, record = entry
    for k, j in (("BioSample", "biosample"), ("Experiment", "experiment"), ("BioProject", "run_project"),
                 ("LibraryLayout", "layout"), ("SRAStudy", "study"), ("Run", "run")):
        assert record[k] == item[j], (k, item["run"])
    assert record["TaxID"] == "9606" and int(record["spots"]) > 0 and int(record["bases"]) > 0
    return dict(geo=item["geo"], gsm=item["gsm"], biosample=item["biosample"], experiment=item["experiment"],
                run=item["run"], spots=record["spots"], bases=record["bases"], runinfo=url)


def rko(read, index):
    # This GEO family has SRX links but the ENA report had only a header on 2026-12-28.
    gse = "GSE356499"
    family, _ = geo.sources(gse)
    text = gzip.decompress(read(family)).decode().replace("\r", "")
    out = []
    for sample in text.split("^SAMPLE = ")[1:]:
        gsm = geo.one(r"^!Sample_geo_accession = (GSM\d+)$", sample)
        title = geo.one(r"^!Sample_title = (.+)", sample)
        assert geo.one(r"^!Sample_organism_ch1 = (.+)", sample) == "Homo sapiens"
        bio = geo.one(r"^!Sample_relation = BioSample: .*?/(SAMN\d+)$", sample)
        exp = geo.one(r"^!Sample_relation = SRA: .*\?term=(SRX\d+)$", sample)
        q, = [r for url, r in index.values() if r["Experiment"] == exp]
        assert q["LibraryName"] == gsm and q["LibraryStrategy"] == "Ribo-seq" and q["BioSample"] == bio
        assert q["BioProject"] == PROJECTS[gse] and q["SRAStudy"] == "SRP760899"
        assert q["LibraryLayout"] == "SINGLE" and int(q["bases"]) == int(q["spots"]) * 50
        row = dict(geo=gse, project=PROJECTS[gse], run_project=q["BioProject"], study=q["SRAStudy"],
                   gsm=gsm, title=title, biosample=bio, experiment=exp, run=q["Run"], strategy=q["LibraryStrategy"],
                   layout=q["LibraryLayout"], spots=q["spots"], bases=q["bases"], fastq_files="0",
                   fastq_bytes="", fastq_md5="", fastq_https="")
        row.update(geo.archive(q["Run"], read))
        row["join"] = "GSM+SRX+BioSample"
        out.append(row)
    assert len(out) == 2
    return out


def derive(read, previous):
    index = reports(read)
    rows = []
    # The shared parser checks human species and links every GEO experiment before selecting runs.
    assert not set(PROJECTS).intersection(geo.STUDIES)
    geo.STUDIES.update(PROJECTS)
    try:
        for gse in sorted(PROJECTS):
            if gse == "GSE356499":
                selected = rko(read, index)
            else:
                selected = geo.derive(gse, read)
            for row in selected:
                if row["fastq_https"]:
                    row["count_source"] = "ENA"
                else:
                    rec = counts(row, index[row["run"]])
                    row.update(spots=rec["spots"], bases=rec["bases"], count_source="NCBI")
                rows.append(row)
    finally:
        for key in PROJECTS:
            del geo.STUDIES[key]
    older = [r for r in previous if r["ncbi_sra"]]
    supplement = [counts(t, index[t["run"]]) for t in older + [r for r in rows if r["ncbi_sra"]]]
    return (sorted(rows, key=lambda t: (t["geo"], t["gsm"], t["run"])),
            sorted(supplement, key=lambda t: t["run"]))


def check(rows, supplement, previous):
    assert len(rows) == len({t["run"] for t in rows}) == 373
    assert len({t["gsm"] for t in rows}) == len({t["experiment"] for t in rows}) == 337
    assert {t["geo"]: t["project"] for t in rows} == PROJECTS
    assert all(t["project"] == PROJECTS[t["geo"]] == t["run_project"] for t in rows)
    assert sum(int(t["spots"]) for t in rows) == 10961971816
    assert sum(int(t["bases"]) for t in rows) == 2528706251033
    assert sum(int(t["fastq_bytes"] or "0") for t in rows) == 1156549193976
    assert sum(int(t["fastq_files"]) for t in rows) == 674
    assert all(int(t["spots"]) and int(t["bases"]) for t in rows)
    assert all(bool(t["fastq_https"]) != bool(t["ncbi_sra"]) for t in rows)
    assert all(t["count_source"] == ("ENA" if t["fastq_https"] else "NCBI") for t in rows)
    for r in rows:
        if r["fastq_https"]:
            links = r["fastq_https"].split(";")
            hashes = r["fastq_md5"].split(";")
            assert len(links) == len(hashes) == int(r["fastq_files"])
            assert all(u.startswith("https://ftp.sra.ebi.ac.uk/vol1/fastq/") for u in links)
            assert all(re.fullmatch("[a-f0-9]{32}", x) for x in hashes)
        else:
            assert r["ncbi_sra"].endswith("/sra/{0}/{0}".format(r["run"]))
            assert int(r["ncbi_bytes"]) > 0 and re.fullmatch("[a-f0-9]{32}", r["ncbi_md5"])
    m = {r["run"]: r for r in supplement}
    assert len(m) == len(supplement) == 18
    assert set(m) == {t["run"] for t in previous + rows if t["ncbi_sra"]}
    for t in previous + rows:
        if t["run"] in m:
            keys = ["run", "experiment", "biosample", "gsm", "geo"]
            if t["geo"] in PROJECTS:
                keys += ["spots", "bases"]
            assert all(t[k] == m[t["run"]][k] for k in keys)
    assert sum(int(m[t["run"]]["spots"]) for t in previous if t["ncbi_sra"]) == 554402182
    assert not {r["run"] for r in rows}.intersection(r["run"] for r in previous)
    assert fingerprint(rows, supplement) == TOKEN
    print("Verified 373 human model runs in 23 series, 337 GEO samples, and 18 NCBI counts.")


def fingerprint(*groups):
    d = hashlib.sha256()
    for rows in groups:
        for r in rows:
            d.update(("\t".join(r[k] for k in sorted(r)) + "\n").encode())
    return d.hexdigest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    args = parser.parse_args()
    catalog = records("splicing-runs.tsv")
    totals = records("archive-counts.tsv")
    older = records("promoter-runs.tsv")
    check(catalog, totals, older)
    if args.live:
        compare, counts_rebuilt = derive(geo.fetch, older)
        if compare != catalog or counts_rebuilt != totals:
            raise SystemExit("Source release or metadata changed. Review the current run reports.")
        print("The live rebuild agrees with the snapshot.")
