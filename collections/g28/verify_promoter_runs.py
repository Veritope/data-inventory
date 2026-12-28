"""Verify human GEO samples against the public ENA run reports. No sequencing files are downloaded."""
import argparse
import csv
import gzip
import io
import json
import re
import time
from pathlib import Path
from urllib.request import Request, urlopen

STUDIES = {
    "GSE200674": "PRJNA825823", "GSE206048": "PRJNA848840", "GSE222639": "PRJNA922939",
    "GSE225586": "PRJNA936449", "GSE233555": "PRJNA976655", "GSE261638": "PRJNA1088147",
    "GSE263449": "PRJNA1097570", "GSE279471": "PRJNA1173086", "GSE290597": "PRJNA1196620",
    "GSE294673": "PRJNA1251068", "GSE311293": "PRJNA1368899", "GSE172069": "PRJNA721948",
    "GSE88257": "PRJNA30709",
}
SUBPROJECTS = {
    "GSE225586": {"PRJNA936452", "PRJNA936451", "PRJNA1311107", "PRJNA1311102"},
    "GSE172069": {"PRJNA721733", "PRJNA721947", "PRJNA721734", "PRJNA721737", "PRJNA721736"},
}
FIELDS = ("run_accession,sample_accession,study_accession,secondary_study_accession,"
          "experiment_accession,experiment_title,sample_title,library_strategy,library_source,"
          "library_selection,library_layout,read_count,base_count,fastq_bytes,fastq_md5,fastq_ftp")


def sources(gse):
    project = STUDIES[gse]
    family = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/soft/{gse}_family.soft.gz"
    report = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession="
              f"{project}&result=read_run&fields={FIELDS}&format=tsv")
    return family, report


def one(pattern, text):
    values = re.findall(pattern, text, re.M)
    if len(values) != 1:
        raise ValueError(f"Expected one match for {pattern}, found {len(values)}")
    return values[0].strip()


def archive(run, read):
    url = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=" + run
    item, = json.loads(read(url))["result"]
    assert item["status"] == 200 and item["bundle"] == run
    data, = [p for p in item["files"] if p["type"] == "sra" and p["accession"] == run]
    src = "https://sra-pub-run-odp.s3.amazonaws.com/sra/" + run + "/" + run
    assert any(p["service"] == "s3" and p["link"] == src for p in data["locations"])
    assert re.fullmatch("[0-9a-f]{32}", data["md5"]) and data["size"] > 0
    return dict(ncbi_metadata=url, ncbi_sra=src, ncbi_bytes=str(data["size"]), ncbi_md5=data["md5"])


def derive(gse, read):
    family, report = sources(gse)
    text = gzip.decompress(read(family)).decode("utf-8").replace("\r", "")
    samples = text.split("^SAMPLE = ")[1:]
    geo = {}
    for part in samples:
        gsm = part.splitlines()[0]
        assert re.fullmatch(r"GSM\d+", gsm) and gsm not in geo
        assert one(r"^!Sample_geo_accession = (.+)", part) == gsm
        experiments = sorted(set(re.findall(r"\bSRX\d+\b", part)))
        assert bool(experiments) == (gse != "GSE206048"), (gse, gsm)
        geo[gsm] = {
            "title": one(r"^!Sample_title = (.+)", part),
            "species": one(r"^!Sample_organism_ch1 = (.+)", part),
            "biosample": one(r"^!Sample_relation = BioSample: .*?/(SAM[NED][A-Z]*\d+)$", part),
            "srx": experiments,
        }
    assert set(geo) == set(re.findall(r"^!Series_sample_id = (GSM\d+)$", text, re.M))
    rows = []
    used = set()
    biosample_only = 0
    for r in csv.DictReader(io.StringIO(read(report).decode()), delimiter="\t"):
        assert r["study_accession"] in SUBPROJECTS.get(gse, {STUDIES[gse]})
        exp = r["experiment_accession"]
        bio = r["sample_accession"]
        title_ids = set(re.findall(r"\bGSM\d+\b", r["experiment_title"]))
        linked = [k for k, v in geo.items() if exp in v["srx"]]
        if gse == "GSE206048":
            linked = [k for k, v in geo.items() if bio == v["biosample"] and k in title_ids]
        if not linked:
            biosample_only += int(any(bio == v["biosample"] for v in geo.values()))
            continue
        assert len(linked) == 1
        gsm = linked[0]
        m = geo[gsm]
        assert m["biosample"] == bio
        if gse != "GSE290597":
            assert title_ids == {gsm}, (gse, gsm, title_ids)
        used.add((gsm, exp))
        if m["species"] != "Homo sapiens":
            continue
        files = r["fastq_ftp"].split(";") if r["fastq_ftp"] else []
        sums = r["fastq_md5"].split(";") if r["fastq_md5"] else []
        sizes = r["fastq_bytes"].split(";") if r["fastq_bytes"] else []
        assert len(files) == len(sums) == len(sizes)
        assert all(x.startswith("ftp.sra.ebi.ac.uk/vol1/fastq/") and x.endswith(".fastq.gz") for x in files)
        assert all(re.fullmatch(r"[a-f0-9]{32}", x) for x in sums)
        assert all(int(x) > 0 for x in sizes)
        assert r["library_layout"] in {"SINGLE", "PAIRED"}
        assert re.fullmatch("SRR[0-9]+", r["run_accession"])
        row = dict(geo=gse, project=STUDIES[gse], run_project=r["study_accession"], study=r["secondary_study_accession"],
                   gsm=gsm, title=m["title"], biosample=bio, experiment=exp, run=r["run_accession"],
                   join="GSM+BioSample" if gse == "GSE206048" else "SRX+BioSample",
                   strategy=r["library_strategy"], layout=r["library_layout"],
                   spots=r["read_count"], bases=r["base_count"], fastq_files=str(len(files)),
                   fastq_bytes=str(sum(map(int, sizes))) if files else "",
                   fastq_md5=";".join(sums), fastq_https=";".join("https://" + x for x in files))
        row.update(dict(ncbi_metadata="", ncbi_sra="", ncbi_bytes="", ncbi_md5="") if files
                   else archive(r["run_accession"], read))
        row["join"] = row.pop("join")
        rows.append(row)
    assert {k for k, _ in used} == set(geo)
    assert all((k, x) in used for k, v in geo.items() for x in v["srx"])
    if gse == "GSE88257":
        assert biosample_only == 18
    return sorted(rows, key=lambda x: (x["gsm"], x["run"]))


def check(rows):
    assert {r["geo"] for r in rows} == set(STUDIES)
    assert len({r["run"] for r in rows}) == len(rows)
    assert len({r["experiment"] for r in rows}) == 352
    assert len({(r["gsm"], r["experiment"]) for r in rows}) == 352
    assert all((int(r["spots"]) > 0 and int(r["bases"]) > 0) if r["fastq_https"]
               else (r["spots"], r["bases"]) == ("0", "0") for r in rows)
    assert sum(int(r["spots"]) for r in rows) == 14180932578
    assert sum(int(r["bases"]) for r in rows) == 1860170316413
    assert sum(int(r["fastq_bytes"] or 0) for r in rows) == 1048802742169
    assert all(r["run_project"] in SUBPROJECTS.get(r["geo"], {r["project"]}) for r in rows)
    assert sum(r["join"] == "GSM+BioSample" for r in rows) == 8
    assert all(STUDIES[r["geo"]] == r["project"] for r in rows)
    assert all(len(r["fastq_https"].split(";")) == int(r["fastq_files"]) == len(r["fastq_md5"].split(";"))
               if r["fastq_https"] else (r["fastq_files"], r["fastq_md5"], r["fastq_bytes"]) == ("0", "", "")
               for r in rows)
    assert len({r["gsm"] for r in rows}) == 352
    assert len(rows) == 396
    assert sum(not r["fastq_https"] for r in rows) == 11
    assert all(bool(r["fastq_https"]) != bool(r["ncbi_sra"]) for r in rows)
    missing = [r for r in rows if r["ncbi_sra"]]
    assert sum(int(r["ncbi_bytes"]) for r in missing) == 85402255211
    for r in missing:
        assert r["ncbi_metadata"].endswith("?acc=" + r["run"])
        assert r["ncbi_sra"].endswith("/sra/" + r["run"] + "/" + r["run"])
        assert re.fullmatch("[a-f0-9]{32}", r["ncbi_md5"])
    assert len({r["gsm"] for r in rows if r["fastq_https"]}) == 343
    assert sum(r["geo"] == "GSE88257" for r in rows) == 2
    print(f"Verified {len(rows)} human runs in {len(STUDIES)} series, {len(set(r['gsm'] for r in rows))} GEO samples.")


def fetch(url):
    time.sleep(0.55)
    req = Request(url, headers={"User-Agent": "Veritope public human metadata verification"})
    with urlopen(req, timeout=120) as response:
        return response.read()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--live", action="store_true", help="Rebuild from public metadata and compare all fields.")
    args = ap.parse_args()
    path = Path(__file__).with_name("promoter-runs.tsv")
    with path.open(encoding="utf-8") as f:
        current = list(csv.DictReader(f, delimiter="\t"))
    check(current)
    if args.live:
        fresh = [u for k in sorted(STUDIES) for u in derive(k, fetch)]
        check(fresh)
        if fresh != current:
            raise SystemExit("Metadata differ from the checked table. Inspect live sources before reuse.")
        print("All public fields agree.")
