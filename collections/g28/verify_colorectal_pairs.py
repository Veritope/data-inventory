"""Check 43 public colorectal pairs and both run archives. Only metadata are fetched by --live."""
import argparse
import csv
import gzip
import io
import json
import re
import time
from pathlib import Path
from urllib.request import Request, urlopen

STUDIES = {"GSE196006": "PRJNA802883", "GSE251845": "PRJNA1055547"}
TOTALS = {
    # pairs, European archive spots / bases / compressed bytes, NCBI SRA bytes
    "GSE196006": (21, 1345219140, 158644792454, 92168821327, 54794281640),
    "GSE251845": (22, 1302647186, 152506285371, 75514853566, 56639132737),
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
    labels = {}
    for part in samples:
        gsm = part.splitlines()[0]
        assert gsm == one(r"^!Sample_geo_accession = (.+)", part)
        assert one(r"^!Sample_organism_ch1 = (.+)", part) == "Homo sapiens"
        srx = one(r"^!Sample_relation = SRA: .*[?]term=(SRX\d+)$", part)
        bio = one(r"^!Sample_relation = BioSample: .*?/(SAMN\d+)$", part)
        title = one(r"^!Sample_title = (.+)", part)
        tissue = one(r"^!Sample_characteristics_ch1 = tissue: (.+)", part)
        stage = one(r"^!Sample_characteristics_ch1 = tumor stage: (.+)", part)
        if gse == "GSE196006":
            token, arm = re.fullmatch(r"([\d.]+)_(Normal|Tumor)", title).groups()
            arm = {"Normal": "adjacent", "Tumor": "tumor"}[arm]
            assert tissue == {"adjacent": "Adjacent normal tissue", "tumor": "Tumor tissue"}[arm]
        else:
            token, kind = re.fullmatch(r"(\d+)([CN])", title).groups()
            arm = {"C": "tumor", "N": "adjacent"}[kind]
            assert stage in ({"1", "2", "3", "4"} if kind == "C" else {"NA"})
        assert srx not in labels
        labels[srx] = (gsm, bio, token, arm, title)
    assert {s[0] for s in labels.values()} == set(re.findall(r"^!Series_sample_id = (GSM\d+)$", text, re.M))
    # Build stable within-series pair numbers without exporting participants' original labels.
    keys = list(dict.fromkeys(item[2] for item in sorted(labels.values())))
    rows = []
    for r in csv.DictReader(io.StringIO(read(report).decode()), delimiter="\t"):
        assert r["study_accession"] == STUDIES[gse]
        exp = r["experiment_accession"]
        gsm, bio, token, arm, title = labels.pop(exp)
        assert r["sample_accession"] == bio and r["sample_title"] == title
        assert set(re.findall(r"\bGSM\d+\b", r["experiment_title"])) == {gsm}
        assert r["library_layout"] == "PAIRED" and r["library_strategy"] == "RNA-Seq"
        k = r["run_accession"]
        cohort = "early" if gse == "GSE196006" else "later"
        row = dict(geo=gse, cohort=cohort, pair=f"{gse}-{keys.index(token)+1:02d}", arm=arm,
                   project=STUDIES[gse], study=r["secondary_study_accession"],
                   gsm=gsm, biosample=bio, experiment=exp, run=k, strategy=r["library_strategy"],
                   layout=r["library_layout"], spots=r["read_count"], bases=r["base_count"])
        for path, md5, size in zip(*[r[c].split(";") for c in ("fastq_ftp", "fastq_md5", "fastq_bytes")],
                                   strict=True):
            mate = one(r"/" + k + r"_([12])\.fastq\.gz$", path)
            assert f"mate{mate}_md5" not in row and path.startswith("ftp.sra.ebi.ac.uk/vol1/fastq/")
            row[f"mate{mate}_https"] = "https://" + path
            row[f"mate{mate}_bytes"] = size
            row[f"mate{mate}_md5"] = md5
        row.update(archive(k, read))
        rows.append(row)
    assert not labels
    return sorted(rows, key=lambda x: (x["pair"], x["arm"]))


def check(rows):
    assert len(rows) == 86 and {r["geo"] for r in rows} == set(STUDIES)
    for key in ["gsm", "biosample", "experiment", "run", "ncbi_sra", "ncbi_md5"]:
        assert len({r[key] for r in rows}) == 86
    for gse, (n, spots, bases, fastq, sra) in TOTALS.items():
        v = [r for r in rows if r["geo"] == gse]
        assert len(v) == 2 * n
        assert {(r["pair"], r["arm"]) for r in v} == {
            (f"{gse}-{j:02d}", arm) for j in range(1, n+1) for arm in ("tumor", "adjacent")}
        assert sum(int(r["spots"]) for r in v) == spots and sum(int(r["bases"]) for r in v) == bases
        assert sum(int(r[f"mate{m}_bytes"]) for r in v for m in [1, 2]) == fastq
        assert sum(int(r["ncbi_bytes"]) for r in v) == sra
        for r in v:
            k = r["run"]
            assert r["project"] == STUDIES[gse]
            assert r["cohort"] == ("early" if gse == "GSE196006" else "later")
            assert r["study"] == ("SRP357925" if gse == "GSE196006" else "SRP479528")
            assert r["strategy"] == "RNA-Seq" and r["layout"] == "PAIRED"
            assert int(r["bases"]) > int(r["spots"]) > 0 and re.fullmatch("SRR[0-9]+", k)
            assert r["ncbi_metadata"] == "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=" + k
            assert r["ncbi_sra"] == f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{k}/{k}"
            for m in ("mate1", "mate2", "ncbi"):
                assert re.fullmatch("[a-f0-9]{32}", r[m + "_md5"]) and int(r[m + "_bytes"]) > 0
                if m != "ncbi":
                    link = r[m + "_https"]
                    assert link.startswith("https://ftp.sra.ebi.ac.uk/vol1/fastq/")
                    assert link.endswith(f"/{k}/{k}_{m[-1]}.fastq.gz")
    print("Verified 43 colorectal pairs, 86 human RNA runs, 172 FASTQ files and 86 SRA routes.")


def fetch(url):
    time.sleep(0.55)
    req = Request(url, headers={"User-Agent": "Veritope public human metadata verification"})
    with urlopen(req, timeout=120) as response:
        return response.read()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--live", action="store_true", help="Rebuild from public metadata and compare all fields.")
    args = ap.parse_args()
    path = Path(__file__).with_name("colorectal-pairs.tsv")
    with path.open(encoding="utf-8") as f:
        current = list(csv.DictReader(f, delimiter="\t"))
    check(current)
    if args.live:
        fresh = [u for k in sorted(STUDIES) for u in derive(k, fetch)]
        check(fresh)
        if fresh != current:
            raise SystemExit("Metadata differ from the checked table. Inspect live sources before reuse.")
        print("All public fields agree.")
