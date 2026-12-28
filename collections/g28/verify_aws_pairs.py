"""Check open CCLE alignment metadata, exact DepMap profiles and TMT sample labels."""
import argparse
import csv
import hashlib
import io
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parent
HOME = "https://depmap-omics-ccle.s3.amazonaws.com/"
SHA = "16a1741ce1424377293906be9a7213e0630d7ceaa3f977e26a3b1ed288feab5f"
AWS = "s3://depmap-omics-ccle/"
ASSAYS = ("rna", "wgs", "wes")


def read(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def parse(data, digest):
    assert hashlib.sha256(data).hexdigest() == digest
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def source(url, size, digest):
    assert url.startswith("https://")
    with urlopen(Request(url, headers={"Accept-Encoding": "identity"}), timeout=120) as f:
        assert f.status == 200
        data = f.read(size + 1)
    assert len(data) == size
    return parse(data, digest)


def endpoint(path):
    if not path:
        return ""
    assert path.startswith(AWS + "data/") and ".." not in path and " " not in path
    return HOME + path[len(AWS):]


def convert(inventory, defaults):
    default = {(r["ModelID"], r["ProfileType"]): r["ProfileID"] for r in defaults}
    assert len(default) == len(defaults) == 3305
    for a in sorted(inventory, key=lambda r: (r["model_id"], ASSAYS.index(r["datatype"]))):
        assay = a["datatype"]
        ref = default.get((a["model_id"], "rna" if assay == "rna" else "dna"), "")
        flag = ("match" if ref == a["profile_id"] else "different") if ref else "missing"
        yield dict(model=a["model_id"], line=a["cell_line_name"], cellosaurus=a["cellosaurus_id"],
                   oncotree=a["oncotree_code"], assay=assay, condition=a["model_condition_id"],
                   sample=a["sample_id"], profile=a["profile_id"], assembly=a["reference_genome"],
                   default_24q2=ref, profile_match=flag, size=a["cram_bam_size"],
                   index=endpoint(a["crai_bai_url"]), alignment=endpoint(a["cram_bam_url"]))


def pair(data, models, channels):
    depmap = {r["ModelID"]: r["CCLEName"] for r in models}
    assert len(depmap) == len(models) == 1959
    freq = Counter(depmap.values())
    tmt = defaultdict(list)
    for row in channels:
        if row["ccle"]:
            tmt[row["ccle"]].append(row["plex"] + "/" + row["reporter"])
    groups = defaultdict(dict)
    for q in data:
        by = groups[q["model"]]
        assert q["assay"] not in by
        by[q["assay"]] = q
    for key, by in sorted(groups.items()):
        first = next(iter(by.values()))
        for field in ("line", "cellosaurus", "oncotree"):
            assert {r[field] for r in by.values()} == {first[field]}
        name = depmap.get(key, "")
        tags = tmt[name] if name and freq[name] == 1 else []
        r = dict(model=key, line=first["line"], ccle_24q2=name, tmt_channels=";".join(tags))
        for k in ASSAYS:
            r[k] = by.get(k, {}).get("profile", "")
        for k in ("wgs", "wes"):
            if k in by and "rna" in by:
                a, b = by["rna"], by[k]
                match = [a["condition"] == b["condition"], a["assembly"] == b["assembly"],
                         all(q["index"] for q in (a, b)),
                         all(q["profile_match"] == "match" for q in (a, b))]
                value = "|".join(str(int(flag)) for flag in match)
            else:
                value = "NA"
            r["rna_" + k] = value
        yield r


def verify(data, pairs):
    assert len(data) == 2547 and len(pairs) == 1131
    by = defaultdict(dict)
    for q in data:
        assert q["assay"] in ASSAYS and q["model"].startswith("ACH-")
        assert q["condition"].startswith("MC-") and q["profile"].startswith("PR-")
        assert q["sample"].startswith("CDS-") and q["assay"] not in by[q["model"]]
        assert q["assembly"] in {"hg19", "hg38"} and int(q["size"]) > 0
        assert q["alignment"].startswith(HOME + "data/" + q["assay"] + "/")
        assert q["alignment"].endswith((".bam", ".cram"))
        assert q["profile_match"] == (("match" if q["default_24q2"] == q["profile"] else "different")
                                      if q["default_24q2"] else "missing")
        if q["index"]:
            assert q["index"].startswith(HOME + "data/" + q["assay"] + "/")
            assert q["index"].endswith(".bai" if q["alignment"].endswith(".bam") else ".crai")
        else:
            assert (q["assay"], q["assembly"]) == ("rna", "hg19")
        by[q["model"]][q["assay"]] = q
    for name in ("sample", "profile", "alignment"):
        assert len({q[name] for q in data}) == len(data)
    assert len({q["index"] for q in data if q["index"]}) == 1627
    assert Counter(q["assay"] for q in data) == dict(rna=1123, wgs=936, wes=488)
    assert Counter(q["assay"] for q in data if q["profile_match"] == "match") == dict(rna=1025, wgs=363, wes=403)
    assert sum(not q["index"] for q in data) == 920
    assert list(by) == sorted(by) == [q["model"] for q in pairs]
    for r in pairs:
        group = by[r["model"]]
        assert all(q["line"] == r["line"] for q in group.values())
        for assay in ASSAYS:
            assert r[assay] == group.get(assay, {}).get("profile", "")
        for assay in ("wgs", "wes"):
            bits = r["rna_" + assay]
            if not r["rna"] or not r[assay]:
                assert bits == "NA"
                continue
            a, b = group["rna"], group[assay]
            assert bits.split("|") == [
                str(int(a["condition"] == b["condition"])),
                str(int(a["assembly"] == b["assembly"])),
                str(int(bool(a["index"]) and bool(b["index"]))),
                str(int(a["profile_match"] == b["profile_match"] == "match")),
            ]
    for assay, expected in (("wgs", 932), ("wes", 483)):
        v = [q["rna_" + assay] for q in pairs if q["rna_" + assay] != "NA"]
        assert len(v) == expected
        print("RNA and", assay, len(v), "condition/build/index/default",
              [sum(int(q.split("|")[i]) for q in v) for i in range(4)],
              "all four", v.count("1|1|1|1"))
    h, = [r for r in pairs if r["model"] == "ACH-000481"]
    assert (h["rna"], h["wgs"], h["tmt_channels"]) == ("PR-oxG0N4", "PR-R8t2N2", "TenPx12/128c")
    assert h["rna_wgs"] == "1|0|0|1"
    print(len(data), "alignments", len(by), "models",
          sum(bool(r["tmt_channels"]) for r in pairs), "models with exact TMT labels")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--live", action="store_true", help="Rebuild from three open metadata files")
    args = ap.parse_args()
    data = read("ccle-alignments.tsv")
    pairs = read("ccle-assays.tsv")
    verify(data, pairs)
    if args.live:
        inventory = source(HOME + "metadata/inventory.csv", 968938, SHA)
        ref = {r["file"]: r for r in read("amplicon-depmap.tsv")}

        def fetch(name):
            item = ref[name]
            return source(item["url"], int(item["bytes"]), item["sha256"])

        assert data == list(convert(inventory, fetch("OmicsDefaultModelProfiles.csv")))
        assert pairs == list(pair(data, fetch("Model.csv"), read("ccle-channels.tsv")))
        print("Verified inventory, profiles and model metadata against the pinned sources.")
