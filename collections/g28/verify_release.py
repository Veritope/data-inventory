"""Validate 24Q2 matrix coverage offline. Optional local files are streamed, never extracted."""
import argparse
from collections import Counter
import csv
import hashlib
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
SETS = {"effect": (1150, 18443), "probability": (1150, 18443), "uncorrected": (1150, 18443),
        "expression": (1517, 19193), "relative_gene": (1788, 24383),
        "portal_gene": (1788, 24383), "absolute_gene": (1497, 23402)}


def data(name):
    with (ROOT / ("release-" + name + ".tsv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_file(source, note, model_set):
    raw = hashlib.sha256()
    md = hashlib.md5()
    assert source.stat().st_size == int(note["bytes"]), source.name
    with source.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            raw.update(block)
            md.update(block)
    assert raw.hexdigest() == note["sha256"] and md.hexdigest() == note["md5"]
    with source.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        header = next(rows)
        assert header[0] in ("", "ModelID") and len(header) == 1 + int(note["gene_columns"])
        assert len({q.split(" (")[0] for q in header[1:]}) == int(note["distinct_symbols"])
        ids = set()
        for row in rows:
            if not row:
                continue
            assert len(row) == len(header) and row[0] not in ids
            ids.add(row[0])
        assert ids == model_set


def check(files=None):
    sources = data("matrices")
    records = data("models")
    ids = {r["model_id"] for r in records}
    assert len(records) == len(ids) == 1959 and all(re.fullmatch("ACH-[0-9]{6}", s) for s in ids)
    assert all(r["in_registry"] == "1" for r in records)
    assert sum(int(r["n_filtered_fusions"]) for r in records) == 47172
    calls = {r["model_id"] for r in records if int(r["n_filtered_fusions"]) > 0}
    assert len(calls) == 1514
    assert len({r["file_id"] for r in sources}) == len(sources) == 7
    assert {r["role"] for r in sources} == SETS.keys()
    groups = {}
    validated = 0
    for r in sources:
        key = r["role"]
        assert r["https"] == "https://ndownloader.figshare.com/files/" + r["file_id"]
        assert r["api"] == "https://api.figshare.com/v2/articles/25880521/files/" + r["file_id"]
        assert re.fullmatch("[0-9a-f]{64}", r["sha256"]) and re.fullmatch("[0-9a-f]{32}", r["md5"])
        assert (int(r["models"]), int(r["gene_columns"])) == SETS[key]
        assert int(r["bytes"]) > 0 and 0 < int(r["distinct_symbols"]) <= int(r["gene_columns"])
        assert {s[key] for s in records} == {"0", "1"}
        groups[key] = {s["model_id"] for s in records if s[key] == "1"}
        assert len(groups[key]) == int(r["models"])
        assert re.fullmatch(r"[a-zA-Z0-9]+\.csv", r["filename"])
        if files is not None and (files / r["filename"]).is_file():
            check_file(files / r["filename"], r, groups[key])
            validated += 1
    assert groups["effect"] == groups["probability"] == groups["uncorrected"]
    assert groups["relative_gene"] == groups["portal_gene"]
    assert len(groups["effect"] & calls & groups["relative_gene"]) == 1065
    all_seven = set.intersection(*groups.values())
    assert len(all_seven) == 859
    assert len(ids - set.union(*groups.values())) == 100
    for label, counts in {"COAD": (71, 47, 37), "READ": (13, 11, 10), "SCLC": (81, 26, 21)}.items():
        sub = {s["model_id"] for s in records if s["oncotree"] == label}
        assert (len(sub), len(sub & groups["effect"]), len(sub & all_seven)) == counts
    for key, group in (("default_dna", "relative_gene"), ("default_rna", "expression")):
        present = [s for s in records if s[key]]
        profiles = Counter(s[key] for s in present)
        assert set(profiles.values()) == {1}
        assert {s["model_id"] for s in present} == groups[group]
    if files is not None and validated == 0:
        raise ValueError("No matrices present under their original names")
    print(len(sources), "matrices,", len(ids), "registry models,", len(all_seven), "in every matrix,",
          validated, "local source files fully checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Rerun without -O to enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--files", type=Path)
    check(parser.parse_args().files)
