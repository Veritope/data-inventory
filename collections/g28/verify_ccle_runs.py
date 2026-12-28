"""Verify the CCLE TMT key against PRIDE and the Gygi sample table.

By default checks are offline. --live compares the PRIDE archive name and SHA1
tables with 636 main and derived file entries. --files verifies available full
objects and --workbook additionally compares the author labels in Table S1.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from pathlib import Path
import re

from verify_promoter_runs import fetch

ROOT = Path(__file__).resolve().parent
FTP = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD044389/"
LABELS = {"126", "127n", "127c", "128n", "128c", "129n", "129c", "130n", "130c"}


def read(key):
    with (ROOT / ("ccle-" + key + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check():
    raw, derived, channels = read("raw"), read("processed"), read("channels")
    assert (len(raw), len(derived), len(channels)) == (552, 84, 378)
    all_plex = {"TenPx%02d" % i for i in range(1, 43)}
    assert all(set(r["plex"] for r in rows) == all_plex for rows in (raw, derived, channels))
    assert len({r["file"] for r in raw + derived}) == len({r["accession"] for r in raw + derived}) == 636
    assert len({r["sha1"] for r in raw}) == 552
    for r in raw + derived:
        assert r["url"] == FTP + r["file"] and int(r["bytes"]) > 0
        assert re.fullmatch("[a-f0-9]{40}", r["sha1"])
        assert r["plex"] == "TenPx" + re.search(r"_Prot_(\d\d)", r["file"])[1]
    assert {r["role"] for r in derived} == {"reanalysis", "spectra"}
    assert len({(r["plex"], r["role"]) for r in derived}) == 84
    assert sum(int(r["bytes"]) for r in raw) == 293372672584
    assert sum(int(r["author_rows"] or 0) for r in raw) == 4836292
    assert Counter(r["repeat"] for r in raw) == {"main": 504, "R2": 24, "R3": 24}
    assert len({r["ccle"] for r in channels}) == 375
    assert sorted(int(r["protein_csv_field"]) for r in channels) == list(range(49, 427))
    fields = Counter(r["ccle"] for r in channels)
    assert {k for k, v in fields.items() if v > 1} == {"CAL120_BREAST", "HCT15_LARGE_INTESTINE", "SW948_LARGE_INTESTINE"}
    for r in channels:
        assert r["normalized_column"] == r["ccle"] + "_" + r["plex"]
        assert r["signal_column"] == "rq_" + r["reporter"] + "_sn"
        assert fields[r["ccle"]] == int(r["n_plexes"])
    for plex in all_plex:
        assert {r["reporter"] for r in channels if r["plex"] == plex} == LABELS
        assert sum(r["repeat"] == "main" and r["plex"] == plex for r in raw) == 12
    counts = Counter((r["plex"], r["repeat"], r["fraction"]) for r in raw)
    for r in raw:
        assert r["file"].endswith(".raw") and int(r["fraction"]) in range(1, 13)
        assert int(r["fraction_label_count"]) == counts[r["plex"], r["repeat"], r["fraction"]]
        assert (r["repeat"] == "main") == bool(r["author_rows"])
        if r["repeat"] != "main":
            assert r["plex"] in ("TenPx01", "TenPx02") and "_" + r["repeat"] + "_" in r["file"]
    assert {k for k, n in counts.items() if n > 1} == {("TenPx08", "main", "04")}
    assert ("TenPx08", "main", "07") not in counts
    assert {r["file"] for r in raw if r["fraction_label_count"] != "1"} == {
        "f05422_Prot_08_F04.raw", "f05423_Prot_08_F04.raw"}
    assert len(read("sources")) == 21
    print("Checked 552 RAW files, 84 processed files, 378 channel assignments and 4,836,292 author rows.")
    return raw, derived, channels


def live(data):
    names = set(fetch(FTP + "files.tsv").decode().splitlines())
    sums = dict(q.split() for q in fetch(FTP + "checksum.txt").decode().splitlines() if q.strip())
    for r in data:
        # files.tsv omits the final .gz for the 42 mzTab objects. checksum.txt and the API include it.
        file_key = r["file"].removesuffix(".gz") if r["file"].endswith(".mzTab.gz") else r["file"]
        assert file_key in names and r["sha1"] == sums[r["file"]]
    print("PRIDE file and checksum lists agree on", len(data), "entries.")


def verify_gygi(path, role, raw, channels):
    if role == "protein":
        with gzip.open(path, "rt") as stream:
            reader = csv.reader(stream)
            cols = next(reader)
            assert sum(1 for _ in reader) == 12755
        for r in channels:
            assert cols[int(r["protein_csv_field"])-1] == r["normalized_column"]
            assert cols[int(r["plex_peptide_field"])-1] == r["plex"] + "_Peptides"
    if role == "peptides":
        with gzip.open(path, "rb") as f:
            cols = next(f).rstrip().split(b"\t")
            assert {r["signal_column"].encode() for r in channels} < set(cols)
            assert b"rq_131_sn" in cols and cols[25] == b"RunLoadPath"
            observed = Counter()
            for row in f:
                fields = row.rstrip(b"\n\r").split(b"\t")
                if len(fields) == 1 and not fields[0]:
                    continue
                assert len(fields) == len(cols)
                run = fields[25].rsplit(b"/", 1)[1].decode()
                assert run.endswith(".mzXML")
                observed[fields[4].decode(), run[:-6]+".raw"] += 1
        expected = {(r["plex"], r["file"]): int(r["author_rows"]) for r in raw if r["author_rows"]}
        assert dict(observed) == expected


def local(folder, raw, derived, channels):
    checked = 0
    for r in raw + derived + read("sources"):
        assert Path(r["file"]).name == r["file"]
        path = folder / r["file"]
        if not path.exists():
            continue
        assert path.stat().st_size == int(r["bytes"])
        algorithm = "sha1" if "sha1" in r else "sha256"
        with path.open("rb") as stream:
            assert hashlib.file_digest(stream, algorithm).hexdigest() == r[algorithm]
        if r.get("role") in {"protein", "peptides"}:
            verify_gygi(path, r["role"], raw, channels)
        checked += 1
    assert checked > 0, "No matching filenames"
    print("Verified", checked, "local objects.")


def workbook(path, channels):
    import openpyxl
    src, = [r for r in read("sources") if r["role"] == "key"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == src["sha256"]
    rows = list(openpyxl.load_workbook(path, read_only=True, data_only=True)["Sample_Information"].values)
    assert len(rows) == 389
    assert sum(row[3] == 0 and row[5] == "Bridge line" for row in rows[1:]) == 10
    for r in channels:
        row = rows[int(r["xlsx_row"])-1]
        assert r["ccle"] == row[1] and r["plex"] == "TenPx%02d" % row[3]
        assert r["reporter"] == str(row[4]).lower() and not row[5]
    print("Table S1 agrees on all 378 channel rows.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--files", type=Path)
    parser.add_argument("--workbook", type=Path)
    args = parser.parse_args()
    raw, derived, channels = check()
    if args.live:
        live(raw + derived)
    if args.files:
        local(args.files, raw, derived, channels)
    if args.workbook:
        workbook(args.workbook, channels)
