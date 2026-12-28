"""Cross-check the public SRA routes of all three G28 FANTOM5 library lists.

By default validate the checked-in snapshot offline. With --live, compare archive metadata,
not raw file bytes, to the current public NCBI locator. A mismatch requires review.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import time
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
TOTALS = {"neuron": 48, "lineage": 132, "atlas": 1020}
EXPECTED = "d82150613ed1797841e5dded788ba262f85eb4cd7c2aca14e48b547ab45dfcfd"


def records(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def sources():
    for table, size in TOTALS.items():
        rows = list(records(f"fantom5-{table}-runs.tsv"))
        assert len(rows) == size
        for row in rows:
            yield dict(table=table, **{k: row[k] for k in ("cage_id", "series", "run")})


def check_online(row):
    req = Request(row["sdl"], headers={"User-Agent": "G28 FANTOM5 run metadata audit"})
    with urlopen(req, timeout=70) as response:
        data = json.load(response)
    run, = data["result"]
    assert run["bundle"] == row["run"] and run["status"] == 200
    file, = [f for f in run["files"] if f["type"] == "sra" and f["accession"] == row["run"]]
    assert str(file["size"]) == row["sra_bytes"] and file["md5"] == row["sra_md5"]
    assert any(q["service"] == "s3" and q["link"] == row["sra_https"] for q in file["locations"])


def verify(live=False, selected=None):
    data = list(records("fantom5-sra.tsv"))
    assert len(data) == len({r["run"] for r in data}) == len({r["cage_id"] for r in data}) == 1200
    if selected is not None:
        assert selected in {r["run"] for r in data}
    digest = hashlib.sha256()
    for source, row in zip(sources(), data, strict=True):
        assert all(row[k] == v for k, v in source.items())
        run = row["run"]
        assert re.fullmatch(r"DRR\d+", run)
        assert row["sdl"] == "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=" + run
        assert row["sra_https"] == f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
        assert int(row["sra_bytes"]) > 0 and re.fullmatch("[a-f0-9]{32}", row["sra_md5"])
        digest.update(f"{run}\t{row['sra_bytes']}\t{row['sra_md5']}\n".encode("ascii"))
        if live and (selected is None or run == selected):
            try:
                check_online(row)
            except Exception as err:
                raise RuntimeError("Review the current SRA metadata for " + run) from err
            time.sleep(0.8)
    assert digest.hexdigest() == EXPECTED
    return {t: sum(int(r["sra_bytes"]) for r in data if r["table"] == t) for t in TOTALS}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--run", help="Limit --live to one run accession")
    args = parser.parse_args()
    if args.run and not args.live:
        parser.error("--run is used with --live")
    totals = verify(args.live, args.run)
    print("Verified 1,200 FANTOM5 SRA metadata rows with", sum(totals.values()), "archive bytes.")
    print(totals)
