"""Check the size difference between GSE283955 quantification and archived read pairs.

 --files DIR rechecks the GEO tarball and all 12 Salmon tables independently.
 --archives DIR optionally rechecks complete .sra streams against NCBI hashes.
 --live requeries the public NCBI metadata. No raw read content is reported.
"""
import argparse
import csv
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import tarfile
import time
from urllib.request import Request, urlopen

from verify_lung_model_runs import read, check as check_runs

HERE = Path(__file__).resolve().parent
TABLE = "lung-model-depth.tsv"
SERIES = "GSE283955"


def manifest():
    with (HERE / TABLE).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def md5_sha(path):
    md = hashlib.md5()
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for buf in iter(lambda: stream.read(1 << 20), b""):
            md.update(buf)
            sha.update(buf)
    return md.hexdigest(), sha.hexdigest()


def quantify(content):
    """Exact decimal summation of fractional read allocations, independent of their rounding."""
    head, *data = gzip.decompress(content).splitlines()
    assert head == b"Name\tLength\tEffectiveLength\tTPM\tNumReads"
    identifiers = set()
    reads, tpm = Decimal(0), Decimal(0)
    for line in data:
        key, size, eff, norm, assigned = line.split(b"\t")
        assert key not in identifiers and key.startswith(b"ENST")
        identifiers.add(key)
        x = Decimal(assigned.decode())
        y = Decimal(norm.decode())
        assert x >= 0 and y >= 0 and int(size) > 0
        reads += x
        tpm += y
    assert abs(tpm - 1000000) < 1
    return len(data), reads, tpm


def check(values):
    rr, ff, mm, ee = (read(k) for k in ["runs", "files", "members", "excluded"])
    check_runs(rr, ff, mm, ee)
    runs = {q["run"]: q for q in rr if q["series"] == SERIES}
    items = {q["name"]: q for q in mm if q["series"] == SERIES}
    assert len(values) == len(runs) == len(items) == 12
    assert {q["run"] for q in values} == set(runs)
    assert sum(int(a["spots"]) for a in values) == 4797152
    ratios = []
    for q in values:
        r = runs[q["run"]]
        assert r["layout"] == "PAIRED"
        assert all(q[k] == r[k] for k in ["gsm", "run", "spots", "bases"])
        assert q["file"] == r["members"]
        assert int(q["features"]) + 1 == int(items[q["file"]]["lines"])
        assert q["member_sha256"] == items[q["file"]]["sha256"]
        assert len(bytes.fromhex(q["sra_md5"])) == 16
        assert len(bytes.fromhex(q["sra_sha256"])) == 32 and int(q["sra_bytes"]) > 0
        assert int(q["bio_reads"]) == 2 * int(q["spots"])
        assert abs(Decimal(q["summed_TPM"]) - 1000000) < 1
        ratio = Decimal(q["summed_NumReads"]) / int(q["spots"])
        assert q["NumReads_per_spot"] == f"{ratio:.6f}"
        ratios.append(ratio)
    assert 89 < min(ratios) < 90 and 103 < max(ratios) < 104
    print(f"Checked 12 paired libraries with Salmon sums {min(ratios):.2f} to {max(ratios):.2f} times the archived spots.")


def check_files(values, folder):
    src, = [r for r in read("files") if r["series"] == SERIES]
    p = folder / src["file"]
    assert p.stat().st_size == int(src["bytes"]) and md5_sha(p)[1] == src["sha256"]
    members = {r["file"]: r for r in values}
    with tarfile.open(p) as f:
        for item in f:
            if item.isdir():
                continue
            assert item.isfile()
            q = members.pop(item.name)
            buf = f.extractfile(item).read()
            assert hashlib.sha256(buf).hexdigest() == q["member_sha256"]
            n, r, t = quantify(buf)
            assert n == int(q["features"])
            assert r == Decimal(q["summed_NumReads"]) and t == Decimal(q["summed_TPM"])
    assert not members
    print("Twelve published NumReads and TPM sums agree.")


def live(run):
    url = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=" + run
    req = Request(url, headers={"User-Agent": "Veritope-public-metadata-check/1.0"})
    for trial in range(6):
        time.sleep(min(30, 0.7 * 2 ** trial))
        try:
            with urlopen(req, timeout=40) as response:
                obj = json.load(response)
            assert obj["result"][0]["bundle"] == run
            file, = [r for r in obj["result"][0]["files"] if r["type"] == "sra"]
            return file["size"], file["md5"]
        except OSError:
            if trial == 5:
                raise


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--files", type=Path)
    cli.add_argument("--archives", type=Path)
    cli.add_argument("--live", action="store_true")
    args = cli.parse_args()
    m = manifest()
    check(m)
    if args.files:
        check_files(m, args.files)
    if args.archives:
        for row in m:
            path = args.archives / (row["run"] + ".sra")
            assert path.stat().st_size == int(row["sra_bytes"])
            assert md5_sha(path) == (row["sra_md5"], row["sra_sha256"])
        print("All 12 archive hashes agree.")
    if args.live:
        for row in m:
            assert live(row["run"]) == (int(row["sra_bytes"]), row["sra_md5"])
        print("NCBI archive sizes and MD5 values agree.")
