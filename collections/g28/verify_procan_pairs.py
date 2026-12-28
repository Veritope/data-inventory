"""Audit PXD030304 run assignments, files inside PRIDE ZIPs and selected data by range.

Only metadata is required. No downloads by default. --check-pair reads two actual
archive members, checks both CRCs without writing decompressed spectra and reports
their digests. Supply the exact WIFF path found in procan-pairs.tsv.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from http.client import IncompleteRead
import io
import json
from pathlib import Path
import re
import struct
import tempfile
import time
from urllib.request import urlopen, Request
import zipfile
import zlib

ROOT = Path(__file__).resolve().parent
FTP = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/07/PXD030304/"
PRIDE = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD030304/files?pageSize=100&page="
AUTHORS = "https://ndownloader.figshare.com/files/34411136"
SDRF = FTP + "PXD030304_community_annotated.sdrf.tsv"
KEYS = ("method", "crc32", "start", "compressed", "bytes")


def table(key):
    with (ROOT / ("procan-" + key + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def fetch(url, size=None, start=None, stop=None):
    for attempt in range(9):
        try:
            return request_data(url, size, start, stop)
        except (OSError, IncompleteRead) as error:
            if attempt == 8 or getattr(error, "code", 503) not in (408, 429, 500, 502, 503, 504):
                raise
            pause = int((getattr(error, "headers", None) or {}).get("Retry-After", 0))
            time.sleep(max(pause, min(45, 2 ** attempt)))


def request_data(url, size=None, start=None, stop=None):
    """End is exclusive. Only accept exactly the requested range."""
    assert url.startswith((FTP, PRIDE, AUTHORS))
    headers = {"User-Agent": "G28 public oncology data verification", "Accept-Encoding": "identity"}
    if start is not None:
        assert 0 <= start < stop <= size
        headers["Range"] = f"bytes={start}-{stop-1}"
    time.sleep(0.4)
    with urlopen(Request(url, headers=headers), timeout=180) as response:
        if start is not None:
            assert response.status == 206
            assert response.headers["Content-Range"] == f"bytes {start}-{stop-1}/{size}"
            data = response.read(stop-start+1)
            if len(data) != stop-start:
                raise OSError("short PRIDE byte range")
            return data
        assert response.status == 200
        data = response.read(8000001)
        assert len(data) <= 8000000
        if response.headers.get("Content-Length") and len(data) != int(response.headers["Content-Length"]):
            raise OSError("short metadata response")
        return data


def sdrf_key(row):
    name = row["comment[file uri]"].lower()
    assert row["comment[associated file uri]"].lower() == name + ".scan"
    assert name.endswith(".wiff") and row["comment[data file]"].lower() == name
    return name[:-5]


def join(path, run, sample):
    model = run.get("SIDM", "")
    status = ("unassigned" if not run else "model" if model.startswith("SIDM") else "control")
    if run:
        assert run["Automatic_MS_filename"] == path.lower()[:-5]
    if sample:
        assert sdrf_key(sample) == path.lower()[:-5].replace(" ", "")
        assert run["Cell_line"] == sample["characteristics[cell line]"]
    code = run.get("Instrument", "")
    batch = run.get("Batch", "")
    opt = sample.get("comment[instrument identifier]", "")
    lot = sample.get("characteristics[batch]", "")
    return dict(status=status, cell_line=run.get("Cell_line", ""), SIDM=model,
                author_run=run.get("Automatic_MS_filename", ""), author_instrument=code, author_batch=batch,
                sdrf_source=sample.get("source name", ""), sdrf_cellosaurus=sample.get("characteristics[cellosaurus accession]", ""),
                sdrf_instrument=opt, sdrf_batch=lot, sdrf_run=sample.get("comment[file uri]", ""),
                sdrf_join=("no_row" if not sample else "strip_space" if " " in path else "case_only"),
                instrument_agrees=str(int(code == opt)) if sample else "",
                batch_agrees=str(int(batch == lot)) if sample else "",
                instrument_in_path=str(int(code in path.upper())) if run else "")


def check():
    arcs = table("archives")
    pairs = table("pairs")
    by_name = {r["zip"]: r for r in arcs}
    assert len(arcs) == len(by_name) == 283
    assert sum(int(r["size"]) for r in arcs) == 3846542067230
    assert len(pairs) == len({r["wiff"].lower().replace(" ", "") for r in pairs}) == 6981
    assert Counter(r["status"] for r in pairs) == {"model": 5800, "control": 1064, "unassigned": 117}
    assert Counter(r["sdrf_join"] for r in pairs) == {"no_row": 1183, "case_only": 5702, "strip_space": 96}
    assigned = [p for p in pairs if p["status"] == "model"]
    assert len({p["SIDM"] for p in assigned}) == 949
    assert sum(p["instrument_in_path"] == "1" for p in assigned) == 5800
    assert sum(p["instrument_agrees"] == "0" for p in pairs) == 3253
    assert sum(p["batch_agrees"] == "0" for p in pairs) == 275
    assert sorted(p["cell_line"] for p in assigned if not p["sdrf_source"]) == ["ABC-1", "TC-71"]
    assert len({r["sdrf_source"] for r in assigned if r["sdrf_source"]}) == 949
    assert sum(p["SIDM"] == "SIDM00716" for p in assigned) == 8
    intervals = defaultdict(list)
    for r in pairs:
        path = r["wiff"]
        assert Path(path).name == path and path.lower().endswith(".wiff") and path.isprintable()
        if r["author_run"]:
            assert path.lower() == r["author_run"] + ".wiff"
            assert r["instrument_in_path"] == str(int(r["author_instrument"] in path.upper()))
        if r["sdrf_run"]:
            assert r["SIDM"].startswith("SIDM") and path.lower().replace(" ", "") == r["sdrf_run"].lower()
            for col in ("instrument", "batch"):
                assert r[col + "_agrees"] == str(int(r["author_" + col] == r["sdrf_" + col]))
        for suffix in ("wiff", "scan"):
            start = int(r[suffix + "_start"])
            size = int(r[suffix + "_compressed"])
            assert r[suffix + "_method"] == "8" and re.fullmatch("[0-9a-f]{8}", r[suffix + "_crc32"])
            assert start >= 0 and size > 0 and int(r[suffix + "_bytes"]) > 0
            intervals[r["zip"]].append((start, start + 30 + size))
    assert set(intervals) == set(by_name)
    for name, r in by_name.items():
        assert r["url"] == FTP + name and Path(name).name == name and name.endswith(".zip")
        assert re.fullmatch("[0-9a-f]{40}", r["pride_sha1"]) and re.fullmatch("[0-9a-f]{64}", r["tail_sha256"])
        assert int(r["size"])-int(r["tail_start"]) in (16384, 65536)
        spans = sorted(intervals[name])
        assert len(spans) == 2*int(r["pairs"])
        assert all(a[1] <= b[0] for a, b in zip(spans, spans[1:])) and spans[-1][1] < int(r["size"])
    print("Checked 283 ZIP indexes, 6,981 WIFF pairs, 6,864 author labels, 5,798 joint labels.")
    return by_name, pairs


def sources(arcs, pairs, folder):
    sources = table("sources")
    assert {s["url"] for s in sources} == {AUTHORS, SDRF, *(PRIDE+str(i) for i in range(3))}
    pages = {}
    for r in sources:
        url = r["url"]
        data = fetch(url) if folder is None else (folder / r["filename"]).read_bytes()
        assert len(data) == int(r["bytes"])
        if url.startswith(PRIDE):
            for row in json.loads(data):
                name = row["fileName"]
                assert name not in pages and row["projectAccessions"] == ["PXD030304"]
                pages[name] = row
        else:
            assert sha(data) == r["sha256"]
            rows = list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))
            if url == AUTHORS:
                runs = {x["Automatic_MS_filename"]: x for x in rows}
                assert len(runs) == len(rows) == 6864
            else:
                samples = {sdrf_key(x): x for x in rows}
                assert len(samples) == len(rows) == 5798
    assert len(pages) == 287
    assert len({k.replace(" ", "") for k in runs}) == len(runs)
    assert {p["author_run"] for p in pairs if p["author_run"]} == set(runs)
    assert {p["sdrf_run"].lower()[:-5] for p in pairs if p["sdrf_run"]} == set(samples)
    for name, r in arcs.items():
        raw = pages[name]
        assert int(raw["fileSizeBytes"]) == int(r["size"]) and raw["checksum"] == r["pride_sha1"]
        assert raw["accession"] == r["accession"]
        assert any(z["value"].replace("ftp:", "https:") == r["url"] for z in raw["publicFileLocations"])
    for p in pairs:
        k = p["wiff"].lower()[:-5]
        data = join(p["wiff"], runs.get(k, {}), samples.get(k.replace(" ", ""), {}))
        assert all(p[q] == v for q, v in data.items())
    print("All PRIDE and Figshare assignments agree with their respective sources.")


def directory(r, rows, cache=None):
    start, n = int(r["tail_start"]), int(r["size"])
    buf = fetch(r["url"], n, start, n) if not cache else (cache / (r["zip"]+".index")).read_bytes()
    assert len(buf) == n-start and sha(buf) == r["tail_sha256"]
    # Read only the central directory in a temporary sparse file.
    with tempfile.TemporaryFile() as f:
        f.seek(start)
        f.write(buf)
        with zipfile.ZipFile(f) as z:
            members = {x.filename: x for x in z.infolist() if not x.is_dir()}
            assert len(members) == 2*int(r["pairs"])
            for p in rows:
                for label, suffix in [("wiff", ""), ("scan", ".scan")]:
                    t = members[p["wiff"]+suffix]
                    values = (t.compress_type, f"{t.CRC:08x}", t.header_offset, t.compress_size, t.file_size)
                    assert all(p[label+"_"+k] == str(v) for k, v in zip(KEYS, values))


def verify_member(archive, row, suffix, side):
    size, url = int(archive["size"]), archive["url"]
    pos = int(row[side+"_start"])
    header = fetch(url, size, pos, pos+30)
    sig, _, flag, method, _, _, _, _, _, fnlen, xlen = struct.unpack("<I5H3I2H", header)
    assert sig == 0x04034b50 and flag & 1 == 0 and method == 8
    name = fetch(url, size, pos+30, pos+30+fnlen).decode("utf8" if flag&2048 else "cp437")
    assert name == row["wiff"]+suffix
    start = pos + 30 + fnlen + xlen
    stop = start + int(row[side+"_compressed"])
    assert stop <= size
    decoder = zlib.decompressobj(-15)
    crc = total = 0
    digest = hashlib.sha256()
    for offset in range(start, stop, 8 << 20):
        block = fetch(url, size, offset, min(offset + (8 << 20), stop))
        while block:
            raw = decoder.decompress(block, 1 << 20)
            block = decoder.unconsumed_tail
            crc = zlib.crc32(raw, crc)
            total += len(raw)
            digest.update(raw)
            assert total <= int(row[side+"_bytes"])
    assert decoder.eof and not decoder.unused_data and not decoder.flush()
    assert total == int(row[side+"_bytes"]) and f"{crc:08x}" == row[side+"_crc32"]
    print(name, total, "bytes, CRC32 valid, SHA256", digest.hexdigest(), flush=True)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--live", action="store_true", help="Replay PRIDE file list, SDRF and author metadata")
    arg.add_argument("--sources", type=Path, help="Cached source files under names in procan-sources.tsv")
    arg.add_argument("--zip", help="Verify one central directory by URL range. Pass all for every ZIP")
    arg.add_argument("--tails", type=Path, help="Cached ZIP tail files named <zip>.index")
    arg.add_argument("--check-pair", help="One literal WIFF path. Reads its compressed data and .scan by range")
    opt = arg.parse_args()
    archives, pairs = check()
    if opt.live or opt.sources:
        sources(archives, pairs, opt.sources)
    if opt.zip:
        for name in sorted(archives) if opt.zip == "all" else [opt.zip]:
            directory(archives[name], [r for r in pairs if r["zip"] == name], opt.tails)
            print(name, "directory verified", flush=True)
    if opt.check_pair:
        r, = [r for r in pairs if r["wiff"] == opt.check_pair]
        a = archives[r["zip"]]
        directory(a, [p for p in pairs if p["zip"] == r["zip"]], opt.tails)
        for lab, suf in [("wiff", ""), ("scan", ".scan")]:
            verify_member(a, r, suf, lab)
