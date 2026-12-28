"""Check the Sheffield ORDA 25612722 v2 file map, without clinical records.
--live verifies both JSON responses. --prefixes also checks 9,313,842 bytes.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import time
from urllib.request import Request, urlopen
import zlib

MANIFEST = "https://api.figshare.com/v2/articles/25612722/versions/2"
LIST = MANIFEST + "/files?page_size=1000"
DOI = "10.15131/shef.data.25612722.v2"
DIGEST = "e7dc36b2a1ef56a83e84664eb131b8b882417dadcca1a4a596ce3f16bf96da58"
FILE = Path(__file__).with_name("utr-files.tsv")


def require(value, message):
    if not value:
        raise ValueError(message)


def catalog(article, files):
    require(article["doi"] == DOI and article["version"] == 2, "Unexpected release")
    require(article["license"]["name"] == "CC BY 4.0" and article["is_public"], "Access changed")
    dirs = article["folder_structure"]
    require(len(files) == len(article["files"]) == len(dirs) == 157, "File count")
    require({q["id"]: q for q in files} == {q["id"]: q for q in article["files"]}, "List mismatch")
    out = []
    for f in sorted(files, key=lambda x: x["id"]):
        file_id = str(f["id"])
        folder = dirs[file_id]
        require(f["computed_md5"] == f["supplied_md5"], "Provider MD5 mismatch")
        require(not f["is_link_only"] and f["size"] > 0, "Unexpected link or size")
        require(f["download_url"] == "https://ndownloader.figshare.com/files/" + file_id, file_id)
        out.append(dict(file_id=file_id, folder=folder, filename=f["name"], bytes=str(f["size"]),
                        md5=f["computed_md5"], https=f["download_url"]))
    return out


def verify(rows):
    require(len(rows) == len({t["file_id"] for t in rows}) == 157, "File ID count")
    require(len({(t["folder"], t["filename"]) for t in rows}) == 157, "Path collision")
    require(len({t["filename"] for t in rows}) == 56, "Name count")
    require(len({t["md5"] for t in rows}) == 154, "Digest count")
    require(sum(int(t["bytes"]) for t in rows) == 140245436520, "Size mismatch")
    require(sum(int(t["checked_bytes"]) for t in rows) == 9313842, "Prefix count")
    require(len({t["folder"] for t in rows if t["folder"] and "/" not in t["folder"]}) == 20,
            "Cohort folders")
    h = hashlib.sha256()
    for r in rows:
        require(r["https"] == "https://ndownloader.figshare.com/files/" + r["file_id"], r["file_id"])
        require(r["file_id"].isnumeric() and int(r["first_fields"]) > 0, r["file_id"])
        require(int(r["checked_bytes"]) == min(65536, int(r["bytes"])), r["file_id"])
        for field, n in (("prefix_sha256", 32), ("md5", 16)):
            require(len(bytes.fromhex(r[field])) == n, field)
        h.update(("\t".join(r[k] for k in sorted(r)) + "\n").encode())
    require(h.hexdigest() == DIGEST, "Snapshot digest")
    print("Verified 157 file IDs with 56 filenames in 20 cohort folders and the accompanying annotation files.")


def request(url, n=None, size=None):
    time.sleep(1.25)
    headers = {"User-Agent": "Veritope G28 ORDA public file index", "Accept-Encoding": "identity"}
    if n and n < size:
        headers["Range"] = f"bytes=0-{n-1}"
    with urlopen(Request(url, headers=headers), timeout=120) as res:
        if "Range" in headers:
            require(res.status == 206 and res.headers.get("Content-Range") ==
                    f"bytes 0-{n-1}/{size}", "Server did not return the requested range")
        else:
            require(res.status == 200, url)
        return res.read(n+1) if n else res.read()


def prefix(r, payload):
    size = int(r["bytes"])
    n = int(r["checked_bytes"])
    require(len(payload) == n, "Prefix length")
    require(hashlib.sha256(payload).hexdigest() == r["prefix_sha256"], r["file_id"])
    if n == size:
        require(hashlib.md5(payload).hexdigest() == r["md5"], "Provider MD5")
    if r["filename"].endswith(".gz"):
        payload = zlib.decompressobj(31).decompress(payload, 2**20)
    first = payload.split(b"\n", 1)[0].rstrip(b"\r")
    require(first and int(r["first_fields"]) == first.count(b"\t") + 1, "First row field count")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--live", action="store_true")
    ap.add_argument("--prefixes", action="store_true")
    args = ap.parse_args()
    with FILE.open(encoding="utf8", newline="") as f:
        saved = list(csv.DictReader(f, delimiter="\t"))
    verify(saved)
    if args.live or args.prefixes:
        live = catalog(json.loads(request(MANIFEST)), json.loads(request(LIST)))
        for r, source in zip(saved, live, strict=True):
            require(all(r[k] == v for k, v in source.items()), source["file_id"])
        print("Folder paths, sizes, URLs and MD5 values agree with both public APIs.")
    if args.prefixes:
        for r in saved:
            prefix(r, request(r["https"], int(r["checked_bytes"]), int(r["bytes"])))
        print("All stored file prefixes agree. This does not verify the rest of each file.")
