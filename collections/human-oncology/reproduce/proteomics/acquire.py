"""Fetch and verify selected CC0 PRIDE inputs. No archive members are extracted by name."""
import argparse
import csv
import hashlib
import http.client
import io
from pathlib import Path
import re
import time
from urllib.parse import urlsplit
from urllib.request import Request, urlopen
from urllib.error import HTTPError
import zipfile

HERE = Path(__file__).resolve().parent
AGENT = "Veritope-inventory/1.0 (+https://github.com/Veritope/data-inventory)"
LIMIT = 6_000_000
_previous = 0.


def chunks(url, start, stop, size):
    """Strict half-open range reads. Preserve partial progress across truncated replies."""
    global _previous
    if urlsplit(url).netloc != "ftp.pride.ebi.ac.uk" or not url.startswith("https://"):
        raise ValueError("Expected an HTTPS PRIDE URL")
    if not 0 <= start < stop <= size:
        raise ValueError("Invalid byte interval")
    errors = 0
    while start < stop:
        end = min(start + LIMIT, stop)
        req = Request(url, headers={"Range": f"bytes={start}-{end-1}", "Accept-Encoding": "identity",
                                    "User-Agent": AGENT})
        time.sleep(max(0, 1.12-(time.monotonic()-_previous)))
        _previous = time.monotonic()
        try:
            with urlopen(req, timeout=110) as r:
                header = r.headers.get("Content-Range")
                if r.status == 206:
                    if header != f"bytes {start}-{end-1}/{size}":
                        raise ValueError("Provider returned another range")
                elif not (r.status == 200 and start == 0 and end == size):
                    raise ValueError("Server did not honor Range")
                if r.headers.get("Content-Encoding", "identity") != "identity":
                    raise ValueError("Unexpected transport encoding")
                left = end - start
                while left:
                    block = r.read(min(262144, left))
                    if not block:
                        raise EOFError("Incomplete range")
                    yield block
                    left -= len(block)
                    start += len(block)
                    errors = 0
                if r.read(1):
                    raise ValueError("Excess range content")
        except (EOFError, OSError, http.client.IncompleteRead, HTTPError) as exc:
            errors += 1
            if errors > 5:
                raise
            wait = 2**errors
            if isinstance(exc, HTTPError):
                if exc.code not in (408, 416, 429, 500, 502, 503, 504):
                    raise
                if exc.code == 429:
                    seconds = exc.headers.get("Retry-After", "45")
                    wait = max(wait, int(seconds) if seconds.isdigit() else 60)
            time.sleep(wait)


class Archive(io.RawIOBase):
    """A small read-through buffer for a public archive's directory and selected members."""
    def __init__(self, url, size):
        self.url, self.size = url, int(size)
        self._at = self._base = self.transferred = 0
        self._data = b""

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self._at

    def seek(self, offset, whence=0):
        pos = [0, self._at, self.size][whence] + offset
        if pos < 0:
            raise ValueError("Negative archive position")
        self._at = pos
        return self._at

    def read(self, n=-1):
        a = self._at
        b = self.size if n is None or n < 0 else min(self.size, a+n)
        if b <= a:
            return b""
        if b-a > 6_000_000:
            raise ValueError("Oversized archive read")
        if not (a >= self._base and b <= self._base+len(self._data)):
            self._base = max(0, min(a, self.size-192000))
            end = min(self.size, max(b, self._base + 3800000))
            self._data = b"".join(chunks(self.url, self._base, end, self.size))
            self.transferred += len(self._data)
            if len(self._data) != end-self._base:
                raise ValueError("Truncated archive read")
        self._at = b
        return self._data[a-self._base:b-self._base]


def member(z, info, output):
    if info.file_size > 175_000_000 or info.compress_type not in [zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED]:
        raise ValueError("Unexpected size or compression")
    # ZipExtFile checks the member CRC. Ignore every supplied extraction path.
    with z.open(info) as inp, output.open("wb") as out:
        n = 0
        while data := inp.read(1024*1024):
            n += len(data)
            if n > info.file_size:
                raise ValueError("Excess ZIP content")
            out.write(data)
        if n != info.file_size:
            raise ValueError("Short ZIP payload")


def digest(file, algorithm="sha256"):
    with file.open("rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()


def fetch(url, size, target, progress=False):
    start = target.stat().st_size if target.exists() else 0
    if start == size:
        return
    mark = start
    with target.open("ab") as out:
        for block in chunks(url, start, size, size):
            out.write(block)
            if progress and out.tell()-mark >= 25_000_000:
                mark = out.tell()
                print(target.name, mark, "of", size, flush=True)


def verify(row, path):
    if path.stat().st_size != int(row["bytes"]) or digest(path) != row["sha256"]:
        raise ValueError(f"Unexpected content for {path.name}")
    if not row["member"] and row["provider_sha1"] and digest(path, "sha1") != row["provider_sha1"]:
        raise ValueError("Provider SHA-1 mismatch")


def main(args):
    with (args.sources / "protein-inputs.tsv").open(encoding="utf-8", newline="") as f:
        inputs = list(csv.DictReader(f, delimiter="\t"))
    if args.project:
        inputs = [row for row in inputs if row["pxd"] in args.project]
        if {row["pxd"] for row in inputs} != set(args.project):
            raise ValueError("Unknown project")
    if not args.project and not (args.all or args.plan or args.offline):
        raise ValueError("Choose --project PXD... or --all")
    print(len(inputs), "files or ZIP members,", sum(int(r["bytes"]) for r in inputs), "output bytes")
    archives = {}
    for row in inputs:
        pxd, name = row["pxd"], row["local_file"]
        if not re.fullmatch(r"PXD[0-9]{6}", pxd) or Path(name).name != name or name in (".", "..") or "\\" in name:
            raise ValueError("Unexpected input name")
        path = args.cache / pxd / name
        if args.plan:
            print(pxd, name, row["bytes"], row["verification"])
            continue
        if path.is_file() or args.offline:
            verify(row, path)
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        stage = path.with_name(path.name + ".part")
        url, size = row["url"], int(row["object_bytes"])
        if row["member"]:
            if url not in archives:
                archives[url] = zipfile.ZipFile(Archive(url, size))
            reader = archives[url]
            matches = [x for x in reader.infolist() if x.filename == row["member"]]
            if len(matches) != 1 or matches[0].file_size != int(row["bytes"]) or f"{matches[0].CRC:08x}" != row["crc32"]:
                raise ValueError("Archive member changed")
            member(reader, matches[0], stage)
        else:
            fetch(url, size, stage, True)
        verify(row, stage)
        stage.replace(path)
        print("Verified", pxd, name, flush=True)
    for z in archives.values():
        z.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--sources", type=Path, default=HERE, help="Folder with protein-inputs.tsv")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--project", action="append", help="Select a PRIDE accession. Repeatable.")
    g.add_argument("--all", action="store_true")
    p.add_argument("--plan", action="store_true")
    p.add_argument("--offline", action="store_true")
    main(p.parse_args())
