"""Stream a public GEO TAR without extracting CEL files or publishing sample-level hashes."""
from argparse import ArgumentParser
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re
import tarfile
import time
from urllib.request import Request, urlopen
from urllib.error import HTTPError
import http.client
from arrays import rows, save, obtain

AGENT = "Veritope-inventory/1.0 (+https://github.com/Veritope/data-inventory)"
CHUNK = 24*1024*1024


def blocks(url, length):
    pos = failures = 0
    while pos < length:
        last = min(pos + CHUNK, length)
        r = Request(url,headers={"Range": f"bytes={pos}-{last-1}", "User-Agent":AGENT, "Accept-Encoding":"identity"})
        time.sleep(.8)
        try:
            with urlopen(r,timeout=100) as response:
                if response.status != 206 or response.headers["Content-Range"]!=f"bytes {pos}-{last-1}/{length}":
                    raise ValueError("Provider returned a different range")
                b = response.read(last-pos+1)
                if len(b)!=last-pos:
                    raise EOFError("Short range")
            yield b
            pos = last
            failures = 0
            if pos//CHUNK % 16 == 0:
                print(f"{pos:,} / {length:,}", flush=True)
        except (OSError, EOFError, http.client.IncompleteRead) as e:
            if failures >= 4 or (isinstance(e, HTTPError) and e.code not in (408,429,500,502,503,504)):
                raise
            failures += 1
            wait = 2**failures
            if isinstance(e,HTTPError) and e.code==429:
                wait = max(wait,int(e.headers.get("Retry-After","60")))
            time.sleep(wait)


class Stream:
    def __init__(self, source):
        self.source = iter(source)
        self.buffer = io.BytesIO()
        self.seen = 0
        self.sha = hashlib.sha256()

    def read(self,n):
        data = self.buffer.read(n)
        while len(data)<n:
            b = next(self.source,None)
            if b is None:
                break
            self.seen += len(b)
            self.sha.update(b)
            self.buffer = io.BytesIO(b)
            data += self.buffer.read(n-len(data))
        return data


def check(gse, size, local=None):
    if not re.fullmatch("GSE[0-9]+", gse):
        raise ValueError("Unexpected accession")
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/{gse}_RAW.tar"
    def local_data():
        with local.open("rb") as f:
            while b := f.read(CHUNK):
                yield b
    s = Stream(local_data() if local else blocks(url,size))
    data = {}
    with tarfile.open(fileobj=s,mode="r|",bufsize=1024*1024) as t:
        for p in t:
            match = re.fullmatch(r"(GSM[0-9]+)[^/]*\.cel\.gz",p.name,re.I)
            if not p.isfile() or not match or p.size>60_000_000 or match[1] in data:
                raise ValueError("Unexpected member")
            with t.extractfile(p) as f:
                payload=f.read()
            with gzip.GzipFile(fileobj=io.BytesIO(payload)) as f:
                cel=f.read(120_000_001)
            if not 0 < len(cel) <= 120_000_000 or len(payload)!=p.size:
                raise ValueError("Unexpected CEL size")
            data[match[1]] = [hashlib.sha256(payload).hexdigest(),hashlib.sha256(cel).hexdigest(),len(payload),len(cel)]
    while b := s.read(1024*1024):
        if any(b):
            raise ValueError("Unexpected archive trailer")
    if s.seen!=size:
        raise ValueError("Truncated TAR")
    receipt = dict(gse=gse, url=url, bytes=size, sha256=s.sha.hexdigest(), cel_files=len(data),
                   gzip_bytes=sum(r[2] for r in data.values()), cel_bytes=sum(r[3] for r in data.values()))
    print(gse, receipt["cel_files"],receipt["sha256"],flush=True)
    return receipt,data


def mapping(cache, source, expected, fetch=False):
    labels = {}
    for r in rows(source/"array-inputs.tsv"):
        g = r["gse"]
        if g not in expected:
            continue
        path = obtain(cache,r,fetch)
        if g in labels:
            raise ValueError("Expected a single matrix per series")
        ids = []
        annotations = []
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    break
                if line.startswith("!Sample_geo_accession"):
                    ids = next(csv.reader([line], delimiter="\t"))[1:]
                if line.startswith("!Sample_characteristics_ch1"):
                    annotations.append(next(csv.reader([line], delimiter="\t"))[1:])
        if set(ids)!=set(expected[g]) or len(ids)!=len(expected[g]):
            raise ValueError("Archive and matrix accessions differ")
        attrs = {k:{} for k in ids}
        for values in annotations:
            for k,value in zip(ids,values,strict=True):
                field,_,data = value.partition(": ")
                if field.startswith("other geo code"):
                    attrs[k][field] = data
        labels[g]=attrs
    return labels


def compare_archives(cache, source, detail, fetch=False):
    meta = mapping(cache,source,detail,fetch)
    result=[]
    lookups={}
    def compare(left,right,field,pairs):
        if not pairs or len(pairs)!=len(set(pairs.values())):
            raise ValueError("Expected one-to-one external labels")
        matches = [(detail[left][a],detail[right][b]) for a,b in pairs.items()]
        # Apply only the supplied archive links, without looking for additional identities.
        result.append(dict(left_gse=left,right_gse=right,match_rule=field,linked_columns=len(pairs),
                    equal_gzip=sum(a[0]==b[0] for a,b in matches),
                    equal_cel=sum(a[1]==b[1] for a,b in matches),
                    equal_cel_size=sum(a[3]==b[3] for a,b in matches)))
    for left,right,field in [("GSE75315","GSE63624","other geo code"),
            ("GSE75316","GSE13067","other geo code (gse13067)"),
            ("GSE75316","GSE14333","other geo code (gse14333)")]:
        pairs={k:attrs[field] for k,attrs in meta[left].items() if attrs[field] in detail[right]}
        compare(left,right,field,pairs)
        lookups[right]=pairs
    a,b=lookups["GSE13067"],lookups["GSE14333"]
    compare("GSE13067","GSE14333","GSE75316 cites both GSMs",{a[k]:b[k] for k in a.keys() & b.keys()})
    return result


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("sources", type=Path, help="Folder containing array-inputs.tsv and array-archives.tsv")
    cli.add_argument("cache", type=Path, help="Local GEO/GSE... inputs under accession directories")
    cli.add_argument("out", type=Path)
    cli.add_argument("--fetch", action="store_true", help="Stream missing TARs and retrieve missing matrix files")
    args=cli.parse_args()
    data={}
    for r in rows(args.sources/"array-archives.tsv"):
        g = r["gse"]
        if not re.fullmatch(r"GSE[0-9]+",g):
            raise ValueError("Bad series accession")
        p = args.cache / g / (g+"_RAW.tar")
        if not p.exists() and not args.fetch:
            raise FileNotFoundError(p)
        receipt,detail=check(g,int(r["bytes"]),p if p.exists() else None)
        if any(str(v)!=r[k] for k,v in receipt.items()):
            raise ValueError(f"Changed archive {g}")
        data[g]=detail
    aggregate=compare_archives(args.cache,args.sources,data,args.fetch)
    args.out.mkdir(exist_ok=True,parents=True)
    save(args.out/"array-duplicates.tsv",aggregate)


if __name__=="__main__":
    main()
