"""Verify public GEO study matrices and compare explicitly cross-referenced assay records.

Emit aggregate checks only. Do not infer patient identities from expression profiles.
"""
from argparse import ArgumentParser
from collections import Counter
import csv
import gzip
import hashlib
from pathlib import Path
import re
import time
from urllib.request import Request, urlopen

import numpy as np


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, data):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in data:
            if r.keys() != data[0].keys():
                raise ValueError("Missing fields")
            w.writerow(r)
    print(path.name, len(data))


def obtain(cache, r, fetch):
    k, name, url = r["gse"], r["object_name"], r["url"]
    if not re.fullmatch(r"GSE\d+", k) or not re.fullmatch(k+r"(-GPL\d+)?_series_matrix\.txt\.gz", name):
        raise ValueError("Unexpected accession or filename")
    if url != f"https://ftp.ncbi.nlm.nih.gov/geo/series/{k[:-3]}nnn/{k}/matrix/{name}":
        raise ValueError("Unexpected archive URL")
    path = cache/k/name
    missing = not path.exists()
    if missing and fetch:
        time.sleep(1)
        req = Request(url, headers={"User-Agent":"Veritope-inventory/1.0 (+https://github.com/Veritope/data-inventory)"})
        with urlopen(req, timeout=150) as f:
            b = f.read(int(r["bytes"])+1)
    else:
        b = path.read_bytes()
    if len(b) != int(r["bytes"]) or hashlib.sha256(b).hexdigest() != r["sha256"]:
        raise ValueError(f"Changed file {name}")
    if missing:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b)
    return path


def matrix(path, retain):
    ids, meta, values = [], [], []
    header = {}
    n = missing = zeros = 0
    with gzip.open(path,"rt",encoding="utf-8",errors="replace",newline="") as f:
        for line in f:
            if line.startswith("!Sample_"):
                field,*cols = next(csv.reader([line],delimiter="\t"))
                if field == "!Sample_characteristics_ch1":
                    meta.append(cols)
                else:
                    header[field] = cols
            if line.startswith("!series_matrix_table_begin"):
                break
        first,*samples = next(csv.reader([next(f)],delimiter="\t"))
        if first!="ID_REF" or samples != header["!Sample_geo_accession"] or len(set(samples))!=len(samples):
            raise ValueError(f"Unaligned sample IDs in {path.name}")
        if set(header["!Sample_organism_ch1"])!={"Homo sapiens"}:
            raise ValueError("Unexpected species")
        attributes = {s:{} for s in samples}
        for cols in meta:
            for s, cell in zip(samples, cols, strict=True):
                key, sep, v = cell.partition(": ")
                if sep:
                    attributes[s][key] = v
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            label,sep,raw = line.rstrip("\r\n").partition("\t")
            if not sep or raw.count("\t")+1!=len(samples):
                raise ValueError(f"Uneven matrix at {path.name} feature {n+1}")
            label = label.strip('"')
            ids.append(label)
            # Only recognized missing tokens are mapped to NaN. Infinities are never accepted.
            raw = re.sub(r"(?<![^\t])(?:NA|N/A|null|NaN)?(?=\t|$)", "nan", raw)
            a = np.fromstring(raw,sep="\t",dtype=np.float64)
            if len(a)!=len(samples) or np.isinf(a).any():
                raise ValueError(f"Unparsed value at {path.name} feature {n+1}")
            missing += int(np.isnan(a).sum())
            zeros += int((a==0).sum())
            n += 1
            if retain:
                values.append(a)
        else:
            raise ValueError("Missing end marker")
        if f.read().strip():
            raise ValueError("Trailing data")
    name = path.name
    den = len(samples)*n
    info = dict(gse=path.parent.name, object_name=name, sample_columns=len(samples), feature_rows=n,
                unique_features=len(set(ids)), matrix_entries=den, numeric_values=den-missing,
                missing_values=missing, zero_values=zeros, header_aligned="yes")
    return info, (samples, ids, attributes, np.stack(values) if retain else None)


def compare(left, right, code, data, pairs):
    a, f, _, m = data[left]
    b, g, _, n = data[right]
    if f!=g or len(f)!=len(set(f)):
        raise ValueError("Feature alignment must be checked")
    if len(set(pairs.values()))!=len(pairs) or not pairs:
        raise ValueError("Expected a one-to-one link for this comparison")
    x = m[:,[a.index(i) for i in pairs]]
    y = n[:,[b.index(i) for i in pairs.values()]]
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Incomplete profiles")
    equal = x==y
    return dict(left_matrix=left,right_matrix=right,match_rule=code,
                linked_columns=len(pairs), shared_features=len(f), compared_values=x.size,
                equal_values=int(equal.sum()), equal_profiles=int(equal.all(axis=0).sum()))


def run(manifest, cache, out, fetch=False):
    out.mkdir(exist_ok=True, parents=True)
    inventory, comparisons, reuse, data = [], [], [], {}
    for r in rows(manifest):
        path = obtain(cache, r, fetch)
        key = path.name.partition("_")[0]
        retain = r["gse"] in {"GSE13067","GSE14333","GSE63624","GSE75315","GSE75316","GSE75317",
                              "GSE72968","GSE72969","GSE72970"}
        info, x = matrix(path, retain)
        inventory.append(info)
        if retain:
            data[key] = x
        print(path.name, info["sample_columns"], info["feature_rows"], flush=True)
    for part, parent in [("GSE72968","GSE72970"), ("GSE72969","GSE72970"),
                         ("GSE75315","GSE75317-GPL5175"), ("GSE75316","GSE75317-GPL570")]:
        ids = data[part][0]
        r = compare(part,parent,"same GSM",data,{k:k for k in ids})
        if r["equal_profiles"]!=len(ids):
            raise ValueError("Catalogued parent differs from component")
        comparisons.append(r)
    a,b = data["GSE75315"][2],data["GSE75316"][2]
    by_label = []
    for source in (a,b):
        by_label.append({v["patient id"]:v for v in source.values()})
        if len(by_label[-1])!=len(source):
            raise ValueError("Repeated label within series")
    u,v = by_label
    common = set(u)&set(v)
    for j in common:
        if u[j]["microsatellite status"]!=v[j]["microsatellite status"]:
            raise ValueError("Inconsistent MSS annotation")
    lookup = {}
    for part, target, field in [
            ("GSE75315","GSE63624","other geo code"),
            ("GSE75316","GSE13067","other geo code (gse13067)"),
            ("GSE75316","GSE14333","other geo code (gse14333)")]:
        left, right = data[part][2],data[target][2]
        matches = {k:v[field] for k,v in left.items() if v[field] in right}
        comparisons.append(compare(part,target,field,data,matches))
        lookup[target] = matches
    p,q = lookup["GSE13067"],lookup["GSE14333"]
    pairs = {p[k]:q[k] for k in b if k in p and k in q}
    comparisons.append(compare("GSE13067","GSE14333","GSE75316 cites both GSMs",data,pairs))
    for part, attrs in [("GSE75315",a),("GSE75316",b)]:
        count = Counter((w["microsatellite status"],int(w["patient id"] in common),
                         int(k in lookup["GSE63624"]),int(k in p),int(k in q)) for k,w in attrs.items())
        for (status, overlap, ref1, ref2, ref3), value in sorted(count.items()):
            reuse.append(dict(gse=part, msi_status=status, other_platform_label=overlap,
                              in_gse63624=ref1, in_gse13067=ref2, in_gse14333=ref3, records=value))
    save(out/"array-coverage.tsv",inventory)
    save(out/"array-comparisons.tsv",comparisons)
    save(out/"array-reuse.tsv",reuse)


if __name__=="__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("manifest",type=Path)
    cli.add_argument("cache",type=Path)
    cli.add_argument("out",type=Path)
    cli.add_argument("--fetch",action="store_true",help="Download missing originals, requiring pinned lengths and checksums")
    args=cli.parse_args()
    run(args.manifest,args.cache,args.out,args.fetch)
