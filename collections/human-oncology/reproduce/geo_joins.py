"""Verify selected GEO column maps with public source metadata. Emit aggregates only."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from pathlib import Path
import re
import tarfile
import time
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
import zipfile
import zlib

import numpy as np

from arrays import matrix, rows, save


def require(test, message):
    if not test:
        raise ValueError(message)


def obtain(r, cache, fetch):
    g, name, url = r["gse"], r["object_name"], r["source_url"]
    require(re.fullmatch(r"GSE[0-9]+", g) and re.fullmatch(g + r"_[A-Za-z0-9_.-]+", name), "Bad name")
    part = "matrix" if name == g + "_series_matrix.txt.gz" else "suppl"
    require(url == f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/{part}/{name}", "Unexpected source")
    size, total = int(r["checked_bytes"]), int(r["object_bytes"])
    prefix = r["verification"] == "header prefix"
    require(0 < size <= total and prefix == (size < total), "Invalid size")
    dst = cache / g / (name + (".head" if prefix else ""))
    if not dst.exists() and fetch:
        time.sleep(1)
        headers = {"User-Agent": "Veritope-inventory/1.0 (+https://github.com/Veritope/data-inventory)"}
        if prefix:
            headers["Range"] = f"bytes=0-{size-1}"
        with urlopen(Request(url, headers=headers), timeout=200) as reply:
            if prefix:
                require(reply.status == 206 and reply.getheader("Content-Range") == f"bytes 0-{size-1}/{total}",
                        "Unexpected header response")
            data = reply.read(size+1)
        require(len(data) == size and hashlib.sha256(data).hexdigest() == r["sha256"], f"Source changed {name}")
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(data)
    h = hashlib.sha256()
    with dst.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    require(dst.stat().st_size == size and h.hexdigest() == r["sha256"], f"Check failed {name}")
    return dst


def meta(path):
    columns, traits = {}, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            key, *values = next(csv.reader([line], delimiter="\t"))
            if key == "!Sample_characteristics_ch1":
                traits.append(values)
            elif key in {"!Sample_title", "!Sample_geo_accession", "!Sample_description", "!Sample_organism_ch1"}:
                columns[key[8:]] = values
    ids = columns["geo_accession"]
    require(ids and len(set(ids)) == len(ids) and set(columns["organism_ch1"]) == {"Homo sapiens"},
            "Unexpected sample headers")
    require(all(len(col) == len(ids) for col in list(columns.values())+traits), "Column mismatch")
    result = {}
    for i,key in enumerate(ids):
        entry = {k:vals[i] for k, vals in columns.items()}
        for col in traits:
            attr, sep, value = col[i].partition(": ")
            if sep:
                entry[attr] = value
        result[key] = entry
    return result


def workbook(path):
    with zipfile.ZipFile(path) as z:
        def sheet(xml):
            require(z.getinfo(xml).file_size < 2_000_000, "Workbook too large")
            return ET.fromstring(z.read(xml))
        strings = ["".join(t.itertext()) for t in sheet("xl/sharedStrings.xml").findall(".//{*}si")]
        for row in sheet("xl/worksheets/sheet1.xml").findall(".//{*}row"):
            out = {}
            for cell in row.findall("{*}c"):
                k, v = re.sub(r"\d", "", cell.get("r")), cell.findtext("{*}v")
                if k in "BCL" and len(k) == 1 and v is not None:
                    out[k] = strings[int(v)] if cell.get("t") == "s" else v
            if "C" in out and out.get("L","").isdigit():
                yield out


DATE = re.compile(r"(?:[0-3]?[0-9][/-](?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)|"
                  r"(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[/-][0-3]?[0-9])", re.I)


def plain(label):
    return re.sub("[^a-z0-9]", "", label.lower())


def data_table(path, start=1, skip=0, unlabeled_key=False):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        for _ in range(skip):
            next(f)
        reader = csv.reader(f, delimiter="," if path.name.endswith(".csv.gz") else "\t")
        names = next(reader)[0 if unlabeled_key else start:]
        require(names and all(names) and len(set(names))==len(names), "Invalid column labels")
        features, vals = [], []
        for row in reader:
            require(len(row) == start+len(names) and row[0], f"Unexpected width {path.name}")
            features.append(row[0])
            vals.append([float(x) if x else np.nan for x in row[start:]])
    a = np.asarray(vals, dtype=np.float64)
    require(not np.isinf(a).any() and np.nanmin(a) >= 0, "Nonfinite or negative number")
    return names, features, a


def stats(name, kind, features, a):
    n = a.size
    return dict(object_name=name, quantity=kind, feature_rows=len(features), distinct_features=len(set(features)),
                date_like_labels=sum(bool(DATE.fullmatch(s)) for s in features), sample_columns=a.shape[1],
                matrix_entries=n, missing_values=int(np.isnan(a).sum()), zero_values=int((a==0).sum()),
                noninteger_values=int(((a != np.floor(a)) & np.isfinite(a)).sum()))


def linked(names, expected, rule):
    require(all(expected) and len(set(expected)) == len(expected) and set(names) <= set(expected), rule)
    return sum(a==b for a,b in zip(names, (k for k in expected if k in set(names)), strict=True))


def overlap(first, second, columns, shared, equal, rule):
    return dict(first_file=first, second_file=second, match_rule=rule, linked_columns=columns,
                shared_features=shared, compared_values=columns*shared, equal_values=equal)


def single_counts(path):
    """Scan each decompressed row. Accept nonnegative integers only."""
    genes = set()
    zero = total = maximum = 0
    with gzip.open(path, "rb") as f:
        key, *cells = f.readline().decode().rstrip("\r\n").split("\t")
        if key != "Index" or not cells or len(set(cells)) != len(cells):
            raise ValueError("Missing or duplicate UMI key")
        width = len(cells)
        for row in f:
            name, sep, raw = row.rstrip(b"\r\n").partition(b"\t")
            if not name or not sep or name in genes or raw.count(b"\t") != width - 1:
                raise ValueError("Missing or duplicate label, or uneven UMI table")
            if (not raw or raw[0]==9 or raw[-1]==9 or b"\t\t" in raw
                    or raw.translate(None, b"0123456789\t") or re.search(rb"[0-9]{19}",raw)):
                raise ValueError("Invalid UMI count")
            values = np.fromstring(raw, sep="\t", dtype=np.int64)
            if values.size != width or values.min() < 0:
                raise ValueError("Invalid numeric column")
            zero += width - np.count_nonzero(values)
            total += int(values.sum())
            maximum = max(maximum, int(values.max()))
            genes.add(name)
    return cells, len(genes), zero, total, maximum


def audit_cells(files, sample, tables, assess):
    workbook_path = next(p for p in files if p.name.endswith(".xlsx"))
    ann_path = next(p for p in files if "cell_annotation" in p.name)
    raw = next(p for p in files if "raw_UMI" in p.name)
    norm = next(p for p in files if p.name.endswith(".head"))
    key_map = {r["title"]:r for r in sample.values()}
    counts, patient = {}, set()
    for s in workbook(workbook_path):
        require(s["C"] in key_map and key_map[s["C"]]["patient id"] == s["B"], "Workbook mismatch")
        require(s["C"] not in counts, "Duplicate workbook key")
        counts[s["C"]] = int(s["L"])
        patient.add(s["B"])
    require(len(counts)==len(sample), "Incomplete workbook")
    annotation, bars = {}, Counter()
    with gzip.open(ann_path, "rt") as inp:
        for item in csv.DictReader(inp, delimiter="\t"):
            k, b, code = item["Index"], item["Barcode"], item["Sample"]
            require(k == b+"_"+code and k not in annotation, "Invalid composite cell key")
            require(item["Sample_Origin"] == key_map[code]["tissue origin abbrevation"], "Tissue mismatch")
            bars[b] += 1
            annotation[k] = (code, item["Sample_Origin"], item["Cell_type"])
    require(counts == Counter(x[0] for x in annotation.values()), "Cell totals disagree")
    data = zlib.decompressobj(31).decompress(norm.read_bytes(), 8_000_000)
    require(b"\n" in data, "Need a complete header")
    title, *norm_keys = data.split(b"\n",1)[0].decode().rstrip("\r").split("\t")
    require(title=="Index", "Unexpected matrix header")
    keys, n, zeros, total, maximum = single_counts(raw)
    require(set(annotation) == set(keys) and keys == norm_keys, "Cell names disagree")
    size = len(keys)
    tables.append(dict(object_name=raw.name, quantity="raw UMI", feature_rows=n, distinct_features=n,
                       date_like_labels=None, sample_columns=size, matrix_entries=size*n, missing_values=0,
                       zero_values=zeros, noninteger_values=0))
    assess("workbook sample totals", len(counts), len(sample), "sample", "Every workbook count agrees with the cell table.")
    assess("distinct workbook patient labels", len(patient), None, "label", "Lung adenocarcinoma comparator.")
    assess("rows sharing a barcode", sum(v for v in bars.values() if v>1), size, "cell",
           "A barcode can recur in different samples.")
    assess("repeated barcodes", sum(v>1 for v in bars.values()), len(bars), "barcode",
           "Distinct barcodes occurring in more than one sample.")
    assess("composite keys linked", len(annotation), size, "cell", "Index equals barcode, underscore and sample.")
    assess("raw and normalized header positions", len(norm_keys), size, "cell",
           "The normalized matrix check covers the complete header in a compressed prefix only.")
    assess("cell keys aligned by position", sum(a==b for a,b in zip(keys,annotation)), size, "cell",
           "Actual raw order compared with file order in the annotations.")
    for j,level in enumerate(("sample","tissue origin","cell type")):
        matched = sum(annotation[a][j] == annotation[b][j] for a,b in zip(keys,annotation))
        assess(level+" errors by position", size-matched, size, "cell",
               "Errors from a hypothetical row-order join. Match Index instead.")
    assess("UMI total", total, None, "count", "Sum over the full raw table.")
    assess("largest UMI entry", maximum, None, "count", "Maximum over the full raw table.")


def audit_colon(files, sample, tables, assess, overlaps):
    isolates = [plain(s["isolate"]) for s in sample.values()]
    require(len(set(isolates))==len(isolates), "Ambiguous isolate")
    by_name = dict(zip(isolates,sample.values(),strict=True))
    complete = defaultdict(set)
    for path in sorted(files):
        name = path.name
        cols, keys, a = data_table(path)
        small = "_Gene_counts" in name
        norm = "NormalizedCounts" in name
        group = "DS" if "AfricanAmerican" in name else "SB"
        kind = "gene subset" if small else "normalized" if norm else "raw label"
        tables.append(stats(name,kind,keys,a))
        label = group+" "+kind
        names = [plain(re.sub(r"_S[0-9]+$", "", c)) for c in cols]
        require(len(set(names))==len(names), "Ambiguous file name")
        position = linked(names, isolates, "Unknown isolate")
        selected = [by_name[c] for c in names]
        tissues = defaultdict(set)
        for s in selected:
            tissues[s["individual"]].add(s["tissue"])
        count = sum(v=={"Adjacent non-tumor tissue Colon","Tumor tissue (Colon)"} for v in tissues.values())
        require(len(names)==len(tissues)+count, "Duplicate tissue")
        require(complete[kind].isdisjoint(names), "Repeated isolate")
        complete[kind].update(names)
        assess(label+" isolates linked", len(names), len(cols), "profile",
               "Remove the terminal _S number and compare lowercase letters and digits in isolate.")
        assess(label+" positions aligned",position,len(names),"profile",
               "Compare the file with the GEO order after restricting to included isolates.")
        assess(label+" pairs",count,len(tissues),"individual label",
               "One adjacent and one tumor record required. Do not add pairs across overlapping tables.")
        yield group,kind,(name,names,keys,a)
    require(complete["raw label"] == complete["normalized"] == set(isolates), "Incomplete profile coverage")


def compare_colon(panels, assess, overlaps):
    for group in ("DS", "SB"):
        parts = {part:table for key,part,table in panels if key==group}
        name, cols, keys, values = parts["raw label"]
        _, norm_cols, norm_keys, _ = parts["normalized"]
        sub, sub_cols, sub_keys, sub_values = parts["gene subset"]
        require(cols==norm_cols and set(sub_cols)<=set(cols), "Disjoint sample sets")
        require(len(keys)==len(set(keys)) and len(sub_keys)==len(set(sub_keys)), "Duplicate raw label")
        assess(group+" normalized features at same row", sum(a==b for a,b in zip(keys,norm_keys)),
               len(keys), "row", "Compare the original feature labels. Repeated names require separate resolution.")
        assess(group+" raw names in normalized",len(set(keys) & set(norm_keys)),len(keys),"feature",
               "Any exact label match including duplicated labels. This is a coverage check.")
        common = sorted(set(keys)&set(sub_keys))
        ia,ib = {v:i for i,v in enumerate(keys)}, {v:i for i,v in enumerate(sub_keys)}
        left = values[[ia[v] for v in common]][:, [cols.index(v) for v in sub_cols]]
        right = sub_values[[ib[v] for v in common]]
        overlaps.append(overlap(sub,name,len(sub_cols),len(common),int((left==right).sum()),
                                "Shared original feature name and linked isolate"))


def audit_archive(tar, table, sample, overlaps, assess):
    csv_path,(headers, features, a) = table
    require(len(features)==len(set(features)), "Duplicate gene name")
    by_id = {}
    with tarfile.open(tar) as archive:
        for entry in archive:
            require(entry.isfile() and "/" not in entry.name and entry.size <= 2_000_000,"Unexpected member")
            gsm,key,_ = entry.name.split("_",2)
            require(gsm in sample and gsm not in by_id and key not in by_id.values(),"Duplicate or unknown record")
            by_id[gsm] = key
            with gzip.open(archive.extractfile(entry), "rt") as f:
                lookup = {}
                for line in f:
                    name, value = line.split()
                    require(name not in lookup and value.isdigit(), "Duplicate row or invalid count")
                    lookup[name] = int(value)
            require(set(features)<=lookup.keys(), "Incomplete feature coverage")
            yield key, np.array([lookup[x] for x in features], dtype=np.int64)
    require(set(by_id) == set(sample), "GEO and member list differ")
    assess("accession-linked count files",len(by_id),len(sample),"file",
           "Each member name contains a distinct series sample accession.")
    assess("accession-linked combined columns",len(headers),len(sample),"profile",
           "The combined sheet omits one available count file. Resolve the study inclusion criterion before adding it.")


def compare_archive(tar, csv_path, table, sample, overlaps, assess):
    per_file = dict(audit_archive(tar, (csv_path,table), sample, overlaps, assess))
    cols, features, a = table
    same = sum(int(np.count_nonzero(per_file[c]==a[:,j])) for j,c in enumerate(cols))
    overlaps.append(overlap(csv_path.name,tar.name,len(cols),len(features),same,
                            "Shared gene name and file stem after the sample accession"))


def audit_array(gse, path, geo, sample, tables, assess, overlaps):
    paired = gse!="GSE103479"
    mapping = {}
    if gse=="GSE59857":
        with gzip.open(path,"rt") as stream:
            mapping = dict(next(stream).strip().split("\t") for _ in sample)
            require(set(mapping)==set(sample) and not next(stream).strip(), "Unexpected array preamble")
    cols, keys, a = data_table(path, 1 if paired else 7, len(sample)+1 if mapping else 0)
    info, (ids, features, _, b) = matrix(geo, retain=not paired)
    require(ids == list(sample), "Sample order")
    require(set(keys)==set(features) and len(set(keys))==len(keys)==len(features), "Probe keys")
    assess("array features in same position",sum(x==y for x,y in zip(keys, features)),len(features),"feature",
           "All keys match by label. The supplementary table and GEO matrix use different row orders.")
    if paired:
        signals = cols[::2] if mapping else [c.removesuffix(".AVG_Signal") for c in cols[::2]]
        require([x+".Detection Pval" for x in signals]==cols[1::2], "Unpaired detection value")
        expected = [mapping[k] for k in ids] if mapping else [s["title"] for s in sample.values()]
        require(signals==expected and len(signals)==len(set(signals)), "Unexpected assay order")
        require((a[:,1::2]<=1).all(), "Invalid detection probability")
        tables.append(stats(path.name, "signal", keys, a[:,::2]))
        tables.append(stats(path.name, "detection p-value", keys, a[:,1::2]))
        assess("matched signal and detection columns",len(signals),len(ids),"array",
               "Two measures per array. Keep the detection p-values separate from expression.")
    else:
        expected = [s["title"] for s in sample.values()]
        require(list(map(plain,expected)) == list(map(plain,cols)) and len(set(map(plain,cols)))==len(cols),
                "Array column alignment")
        assess("array titles already identical",sum(k==v for k,v in zip(cols,expected)),len(cols),"array",
               "Lowercase letters and digits resolve all columns uniquely.")
        tables.append(stats(path.name, "log2 RMA", keys, a))
        offsets = {k:i for i,k in enumerate(features)}
        eq = int(np.count_nonzero(a == b[[offsets[k] for k in keys]]))
        overlaps.append(overlap(path.name,geo.name,len(cols),len(features),eq,
                                "Exact probe ID and title letters and digits"))


def audit_series(gse, sample, files, geo, tables, assess, overlaps):
    if gse=="GSE131907":
        audit_cells(files, sample, tables, assess)
    elif gse=="GSE146009":
        panels = list(audit_colon(files, sample, tables, assess, overlaps))
        compare_colon(panels, assess, overlaps)
    elif gse in {"GSE103479","GSE59857","GSE55830"}:
        audit_array(gse,files[0],geo,sample,tables,assess,overlaps)
    else:
        csv_path = next(p for p in files if p.name.endswith(".gz"))
        table = data_table(csv_path,unlabeled_key=gse=="GSE245123")
        names, labels, a = table
        tables.append(stats(csv_path.name,"reported count",labels,a))
        if gse=="GSE261004":
            compare_archive(next(p for p in files if p.name.endswith(".tar")),csv_path,table,sample,overlaps,assess)
        elif gse=="GSE242786":
            desc = [v["description"] for v in sample.values()]
            require(all(re.search(r"\d{2}$",k) for k in names+desc), "Missing suffix")
            require(len(set(k[-2:] for k in desc))==len(names), "Nonunique suffix")
            require(not set(desc)&set(names), "Unexpected direct match")
            suffix = sum(c[-2:] == d[-2:] for c,d in zip(names,desc,strict=True))
            assess("matching final two digits",suffix,len(sample),"profile",
                   "Column order and distinct description suffixes agree. The full names differ. Treat this link as provisional.")
        elif gse in {"GSE245123","GSE251958"}:
            exact = set(names)&({x["title"] for x in sample.values()}|set(sample))
            assess("matches to title or accession", len(exact), len(sample),"profile",
                   "No exact key found. Equal column and record counts alone cannot establish treatment or model identity.")
            if gse=="GSE245123":
                assess("missing leading header",1,len(names)+1,"field",
                       "Each row begins with a feature name. The header only lists the six data columns.")
        else:
            raise ValueError("Unsupported series")


def run(manifest, cache, out, fetch=False):
    sources, study_ids = defaultdict(list), {}
    for r in rows(manifest):
        k = r["gse"]
        path = obtain(r, cache, fetch)
        require(study_ids.setdefault(k, r["catalog_id"])==r["catalog_id"] and path not in sources[k],
                "Unexpected manifest")
        sources[k].append(path)
    tables, checks, overlaps = [], [], []
    for gse, paths in sorted(sources.items()):
        print("Reading", gse, flush=True)
        core = dict(catalog_id=study_ids[gse], gse=gse)
        geo = next(p for p in paths if p.name.endswith("_series_matrix.txt.gz"))
        files = [p for p in paths if p != geo]
        def assess(measure, matched, denominator, unit, description):
            checks.append(dict(**core, measure=measure, matched=matched, denominator=denominator,
                               unit=unit, description=description))
        counts, joins = [], []
        audit_series(gse,meta(geo),files,geo,counts,assess,joins)
        tables.extend(dict(**core, **x) for x in counts)
        overlaps.extend(dict(**core, **x) for x in joins)
    out.mkdir(parents=True, exist_ok=True)
    save(out/"geo-join-matrices.tsv", tables)
    save(out/"geo-join-checks.tsv", checks)
    save(out/"geo-join-comparisons.tsv", overlaps)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path,
                        default=Path(__file__).resolve().parents[1] / "geo-join-inputs.tsv")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true", help="Fetch missing public inputs")
    args = parser.parse_args()
    run(args.manifest,args.cache,args.out,args.fetch)
