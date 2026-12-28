"""Verify every PRISM matrix, selected measurement and response curve against the original ZIP.

Python 3.11+, NumPy and h5py. No network requests. The --quick option checks
the indexed panel and all original digests but skips the complete CSV replay.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import io
import itertools
import json
from pathlib import Path
import zipfile
import h5py
import numpy as np

from screen import ROOT, PANELS, ARMS, MATRICES, COLLAPSED, table, manifests, check


def as_tsv(path):
    with gzip.open(path, "rt", newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def rows_by(rows):
    out = defaultdict(list)
    for r in rows:
        out[r["release"],r["screen"]].append(r)
    return out


def check_matrix(z, r, m, group, keep):
    n=0
    missing=0
    nonfinite=0
    checked=0
    width=int(m["matrix_columns"])
    subset={int(x["matrix_row"]):x for x in keep}
    assert len(subset)==len(keep)
    with z.open(r["member"]) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig", newline="") as source:
        reader=csv.reader(source)
        header=next(reader)
        assert len(header)==width+1 and header[0]==""
        if group is not None:
            assert header[1:]==list(group["column_name"].asstr()[:])
        for i,line in enumerate(reader):
            assert len(line)==len(header)
            n+=1
            missing+=line.count("NA")
            nonfinite+=line.count("-inf")
            if group is None or i not in subset:
                continue
            item=subset[i]
            assert line[0]==item["row_name"]
            ix=int(item["panel_row"])
            y=np.array([float(v) if v!="NA" else np.nan for v in line[1:]], dtype=np.float64)
            assert np.array_equal(y,group["values"][ix],equal_nan=True)
            checked+=width
    assert n==int(m["matrix_rows"]) and missing==int(m["missing_positions"])
    assert nonfinite==int(m["nonfinite_positions"])
    assert n*width-missing-nonfinite==int(m["numeric_positions"])
    if group is not None:
        assert checked==len(keep)*width
    return checked


def check_curves(z, r, panel, curves):
    lookup = {t["row_name"]:t for t in panel}
    n=0
    with z.open(r["member"]) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig", newline="") as source:
        for i,t in enumerate(csv.DictReader(source)):
            name=t["row_name"]
            if name not in lookup or t["passed_str_profiling"]!="TRUE" or t["depmap_id"]!=lookup[name]["model_id"]:
                continue
            row=next(curves)
            assert int(row["source_row"])==i and row["model_id"]==t["depmap_id"]
            for field in t.keys() & row.keys():
                assert t[field]==row[field],field
            n+=1
    assert next(curves,None) is None
    return n


def run(root,archive,manifest,quick):
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    source=manifests(manifest)
    qc={r["file_id"]:r for r in table(root/"matrices.tsv")}
    labels=rows_by(table(root/"panel.tsv"))
    tx=rows_by(as_tsv(root/"treatments.tsv.gz"))
    cx=rows_by(as_tsv(root/"curves.tsv.gz"))
    counts=Counter()
    with zipfile.ZipFile(archive) as z,h5py.File(root/"response.h5","r") as h:
        check(z,source)
        assert len(qc)==12 and set(h)==set(PANELS)
        for q in PANELS:
            for a in ARMS:
                cells=labels[q,a]
                g=h[q][a]
                rows=tx[q,a]
                assert [int(t["matrix_column"]) for t in rows]==list(range(len(rows)))
                assert [t["column_name"] for t in rows]==list(g["column_name"].asstr()[:])
                assert [int(t["panel_row"]) for t in cells]==list(range(len(cells)))
                assert [int(t["matrix_row"]) for t in cells]==list(g["matrix_row"][:])
                for k in ("row_name","model_id","group_24q4","group_24q2"):
                    assert [t[k] for t in cells]==list(g[k].asstr()[:])
                vals=g["values"][:]
                assert vals.shape==(len(cells),len(rows)) and not np.isinf(vals).any()
                assert np.isfinite(vals).sum(axis=1).tolist()==[int(r["numeric_positions"]) for r in cells]
                counts["panel_positions"]+=vals.size
                counts["panel_numeric"]+=int(np.isfinite(vals).sum())
                counts["panel_rows"]+=len(cells)
                counts["panel_curves"]+=len(cx[q,a])
                for r in source:
                    if r["release"]!=q or r["screen"]!=a:
                        continue
                    if r["data_kind"]==COLLAPSED:
                        assert r["sha256"]==g.attrs["source_sha256"]
                    if quick:
                        continue
                    if r["data_kind"] in MATRICES:
                        target=g if r["data_kind"]==COLLAPSED else None
                        counts["rechecked_positions"]+=check_matrix(z,r,qc[r["file_id"]],target,cells)
                        counts["counted_files"]+=1
                    if r["data_kind"]=="dose_response_curve_parameters":
                        counts["rechecked_curves"]+=check_curves(z,r,cells,iter(cx[q,a]))
                print(q,a,len(cells),"laboratory rows checked",flush=True)
    assert counts["panel_numeric"]==1286648 and counts["panel_rows"]==188 and counts["panel_curves"]==101141
    if not quick:
        assert counts["counted_files"]==12 and counts["rechecked_positions"]==counts["panel_positions"]
        assert counts["rechecked_curves"]==counts["panel_curves"]
    return dict(counts)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--archive",type=Path,default=ROOT/"prism.zip")
    p.add_argument("--manifest",type=Path,default=ROOT/"files.tsv")
    p.add_argument("--quick",action="store_true")
    print(json.dumps(run(**vars(p.parse_args())),indent=2))
