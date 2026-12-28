"""Check release keys, row order, assay coverage and optional full source values.

The extra --raw pass compares every numeric value with a separate CSV reader.
"""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from build_models import read, ROOT, RELEASES, source_files, names, SIG


def independent(file, row_ids, columns, dataset):
    """Verify all values using the original header and an independent numeric parser."""
    with file.open("r",encoding="utf-8-sig",newline="") as f:
        assert next(csv.reader([f.readline()]))[1:]==columns
        cursor=0
        for start in range(0,len(row_ids),96):
            slab=dataset[start:start+96,:]
            for v in slab:
                label,sep,digits=f.readline().rstrip("\r\n").partition(",")
                assert sep and row_ids[cursor]==label.strip('"')
                assert digits.count(",")==len(columns)-1
                if ",," in digits or digits.startswith(",") or digits.endswith(",") or '"' in digits:
                    raw=np.array([float(k) if k else float("nan") for k in next(csv.reader([digits]))])
                else:
                    raw=np.fromstring(digits,sep=",",dtype="f8")
                assert raw.shape==v.shape
                assert np.array_equal(raw,v,equal_nan=True), (file.name,cursor)
                cursor+=1
        assert cursor==len(row_ids) and not f.readline()


def verify(root=ROOT, raw=None, manifest=None):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    files=manifest or root/"files.tsv"
    src={(r["release"],r["object_name"]):r for r in read(files,"\t")}
    if raw:
        source_files(raw,files)
    models=read(root/"model_registry.tsv","\t")
    profiles=read(root/"model_profiles.tsv","\t")
    matrices=read(root/"model_matrices.tsv","\t")
    coverage=read(root/"model_coverage.tsv","\t")
    assert len(models)==len({(m["release"],m["model_id"]) for m in models})
    assert len(profiles)==len({(m["release"],m["profile_id"]) for m in profiles})
    assert len(matrices)==len({(m["release"],m["matrix"]) for m in matrices})==6
    assert len(coverage)==6
    totals=Counter()
    with h5py.File(root/"models.h5","r") as h:
        assert set(h)==set(RELEASES)
        for q in RELEASES:
            lookup={m["model_id"]:m for m in models if m["release"]==q}
            pp={p["profile_id"]:p for p in profiles if p["release"]==q}
            for mid,m in lookup.items():
                for name in ("default_dna","default_rna"):
                    pid=m[name]
                    if not pid:
                        continue
                    p=pp[pid]
                    assert p["model_id"]==mid and p["default_model"]=="1"
                    assert (name=="default_rna")== (p["datatype"]=="rna")
                    if name=="default_dna":
                        assert all(m[k]==p[k] for k in SIG)
            for r in coverage:
                if r["release"]!=q:
                    continue
                co=[m for m in lookup.values() if m["cohort"]==r["cohort"]]
                assert len(co)==int(r["model_count"])
                assert sum(bool(m["default_rna"]) for m in co)==int(r["rna_models"])
                assert sum(bool(m["default_dna"]) for m in co)==int(r["dna_models"])
                assert sum(bool(m["default_rna"] and m["default_dna"]) for m in co)==int(r["rna_and_dna"])
                assert sum(bool(m["default_rna"] and int(m["has_absolute_cn"]) and m["MSIScore"])
                           for m in co)==int(r["rna_cn_msi"])
            for r in matrices:
                if r["release"]!=q:
                    continue
                kind=r["matrix"]
                g=h[q][kind]
                inf=src[q,r["object_name"]]
                assert g.attrs["source_sha256"]==inf["sha256"]
                labels=list(g["row_id"].asstr()[:])
                columns=list(g["column_label"].asstr()[:])
                symbols,ids=names(columns)
                assert list(g["feature_id"].asstr()[:])==ids and list(g["symbol"].asstr()[:])==symbols
                assert len(set(ids))==int(r["distinct_ids"]) and len(set(columns))==int(r["features"])
                assert len(labels)==len(set(labels))==int(r["matrix_rows"])
                available=list(g["model_id"].asstr()[:])
                if kind=="all_rna":
                    assert set(labels)=={k for k,v in pp.items() if v["datatype"]=="rna"}
                    assert [pp[k]["model_id"] for k in labels]==available
                    assert np.array_equal([pp[k]["default_model"]=="1" for k in labels],g["default_profile"][:])
                elif kind=="coding_rna":
                    assert set(labels)=={m for m,k in lookup.items() if k["default_rna"]}
                    assert labels==available
                else:
                    assert set(labels)=={m for m,k in lookup.items() if k["has_absolute_cn"]=="1"}
                    assert labels==available
                assert len(set(available))==int(r["models"])
                for co in ("CRC","SCLC"):
                    assert sum(lookup[k]["cohort"]==co for k in set(available))==int(r[co.lower()+"_models"])
                values=g["values"]
                assert values.shape==(len(labels),len(columns))
                assert values.size==int(r["total_positions"])
                missing=0
                for start in range(0,len(labels),96):
                    chunk=values[start:start+96,:]
                    assert not np.isinf(chunk).any() and not (chunk<0).any()
                    missing+=int(np.isnan(chunk).sum())
                assert missing==int(r["missing_positions"])
                if raw:
                    independent(raw/q/r["object_name"],labels,columns,values)
                    totals["independent_positions"]+=values.size
                totals["matrix_positions"]+=values.size
                totals["missing_positions"]+=missing
                totals["matrices"]+=1
                print(q,kind,values.size,flush=True)
    return dict(totals)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=ROOT)
    parser.add_argument("--raw",type=Path)
    parser.add_argument("--manifest",type=Path)
    print(json.dumps(verify(**vars(parser.parse_args())),indent=2))
