"""Audit exact feature coverage for the human RNA questions on pages 25 and 322.

The two LINC03112 identifiers are distinct targets. Matching a symbol cannot
substitute for an identifier. A missing column is distinct from a measured zero.
This output describes the published gene matrices and says nothing about exact
junctions, reading frames or translation.
"""
import argparse
from collections import Counter
import csv
from pathlib import Path
import json
import re
import h5py
import numpy as np

ROOT=Path(__file__).resolve().parents[1]/"measurements"
TARGETS = [
    (25,"LINC03112","chrX","ENSG00000289007","cited_gene"),
    (25,"LINC03112","chrY","ENSG00000292360","same_symbol_control"),
    (322,"MITD1","chr2","ENSG00000158411","cited_gene"),
]


def summarize(root=ROOT):
    seen=set()
    out=[]
    for panel in [root,root/"reference"]:
        sources=json.loads((panel/"sources.json").read_text(encoding="utf-8"))
        with h5py.File(panel/"expression.h5","r") as h:
            for s in sorted(sources,key=lambda x:x["version"]):
                v=s["version"]
                g=h[v]
                assert v not in seen and g.attrs["source_sha256"]==s["sha256"]
                seen.add(v)
                ids=g["feature_id"].asstr()[:]
                names=g["feature_name"].asstr()[:]
                n=g["observations"][:]
                assert len(ids)==len(names) and len(set(ids))==len(ids)
                for page,symbol,chrom,gene,kind in TARGETS:
                    exact=np.flatnonzero(ids==gene)
                    by_symbol=sorted(ids[names==symbol])
                    other_names=sorted(k for k in ids if k.startswith(gene+".") or k.startswith(gene+"_"))
                    row=dict(catalog_id=s["catalog_id"],version=v,conjecture_id=page,role=kind,
                             current_symbol=symbol,chromosome=chrom,requested_id=gene,unit=s["unit"],
                             groups=len(n),profiled_rows=int(n.sum()),symbol_matched_ids=",".join(by_symbol),
                             suffixed_ids=",".join(other_names),status="not_in_matrix",matrix_symbol="",
                             groups_with_counts="",detected_rows="",sum_counts="")
                    if exact.size:
                        assert len(exact)==1
                        j=int(exact[0])
                        counts=g["sum_counts"][:,j]
                        positive=g["detected_rows"][:,j]
                        assert np.array_equal(counts>0,positive>0) and np.all(positive<=n)
                        row.update(status="counts_present" if counts.any() else "no_counts_in_matrix",
                                   matrix_symbol=names[j],groups_with_counts=int((counts>0).sum()),
                                   detected_rows=int(positive.sum()),sum_counts=int(counts.sum()))
                    out.append(row)
    return sorted(out,key=lambda r:(r["conjecture_id"],r["requested_id"],r["catalog_id"],r["version"]))


def main():
    if not __debug__:
        raise ValueError("Enable assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    rows=summarize(args.root)
    with args.out.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for gene in sorted({r["requested_id"] for r in rows}):
        group=[r for r in rows if r["requested_id"]==gene]
        print(gene,Counter(r["status"] for r in group),
              "IDs with that symbol",set(r["symbol_matched_ids"] for r in group),
              "suffixed",set(r["suffixed_ids"] for r in group))


if __name__=="__main__":
    main()
