"""Query the historical PRISM cancer model panel by exact identifier or reported name.

Example: python query_response.py cisplatin --release 20Q2 --screen secondary --cohort SCLC
Retain the treatment batch, screen, model and release together. Values are
published pooled cell-line assay measurements. No clinical inference is made.
"""
import argparse
import csv
import gzip
from pathlib import Path
import sys
import h5py
import numpy as np

from screen import ROOT, PANELS, ARMS, table

FIELDS = ("release screen screen_id model_id row_name group_24q2 group_24q4 rrid_24q4 "
          "status log2_fold_change broad_id reported_name dose_um column_name matrix_column "
          "matrix_row metadata_records compound_plates catalog_id").split()


def select(root, term, release, screen, cohort=None, model=None, include_missing=True):
    with gzip.open(root/"treatments.tsv.gz","rt",encoding="utf-8",newline="") as f:
        treatments=[r for r in csv.DictReader(f,delimiter="\t")
            if r["release"]==release and r["screen"]==screen and
               (term==r["column_name"] or term==r["broad_id"] or
                (r["reported_name"] not in ("","NA") and term.casefold()==r["reported_name"].casefold()))]
    if not treatments:
        raise ValueError("No such treatment in this release and screen. Use an exact reported name or batch ID.")
    subset=[r for r in table(root/"panel.tsv")
            if r["release"]==release and r["screen"]==screen and
               (not cohort or r["group_24q4"]==cohort) and (not model or r["model_id"]==model)]
    if not subset:
        raise ValueError("No lab model matched the panel and filters")
    with h5py.File(root/"response.h5","r") as h:
        g=h[release][screen]
        columns=g["column_name"].asstr()[:]
        ids=g["row_name"].asstr()[:]
        for t in treatments:
            x=int(t["matrix_column"])
            if t["column_name"]!=columns[x]:
                raise ValueError("Treatment column mismatch")
            vals=g["values"][:,x]
            for r in subset:
                idx=int(r["panel_row"])
                if r["row_name"]!=ids[idx] or r["link_status"]!="accepted":
                    raise ValueError("Laboratory model row mismatch")
                ok=np.isfinite(vals[idx])
                if not ok and not include_missing:
                    continue
                row={k:r.get(k,"") for k in FIELDS}
                row.update(t)
                row["status"]="measured" if ok else "missing"
                row["log2_fold_change"]=float(vals[idx]) if ok else ""
                yield row


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("term")
    p.add_argument("--release",choices=PANELS,required=True)
    p.add_argument("--screen",choices=ARMS,required=True)
    p.add_argument("--cohort",choices=["SCLC","CRC","other"],help="DepMap 24Q4 group. Other includes reclassified models.")
    p.add_argument("--model",help="Exact DepMap laboratory model ID")
    p.add_argument("--observed-only",dest="include_missing",action="store_false")
    p.add_argument("--root",type=Path,default=ROOT)
    args=p.parse_args()
    try:
        w=csv.DictWriter(sys.stdout,fieldnames=FIELDS,delimiter="\t",lineterminator="\n")
        rows=select(**vars(args))
        first=next(rows,None)
        w.writeheader()
        if first:
            w.writerow(first)
            w.writerows(rows)
    except ValueError as e:
        p.error(str(e))
    except BrokenPipeError:
        pass
