"""Measure exact feature coverage in the original CRC Visium space.

A value of zero and an absent feature are different observations. Labels with
several possible IDs are emitted as multiple rows. Original tissue positions
are counted once per section. No pair is used as an independent cohort.
"""
from argparse import ArgumentParser
from pathlib import Path
import csv
import h5py
import numpy as np
from query import metadata, gene_values, rows

HERE=Path(__file__).resolve().parent
PAGES={"ENSG00000158411":(322,"MITD1"), "ENSG00000289007":(25,"LINC03112")}
EXAMPLES=["EPCAM","MKI67","COL1A1","PTPRC","VIM","ACTB","GAPDH"]


def measure(root):
    features=list(rows(root/"features.tsv.gz"))
    keys={r["ensembl"]:r for r in features}
    targets=list(PAGES)
    for name in EXAMPLES:
        ids=[k for k,r in keys.items() if r["symbol"]==name]
        if not ids:
            raise ValueError("Example unavailable")
        targets.extend(ids)
    sections,positions=metadata(root)
    with h5py.File(root/"spatial.h5","r")as f:
        for k in targets:
            r=keys.get(k,{})
            page,name=PAGES.get(k,("",r.get("symbol","")))
            for code,meta in sections.items():
                base=dict(catalog_id=meta["catalog_id"],section=code,version=meta["version"],conjecture_id=page,
                          query_symbol=name,ensembl=k,coverage=r.get("coverage","neither"),
                          feature_row=r.get("feature_row",""),atlas_index=r.get("atlas_index",""),
                          symbol=r.get("symbol",""),atlas_symbol=r.get("atlas_symbol",""))
                y=gene_values(f[code],int(r["feature_row"])) if r.get("feature_row") else None
                eligible=np.array([row["label"] not in {"","exclude","unassigned"} for row in positions[code]])
                for key,mask in [("all tissue",np.ones(len(eligible),dtype=bool)),("all annotated",eligible)]:
                    yield dict(**base,stratum=key,spots=int(mask.sum()),
                               detected_spots=int(np.count_nonzero(y[mask])) if y is not None else "",
                               umi=int(y[mask].sum())if y is not None else "")


def output(root,path):
    data=list(measure(root))
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,list(data[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    print(len(data),"section, layer and feature combinations")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    output(a.root,a.out or a.root/"cms-features.tsv")
