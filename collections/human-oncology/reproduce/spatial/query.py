"""Query the filtered 10x count data by stable Ensembl ID or exact gene label.

Usage:
    python3 query.py MITD1
    python3 query.py ENSG00000158411 --section S04A --spots
    python3 query.py MKI67 --by-label --eligible
"""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
from pathlib import Path
import sys
import h5py
import numpy as np

HERE=Path(__file__).resolve().parent


def rows(path):
    opener = gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def select(root, terms):
    matches = defaultdict(list)
    for row in rows(root/"features.tsv.gz"):
        for key in {row["ensembl"],row["symbol"],row["atlas_symbol"]}-{""}:
            if key in terms:
                matches[key].append(row)
    return matches


def gene_values(h, index):
    start,stop = h["indptr"][index:index+2]
    result = np.zeros(int(h.attrs["shape"][1]),dtype=np.int64)
    result[h["spot"][start:stop]]=h["umi"][start:stop]
    return result


def metadata(root):
    sections = {r["section"]:r for r in rows(root/"cms-sections.tsv")}
    coordinates = defaultdict(list)
    for s in rows(root/"spots.tsv.gz"):
        if int(s["filtered_row"])!=len(coordinates[s["section"]]):
            raise ValueError("Spot index discontinuity")
        coordinates[s["section"]].append(s)
    if set(sections)!=set(coordinates):
        raise ValueError("Section key mismatch")
    return sections, coordinates


def query(root, terms, section="", spots=False, by_label=False, eligible=False):
    sections, coords=metadata(root)
    if section and section not in sections:
        raise ValueError("Unknown section")
    selected=select(root,terms)
    fields="query ensembl symbol atlas_symbol status section replicate_group tissue version".split()
    tail=("filtered_row array_row array_col pixel_row pixel_col label umi sum_counts" if spots else
          "stratum spots detected_spots umi sum_counts umi_per_10000").split()
    out=csv.DictWriter(sys.stdout,fields+tail,delimiter="\t",lineterminator="\n")
    out.writeheader()
    with h5py.File(root/"spatial.h5","r") as f:
        for term in dict.fromkeys(terms):
            hit=selected[term]
            if not hit:
                out.writerow({"query":term,"status":"no exact feature"})
                continue
            for feature in hit:
                base = {k:feature[k] for k in ("ensembl","symbol","atlas_symbol")}
                base["query"]=term
                if not feature["feature_row"]:
                    out.writerow({**base,"status":"atlas only, no original feature"})
                    continue
                base["status"]="ambiguous label, distinct feature" if len(hit)>1 else "present"
                for key,src in sections.items():
                    if section and key!=section:
                        continue
                    values=gene_values(f[key],int(feature["feature_row"]))
                    line={**base,**{k:src[k]for k in ("section","replicate_group","tissue","version")}}
                    acc=defaultdict(Counter)
                    for c,x in zip(coords[key],values,strict=True):
                        ok=c["label"].strip().casefold() not in ("","exclude","unassigned")
                        if eligible and not ok:
                            continue
                        if spots:
                            out.writerow({**line,**{k:c[k]for k in tail if k!="umi"},"umi":x})
                        else:
                            group=(c["label"] or "(blank)") if by_label else ("all annotated" if eligible else "all tissue")
                            a=acc[group]
                            a["spots"]+=1
                            a["detected_spots"]+=int(x>0)
                            a["umi"]+=int(x)
                            a["sum_counts"]+=int(c["sum_counts"])
                    for group,a in sorted(acc.items()):
                        out.writerow({**line,"stratum":group,**a,
                                      "umi_per_10000":format(10000*a["umi"]/a["sum_counts"],".8g")})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("genes",nargs="+")
    p.add_argument("--root",type=Path,default=HERE)
    p.add_argument("--section",default="")
    p.add_argument("--eligible",action="store_true",help="Exclude blank, unassigned and exclude labels")
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--by-label",action="store_true")
    mode.add_argument("--spots",action="store_true")
    a=p.parse_args()
    query(a.root,a.genes,a.section,a.spots,a.by_label,a.eligible)
