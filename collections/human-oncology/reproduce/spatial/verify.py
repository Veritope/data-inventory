"""Independently read back the sparse matrices, coordinates and distance summaries.

No network, source archives or SciPy required. Run after reconcile.py and
map_index.py. Rates are proportions of counts, not cell fractions.
"""
from argparse import ArgumentParser
from collections import Counter
import csv
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
from statistics import median
import h5py
import numpy as np


HERE = Path(__file__).resolve().parent


def check(ok, text):
    if not ok:
        raise ValueError(text)


def rows(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(root):
    features = rows(root/"features.tsv.gz")
    all_spots = rows(root/"spots.tsv.gz")
    summaries = rows(root/"cms-sections.tsv")
    bins = rows(root/"cms-pathology.tsv")
    compare = rows(root/"cms-comparisons.tsv")
    with gzip.open(root/"map-index.json.gz","rt",encoding="utf-8") as f:
        idx = json.load(f)
    check(len(set(r["ensembl"] for r in features))==len(features), "Repeated feature")
    check(len(summaries)==len(idx["sections"])==14, "Expected 14 sections")
    n = len(idx["genes"])
    for j,x in enumerate(features):
        check(x["feature_row"]==(str(j) if j<n else ""), "Feature order")
        if j<n:
            check(idx["genes"][j]==[x["ensembl"],x["symbol"],
                     x["atlas_symbol"] if x["atlas_symbol"]!=x["symbol"] else ""],"Display label changed")
    check(sorted(int(x["atlas_index"]) for x in features if x["atlas_index"])==
          list(range(int(summaries[0]["atlas_features"]))), "Atlas order")
    for r in summaries:
        check(int(r["source_features"])==n and
              int(r["shared_features"])==sum(x["coverage"]=="both" for x in features) and
              int(r["same_symbol"])==sum(x["coverage"]=="both" and x["symbol"]==x["atlas_symbol"] for x in features) and
              int(r["same_row"])==sum(x["atlas_index"]==x["feature_row"] for x in features), "Shared features")
    path = root/"spatial.h5"
    check(path.stat().st_size==idx["size"] and digest(path)==idx["sha256"],"Index for different file")
    vec,markers = {},{}
    measured = np.zeros(n,dtype=bool)
    check(sum(int(r["tissue_spots"]) for r in summaries)==len(all_spots),"Total spots")
    with h5py.File(path,"r") as f:
        check(set(f.keys())=={x["section"] for x in summaries}==set(idx["sections"]), "Section mismatch")
        check(f.attrs["source"]=="10.5281/zenodo.7760264","Unexpected source")
        for meta in summaries:
            k = meta["section"]
            data,overlay = f[k],idx["sections"][k]
            check(data.attrs["version"]==meta["version"], "Atlas version")
            check(digest(root/"images"/(k+".png"))==meta["image_sha256"], "Image checksum")
            pos = [r for r in all_spots if r["section"]==k]
            m = len(pos)
            check(tuple(data.attrs["shape"])==(n,m) and m==len(overlay["spots"])==int(meta["tissue_spots"]),"Dimensions")
            for field in ("filtered_row","annotation_row","atlas_row","raw_row"):
                ids = [int(r[field]) for r in pos]
                limit = m if field in {"filtered_row","annotation_row"} else int(meta["array_positions"])
                check(len(set(ids))==m and min(ids)>=0 and max(ids)<limit,"Position crosswalk")
            check(len({(r["array_row"],r["array_col"])for r in pos})==m, "Duplicate array positions")
            vals = data["umi"][:].astype(np.int64)
            col = data["spot"][:].astype(np.int64)
            ptr = data["indptr"][:].astype(np.int64)
            check(len(ptr)==n+1 and ptr[0]==0 and np.all(np.diff(ptr)>=0) and
                  ptr[-1]==len(col)==len(vals)==int(meta["tissue_nonzero"]), "Sparse dimensions")
            check(np.all(vals>0) and np.min(col)>=0 and np.max(col)<m and vals.sum()==int(meta["tissue_counts"]), "Counts")
            fid = np.repeat(np.arange(n,dtype=np.int32),np.diff(ptr))
            check(np.all((fid[1:]!=fid[:-1])|(col[1:]>col[:-1])), "Duplicate or unsorted spot")
            measured |= np.diff(ptr)>0
            labels = np.array([r["label"] for r in pos])
            valid = ~np.isin(labels,["","exclude","unassigned"])
            scored = np.array([r["q05_CMS1"]!="" for r in pos])
            for name in ("q05_CMS2","q05_CMS3","q05_CMS4"):
                check(np.array_equal([r[name]!="" for r in pos],scored),"Score missingness")
            check(valid.sum()==int(meta["annotated_spots"]) and scored.sum()==int(meta["scored_spots"]) and
                  (labels=="").sum()==int(meta["blank_spots"]) and
                  (labels=="exclude").sum()==int(meta["excluded_spots"]), "Annotation totals")
            sums,present = np.bincount(col,weights=vals,minlength=m),np.bincount(col,minlength=m)
            scale = float(meta["scale"])
            for j,x in enumerate(pos):
                check(int(x["filtered_row"])==j and int(x["sum_counts"])==sums[j] and int(x["features"])==present[j],
                      "Bad row or count")
                check(overlay["spots"][j]==[round(int(x["pixel_col"])*scale,3),round(int(x["pixel_row"])*scale,3),
                     overlay["labels"].index(x["label"]),sums[j],present[j]],"Spot overlay")
            vec[k] = {}
            groups = [r for r in bins if r["section"]==k]
            check(len(groups)==len(set(labels))+1 and len({g["category"]for g in groups})==len(groups),"Category count")
            for g in groups:
                tag = g["category"]
                use = valid if tag=="all annotated" else labels==("" if tag=="(blank)" else tag)
                eligible = int(use.sum()>=10 and np.all(valid[use]))
                ix = use[col]
                y = np.bincount(fid[ix],weights=vals[ix],minlength=n).astype(np.int64)
                check(0<use.sum()==int(g["tissue_spots"]) and int(g["sum_counts"])==y.sum() and
                      scored[use].sum()==int(g["scored_spots"]) and
                      np.count_nonzero(y)==int(g["detected_features"]) and eligible==int(g["eligible"]),
                      "Category mismatch")
                if eligible:
                    vec[k][tag] = y
            for name,i in idx["examples"].items():
                check(features[i]["symbol"]==name, "Example ID")
                a,b = ptr[i:i+2]
                profile = np.bincount(col[a:b],weights=vals[a:b],minlength=m)
                check(np.array_equal(overlay["counts"][str(i)],profile), "Example counts")
                c = markers.setdefault(name,Counter())
                c.update(positive_spots=int((profile>0).sum()),umi=int(profile.sum()),
                         annotated_positive=int((profile[valid]>0).sum()),annotated_umi=int(profile[valid].sum()),
                         positive_sections=int(profile.sum()>0))
    expected = {(a,b,t) for a,b in combinations(sorted(vec),2) for t in vec[a].keys() & vec[b].keys()}
    all_pairs = {0:[],1:[]}
    for row in compare:
        a,b,t = row["first_section"],row["second_section"],row["category"]
        expected.remove((a,b,t))
        x,y = vec[a][t],vec[b][t]
        same = int(a[:-1]==b[:-1])
        # Total variation equals one minus the overlap of two normalized profiles.
        tv = 1-np.minimum(x/x.sum(),y/y.sum()).sum()
        check(same==int(row["same_donor"]) and int(row["first_umis"])==x.sum() and
              int(row["second_umis"])==y.sum() and int(row["shared_positive"])==np.count_nonzero(np.minimum(x,y))
              and abs(tv-float(row["total_variation"]))<5.01e-10,"Pair mismatch")
        if t=="all annotated":
            all_pairs[same].append(float(tv))
    check(not expected and len(all_pairs[1])==7 and len(all_pairs[0])==84,"Section pairs")
    return dict(section_count=len(vec),tissue_spots=len(all_spots),features=n,
                features_observed=int(measured.sum()),examples=markers,
                annotated_tv={k:dict(pairs=len(t),median=median(t),min=min(t),max=max(t))
                              for k,t in zip(("between","within"),all_pairs.values(),strict=True)})


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE)
    args=p.parse_args()
    print(json.dumps(run(args.root),indent=2))
