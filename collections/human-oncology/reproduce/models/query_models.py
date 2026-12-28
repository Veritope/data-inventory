"""Look up exact features in one or both DepMap snapshots.

Examples
  python query_models.py MITD1 --cohort SCLC --release 24Q4
  python query_models.py 10535 --matrix coding_rna --model ACH-000001
The RNA matrices are related views of the same resource. Do not add them.
"""
import argparse
import csv
from collections import Counter,defaultdict
from pathlib import Path
import sys
import h5py

from build_models import read, ROOT, RELEASES, MATRICES

FIELDS=("query status release matrix model_id cell_line rrid cohort default_profile profile_id "
        "feature_id symbol column_label value units identifier_width crosswalk_note").split()


def results(terms, root=ROOT, release=None, cohort=None, model=None, rrid=None,
            matrix="all_rna", all_profiles=False):
    if all_profiles and matrix!="all_rna":
        raise ValueError("Nondefault profiles are available in all_rna only")
    info=read(root/"model_registry.tsv","\t")
    flags=read(root/"coding_flags.tsv","\t")
    warnings={(r["release"],r["coding_column"]):r["issue"] for r in flags}
    warnings.update({(r["release"],r["all_rna_column"]):r["issue"] for r in flags if r["all_rna_column"]})
    warnings={k:"coding_map_"+v for k,v in warnings.items()}
    terms=list(dict.fromkeys(terms))
    matched=False
    with h5py.File(root/"models.h5","r") as h:
        for q in RELEASES:
            if release and release!=q:
                continue
            candidates={r["model_id"]:r for r in info if r["release"]==q and
                        (not cohort or cohort==r["cohort"]) and (not model or model==r["model_id"])
                        and (not rrid or rrid==r["RRID"])}
            if not candidates:
                continue
            matched=True
            g=h[q][matrix]
            raw=g["column_label"].asstr()[:]
            ids=g["feature_id"].asstr()[:]
            symbols=g["symbol"].asstr()[:]
            widths=Counter(ids)
            columns=defaultdict(list)
            for i,values in enumerate(zip(raw,ids,symbols)):
                for v in set(values):
                    if v and v in terms:
                        columns[v].append(i)
            links=defaultdict(list)
            primary=g["default_profile"][:] if matrix=="all_rna" else None
            for i,(mid,obs) in enumerate(zip(g["model_id"].asstr()[:],g["row_id"].asstr()[:])):
                if mid not in candidates:
                    continue
                if matrix=="all_rna":
                    if not all_profiles and not primary[i]:
                        continue
                    links[mid].append((i,obs,int(primary[i])))
                else:
                    # These are ModelID rows. The release-default profile is contextual,
                    # not a claim of specimen-level identity for a derived DNA estimate.
                    links[mid].append((i,"",1))
            for term in terms:
                if not columns[term]:
                    yield dict(query=term,status="not_in_matrix",matrix=matrix,release=q)
                    continue
                for j in columns[term]:
                    values=g["values"][:,j]
                    base=dict(query=term,release=q,matrix=matrix,feature_id=ids[j],symbol=symbols[j],
                              column_label=raw[j],units=g.attrs["units"],identifier_width=widths[ids[j]],
                              crosswalk_note=warnings.get((q,raw[j]),"") if matrix!="absolute_cn" else
                                ("nonunique_entrez" if widths[ids[j]]>1 else ""))
                    for mid,m in sorted(candidates.items()):
                        label=dict(base,model_id=mid,cell_line=m["CellLineName"],rrid=m["RRID"],cohort=m["cohort"])
                        if not links[mid]:
                            yield dict(label,status="model_not_measured")
                        for i,pid,default in links[mid]:
                            yield dict(label,status="measured",default_profile=default,profile_id=pid,value=float(values[i]))
    if not matched:
        raise ValueError("No model matched the release and identity filters")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("terms",nargs="+",help="Exact symbol, full column label, or original ID")
    p.add_argument("--release",choices=RELEASES)
    p.add_argument("--cohort",choices=["SCLC","CRC","other"])
    p.add_argument("--model",help="Exact DepMap model identifier")
    p.add_argument("--rrid",help="Exact Cellosaurus identifier as supplied in Model.csv")
    p.add_argument("--matrix",choices=list(MATRICES),default="all_rna")
    p.add_argument("--all-profiles",action="store_true")
    p.add_argument("--root",type=Path,default=ROOT)
    args=p.parse_args()
    w=csv.DictWriter(sys.stdout,fieldnames=FIELDS,delimiter="\t",lineterminator="\n")
    try:
        w.writeheader()
        w.writerows(results(**vars(args)))
    except ValueError as error:
        p.error(str(error))
    except BrokenPipeError:
        pass
