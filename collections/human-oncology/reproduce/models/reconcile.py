"""Compare the two DepMap releases and check the coding table against default RNA profiles.

Report only aggregate differences and registry identifiers of public laboratory models.
No disease classification, measurement, model identifier or gene name is reassigned.
"""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import h5py
import numpy as np
from build_models import ROOT, RELEASES, MATRICES, read, write


def model_changes(root):
    registry=read(root/"model_registry.tsv","\t")
    older,newer=({r["model_id"]:r for r in registry if r["release"]==q} for q in RELEASES)
    bridge=[]
    for ident in sorted(older.keys() | newer.keys()):
        a,b=older.get(ident,{}),newer.get(ident,{})
        co1,co2=a.get("cohort","absent"),b.get("cohort","absent")
        if (not a or not b):
            status="added" if b else "absent_in_24q4"
        elif co1!=co2:
            status="changed_cohort"
        elif a["OncotreeSubtype"]!=b["OncotreeSubtype"] or a["OncotreeCode"]!=b["OncotreeCode"]:
            status="changed_subtype_or_code"
        else:
            status="same_disease_labels" if a["OncotreePrimaryDisease"]==b["OncotreePrimaryDisease"] else "changed_disease"
        def compare(field):
            if a.get(field) and b.get(field):
                return "same" if a[field]==b[field] else "changed"
            if not (a or b):
                raise ValueError()
            return "only_24q2" if a.get(field) else "only_24q4" if b.get(field) else "unavailable"
        bridge.append(dict(model_id=ident,name_24q2=a.get("CellLineName",""),name_24q4=b.get("CellLineName",""),
            cohort_24q2=co1,cohort_24q4=co2,subtype_24q2=a.get("OncotreeSubtype",""),
            subtype_24q4=b.get("OncotreeSubtype",""),status=status,rrid_change=compare("RRID"),
            rna_change=compare("default_rna"),dna_change=compare("default_dna")))
    write(root/"model_changes.tsv",bridge)
    return bridge


def intersect(a,b):
    keys=sorted(a.keys() & b.keys())
    return np.array([a[k] for k in keys]),np.array([b[k] for k in keys])


def indexed(g,key):
    labels=list(g[key].asstr()[:])
    assert len(labels)==len(set(labels))
    return {k:i for i,k in enumerate(labels)}


def compare(x,y,ix,iy,jx,jy,by_column=None,by_row=None):
    # Read slabs sequentially once. Release rows and columns can have different orders.
    av=x["values"][:]
    bv=y["values"][:]
    matches=np.zeros(len(ix),dtype="int64")
    within=np.zeros(len(ix),dtype="int64")
    worst=0.0
    for pos in range(0,len(ix),32):
        p=slice(pos,pos+32)
        va=av[np.ix_(ix[p],jx)]
        vb=bv[np.ix_(iy[p],jy)]
        assert np.isfinite(va).all() and np.isfinite(vb).all()
        matches[p]=np.sum(va==vb,axis=1)
        dif=np.abs(va-vb)
        within[p]=np.sum(dif<=1e-10,axis=1)
        if by_column is not None:
            by_column["above"] += (dif>1e-10).sum(axis=0)
            by_column["max"] = np.maximum(by_column["max"],dif.max(axis=0))
        if by_row is not None:
            by_row[p] = (dif>1e-10).sum(axis=1)
        worst=max(worst,float(np.max(dif)))
    return dict(shared_rows=len(ix),matched_columns=len(jx),compared_positions=len(ix)*len(jx),
                exact_positions=int(matches.sum()),exact_rows=int((matches==len(jx)).sum()),
                positions_above_tolerance=int(len(ix)*len(jx)-within.sum()),rows_above_tolerance=int((within!=len(jx)).sum()),
                max_absolute_difference=worst)


def cross_release(h,root,changes):
    audits=[]
    for kind in MATRICES:
        x,y=[h[q][kind] for q in RELEASES]
        ix,iy=intersect(indexed(x,"row_id"),indexed(y,"row_id"))
        jx,jy=intersect(indexed(x,"column_label"),indexed(y,"column_label"))
        models_equal=int((x["model_id"].asstr()[:][ix]==y["model_id"].asstr()[:][iy]).sum())
        by_row=np.zeros(len(ix),dtype=np.int64)
        check=compare(x,y,ix,iy,jx,jy,by_row=by_row)
        if kind=="absolute_cn":
            observed=dict(zip(x["row_id"].asstr()[:][ix],by_row))
            for row in changes:
                row["comparable_cn_columns"]=len(jx) if row["model_id"] in observed else ""
                row["cn_above_tolerance"]=observed.get(row["model_id"],"")
            write(root/"model_changes.tsv",changes)
        r=dict(matrix=kind,comparison_key="profile_id" if kind=="all_rna" else "model_id",
               same_model_rows=models_equal,**check)
        print("Release check",r,flush=True)
        audits.append(r)
    return audits


def coding_checks(h,root):
    source=read(root/"gene_map_24q4.tsv","\t")
    ensembl=defaultdict(set)
    entrez=defaultdict(set)
    for r in source:
        # Gene.csv renders integer Entrez identifiers with a .0 suffix.
        x,y=r["ensembl_gene_id"],r["entrez_id"].removesuffix(".0")
        assert not y or y.isdigit()
        if x and y:
            ensembl[x].add(y)
            entrez[y].add(x)
    checks=[]
    warnings=[]
    for q in RELEASES:
        x=h[q]["all_rna"]
        y=h[q]["coding_rna"]
        defaults=x["default_profile"][:].astype(bool)
        a={mid:i for i,mid in enumerate(x["model_id"].asstr()[:]) if defaults[i]}
        b=indexed(y,"model_id")
        assert a.keys()==b.keys() and len(a)==int(defaults.sum())
        ix,iy=intersect(a,b)
        features=indexed(x,"feature_id")
        targets=y["feature_id"].asstr()[:]
        counts=Counter(targets)
        pairs=[]
        for i,e in enumerate(targets):
            if counts[e]!=1 or len(entrez[e])!=1:
                continue
            f=next(iter(entrez[e]))
            if ensembl[f]=={e} and f in features:
                pairs.append((features[f],i))
        jx,jy=np.array(pairs,dtype=np.int64).T
        assert len(set(jx))==len(jx)==len(set(jy))
        symbols=(x["symbol"].asstr()[:][jx]==y["symbol"].asstr()[:][jy])
        by_column={"above":np.zeros(len(jx),dtype=np.int64),"max":np.zeros(len(jx))}
        check=compare(x,y,ix,iy,jx,jy,by_column)
        raw=x["column_label"].asstr()[:]
        coding=y["column_label"].asstr()[:]
        valid={j:i for i,j in enumerate(jy)}
        for j,field in enumerate(coding):
            common=dict(release=q,coding_column=field,entrez_id=targets[j])
            if j not in valid:
                reason="nonunique_entrez" if counts[targets[j]]>1 else "no_unique_match"
                warnings.append(dict(**common,issue=reason,all_rna_column="",positions_above_tolerance="",max_absolute_difference=""))
                continue
            i=valid[j]
            if by_column["above"][i] or not symbols[i]:
                issue="values_differ" if by_column["above"][i] else "symbol_differs"
                warnings.append(dict(**common,issue=issue,all_rna_column=raw[jx[i]],
                                     positions_above_tolerance=int(by_column["above"][i]),
                                     max_absolute_difference=float(by_column["max"][i])))
        r=dict(release=q,mapping_release="24Q4",coding_columns=len(targets),
               unmatched_or_ambiguous=len(targets)-len(jx),mapped_symbols_differ=int((~symbols).sum()),**check)
        print("Identifier check",r,flush=True)
        checks.append(r)
    write(root/"coding_flags.tsv",warnings)
    return checks


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=ROOT)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    changes=model_changes(args.root)
    dual=[r for r in changes if "absent" not in [r["cohort_24q2"],r["cohort_24q4"]]]
    print("Model overlap",len(dual),Counter(r["status"] for r in changes),flush=True)
    for co in ("CRC","SCLC"):
        print(co,Counter((r["cohort_24q2"],r["cohort_24q4"])for r in changes if co in
                         (r["cohort_24q2"],r["cohort_24q4"])),flush=True)
    with h5py.File(args.root/"models.h5","r") as h:
        write(args.root/"release_comparisons.tsv",cross_release(h,args.root,changes))
        write(args.root/"coding_comparisons.tsv",coding_checks(h,args.root))


if __name__=="__main__":
    main()
