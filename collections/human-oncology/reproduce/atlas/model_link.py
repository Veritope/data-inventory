"""Reproduce the public laboratory-model crosswalk from the HPA cell-line register.

This optional check requires the HPA source file listed in source_files.tsv.
Only published model names and registry identifiers leave this script.
"""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

if __package__:
    from .load import source
else:
    from load import source

HERE=Path(__file__).resolve().parent


def link(path,model_registry):
    with (HERE/"source_files.tsv").open(encoding="utf-8",newline="") as f:
        item,=[r for r in csv.DictReader(f,delimiter="\t") if r["object_name"]=="rna_cell_lines.tsv.zip"]
    records=source(path,item)
    fields=next(records)
    hpa=[]
    for row in records:
        label=dict(zip(fields,row))
        if label["Disease subtype"]=="Small Cell Lung Cancer (SCLC)":
            group="SCLC"
        elif label["Primary disease"]=="Colorectal cancer":
            group="CRC"
        else:
            continue
        hpa.append((label["Cellosaurus ID"],label["Cell line"],group))
    assert len(hpa)==len({r[0] for r in hpa})==120
    with model_registry.open(encoding="utf-8",newline="") as f:
        models=list(csv.DictReader(f,delimiter="\t"))
    result=[]
    for release in ["24Q2","24Q4"]:
        ref=defaultdict(list)
        for r in models:
            if r["release"]==release and r["RRID"]:
                ref[r["RRID"]].append(r)
        for key,name,group in sorted(hpa):
            if not key:
                raise ValueError("Empty identifier")
            hits=ref[key]
            if len(hits)>1:
                raise ValueError("More than one DepMap model for an HPA identifier")
            model=hits[0] if hits else {}
            state="no_id_match" if not hits else "same_cohort" if model["cohort"]==group else "different_label"
            result.append(dict(left_id=item["catalog_id"],right_id="depmap-"+release.lower()+"-model-rna",
                release=release,cellosaurus_id=key,hpa_name=name,hpa_cohort=group,status=state,
                model_id=model.get("model_id",""),model_name=model.get("CellLineName",""),
                depmap_type=model.get("OncotreeSubtype",""),depmap_cohort=model.get("cohort",""),
                has_rna=int(bool(model["default_rna"])) if model else ""))
    return result


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("hpa_file",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--registry",type=Path,default=HERE.parent/"models"/"model_registry.tsv")
    args=p.parse_args()
    rows=link(args.hpa_file,args.registry)
    with args.out.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(Counter((r["release"],r["hpa_cohort"],r["status"]) for r in rows))


if __name__=="__main__":
    main()
