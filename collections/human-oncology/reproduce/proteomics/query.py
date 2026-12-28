"""Look up an exact gene or protein label in the packaged PRIDE panels."""
from argparse import ArgumentParser
from collections import defaultdict
from contextlib import ExitStack
import csv
import gzip
import math
from pathlib import Path
import sys
import h5py

HERE = Path(__file__).resolve().parent
EXCLUDE = {"PXD031634_source","PXD031634_scaled","PXD038149_source",
           "PXD038149_normalized","PXD029968_batch6_copy","PXD031705_qc"}
FIELDS = ("query catalog_id pxd matrix feature_row feature_id gene_label feature_flags "
          "stratum statistic unit value observed contributors status annotation").split()


def rows(path):
    opener = gzip.open if path.suffix==".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def labels(s):
    parts={p.strip() for p in s.split(";") if p.strip()}
    accessions={p.split("|")[1] for p in parts if p.startswith(("sp|","tr|")) and p.count("|")>=2}
    return parts | accessions | ({s} if s else set())


def named_views():
    return "Default omits QC runs, repeated tables, initial processing passes and duplicated source scales."


def lookup(terms, root=HERE, project="", matrix="", include_all=False, include_flags=False, positive_only=False):
    terms=list(dict.fromkeys(terms))
    info={x["matrix"]:x for x in rows(root/"protein-matrices.tsv")}
    if matrix and matrix not in info:
        raise ValueError("Unknown matrix")
    if project and project not in {x["pxd"]for x in info.values()}:
        raise ValueError("Project has no packaged quantitative panel")
    if matrix and project and info[matrix]["pxd"]!=project:
        raise ValueError("Matrix belongs to another project")
    channels=defaultdict(list)
    for x in rows(root/"protein-channels.tsv"):
        channels[x["matrix"]].append(x)
    with ExitStack() as files:
        h=files.enter_context(h5py.File(root/"protein.h5","r"))
        alt=files.enter_context(h5py.File(root/"protein-positive.h5","r")) if positive_only else {}
        for f in rows(root/"protein-features.tsv.gz"):
            name=f["matrix"]
            meta=info[name]
            if matrix and matrix!=name or project and project!=meta["pxd"]:
                continue
            if not (include_all or matrix) and (name in EXCLUDE or name.endswith("_first")):
                continue
            flags=[k for k in ("contaminant","reverse","site_only") if f[k]=="1"]
            if not include_flags and flags:
                continue
            match=labels(f["feature_id"]) | labels(f["gene_label"])
            queries=[term for term in terms if term in match]
            if not queries:
                continue
            data=(alt[name] if name in alt else h[name])[int(f["feature_row"]),:]
            if len(data)!=len(channels[name]):
                raise ValueError("Channel count changed")
            for term in queries:
                for c in channels[name]:
                    j=int(c["output_column"])
                    x=float(data[j])
                    observed=""
                    if meta["output_type"]=="quartiles":
                        if c["statistic"]!="median":
                            continue
                        observed=int(data[j-3])
                        state="insufficient observations" if observed<10 else "reported"
                    else:
                        state="missing" if math.isnan(x) else "reported"
                    note=c["column_note"]
                    if meta["quantity"]=="LFQ intensity":
                        if positive_only:
                            if x==0:
                                x=math.nan
                                state="omitted LFQ zero"
                            note=(note+" | " if note else "")+"positive-only sensitivity"
                        elif x==0:
                            state="literal LFQ zero"
                    if meta["pxd"]=="PXD067308" and math.isnan(x):
                        state="unparseable token 0.,0001"
                    if note=="conflict":
                        state="label conflict"
                    yield dict(query=term,catalog_id=meta["catalog_id"],pxd=meta["pxd"],matrix=name,
                        feature_row=f["feature_row"],feature_id=f["feature_id"],gene_label=f["gene_label"],
                        feature_flags=" | ".join(flags),stratum=c["stratum"],statistic=c["statistic"],
                        unit=meta["unit"],value="" if math.isnan(x) else repr(x),observed=observed,
                        contributors=c["contributors"],status=state,annotation=note)


def main():
    p=ArgumentParser(description=__doc__,epilog=named_views())
    p.add_argument("terms",nargs="+",help="Exact case-sensitive label, ID or semicolon-delimited member")
    p.add_argument("--project",default="",help="PRIDE accession")
    p.add_argument("--matrix",default="",help="Exact panel key. Includes that panel even if normally omitted.")
    p.add_argument("--root",type=Path,default=HERE)
    p.add_argument("--all",dest="include_all",action="store_true",help="Include overlapping and QC panels")
    p.add_argument("--positive-only",action="store_true",
                   help="Only for LFQ intensities, omit literal zeros and use positive-only specimen quartiles")
    p.add_argument("--include-flags",action="store_true",help="Include contaminants, reverse hits and site-only rows")
    args=p.parse_args()
    w=csv.DictWriter(sys.stdout,FIELDS,delimiter="\t",lineterminator="\n")
    w.writeheader()
    seen=set()
    try:
        for row in lookup(**vars(args)):
            w.writerow(row)
            seen.add(row["query"])
    except (FileNotFoundError,ValueError) as error:
        p.error(str(error))
    for q in dict.fromkeys(args.terms):
        if q not in seen:
            print(f"No exact result for {q} in the selected panels. Do not infer a measured zero.",file=sys.stderr)


if __name__=="__main__":
    try:
        main()
    except BrokenPipeError:
        pass
