"""Check sensitivity to LFQ zeros for the PXD031705 specimen table."""
from argparse import ArgumentParser
import csv
import hashlib
from pathlib import Path
import re

import h5py
import numpy as np
from design import HERE, Inputs, RF, save
from quantify import summary, values_digest
from verify import independent_stats, flags
from query import rows, labels

PROJECT = "PXD031705"
NAME = PROJECT + "_specimen"
LABELS = ("CRC_T", "CRC_N", "L_T", "L_N")


def build(source,root):
    d=Inputs(source, root)
    hdr = next(x for x in rows(root/"protein-matrices.tsv") if x["matrix"]==NAME)
    keys = set()
    for r in d.annotations[PROJECT]:
        keys.update(re.findall(r"_(CRC\d+[TN]|L\d+[TN])_",r[RF].replace("_CRC_","_CRC")))
    csv.field_size_limit(64*1024*1024)
    original = hashlib.sha256()
    matrix=[]
    with d.one(PROJECT,"Cohort2_proteinGroups.txt").open(encoding="utf-8-sig",newline="") as f:
        it=csv.reader(f,delimiter="\t")
        headers=next(it)
        idx={j:label.removeprefix("LFQ intensity ") for j,label in enumerate(headers)
             if label.startswith("LFQ intensity ")}
        assert len(idx)==347 and len(keys)==340 and keys<=set(idx.values())
        for row in it:
            v=np.array([float(row[j]) for j in idx],dtype="<f8")
            original.update(v.tobytes())
            matrix.append(v)
    assert original.hexdigest()==hdr["source_values_sha256"]
    a=np.stack(matrix)
    assert np.isfinite(a).all() and np.min(a)==0
    marked=np.asarray([flags(v) for v in rows(root/"protein-features.tsv.gz") if v["matrix"]==NAME])
    stats,results=[],[]
    with h5py.File(root/"protein.h5","r") as h:
        full=h[NAME][:]
    for offset,label in enumerate(LABELS):
        group,ending=label.split("_")
        js=[j for j,s in enumerate(idx.values()) if s in keys and s.startswith(group) and s.endswith(ending)]
        x=a[:,js]
        source_stats=full[:,offset*5:offset*5+5]
        np.testing.assert_array_equal(summary(x),source_stats)
        positives=summary(np.where(x>0,x,np.nan))
        reference=[independent_stats([r for r in vec if r>0]) for vec in x]
        np.testing.assert_allclose(reference,positives,rtol=1e-12,atol=0,equal_nan=True)
        valid=positives[:,0]>=10
        assert np.all(positives[:,0]==source_stats[:,0]-source_stats[:,1])
        results.append(dict(matrix=NAME,stratum=label,contributors=len(js),feature_rows=len(x),
                         total_positions=x.size,positive_positions=int((x>0).sum()),
                         zero_positions=int((x==0).sum()),literal_zero_medians=int((source_stats[:,3]==0).sum()),
                         positive_medians=int(valid.sum()),unflagged_positive_medians=int((valid&~marked).sum()),
                         changed_medians=int((valid&(positives[:,3]!=source_stats[:,3])).sum()),
                         output_values_sha256=values_digest(positives)))
        stats.append(positives)
    data=np.column_stack(stats)
    with h5py.File(root/"protein-positive.h5","x") as h:
        h.create_dataset(NAME,data=data.astype("<f8"),compression="gzip",shuffle=True,fletcher32=True)
    save(root/"protein-lfq.tsv",results)


def check(root):
    records=list(rows(root/"protein-lfq.tsv"))
    assert tuple(r["stratum"] for r in records)==LABELS
    with h5py.File(root/"protein-positive.h5","r") as h,h5py.File(root/"protein.h5","r") as g:
        assert set(h)=={NAME} and h[NAME].shape==g[NAME].shape
        for i,r in enumerate(records):
            positive = h[NAME][:,i*5:i*5+5]
            source = g[NAME][:,i*5:i*5+5]
            assert values_digest(positive)==r["output_values_sha256"]
            assert np.all(positive[:,0]==source[:,0]-source[:,1])
            assert np.all(positive[:,1]==0)
            valid=positive[:,0]>=10
            assert np.all(positive[valid,2:]>0) and np.isnan(positive[~valid,2:]).all()
            assert valid.sum()==int(r["positive_medians"])
            assert positive[:,0].sum()==int(r["positive_positions"])
            assert int(r["total_positions"])==int(r["positive_positions"])+int(r["zero_positions"])
    print("Checked LFQ sensitivity across four source-code groups")


def detection(root):
    """Count literal and positive-only values without treating repeated panels as independent."""
    from collections import defaultdict
    indices=defaultdict(list)
    for f in rows(root/"protein-features.tsv.gz"):
        if "MITD1" in labels(f["gene_label"]):
            indices[f["matrix"]].append(int(f["feature_row"]))
    channels=defaultdict(list)
    for v in rows(root/"protein-channels.tsv"):
        channels[v["matrix"]].append(v)
    records=[]
    with h5py.File(root/"protein.h5","r") as h,h5py.File(root/"protein-positive.h5","r") as alt:
        for m in rows(root/"protein-matrices.tsv"):
            name=m["matrix"]
            if name not in indices:
                continue
            x=h[name][indices[name],:]
            specimen=m["output_type"]=="quartiles"
            def record(key,v,count,zero,positive_limit):
                records.append(dict(matrix=name,query_symbol="MITD1",stratum=key,
                    measured_units=int(count),zero_units=int(zero),numeric_outputs=int(np.isfinite(v).sum()),
                    positive_outputs=int((v>0).sum()),positive_only_medians=positive_limit))
            if specimen:
                for j in range(0,x.shape[1],5):
                    v=x[:,j+3]
                    n=""
                    if name in alt:
                        n=int(np.isfinite(alt[name][indices[name],j+3]).sum())
                    record(channels[name][j]["stratum"],v,x[:,j].sum(),x[:,j+1].sum(),n)
            else:
                record("source columns",x,np.isfinite(x).sum(),(x==0).sum(),"")
    path=root/"protein-detection.tsv"
    if path.exists():
        assert list(rows(path))==[{k:str(v)for k,v in rec.items()}for rec in records]
    else:
        save(path,records)



if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("--root",type=Path,default=HERE)
    cli.add_argument("--build-from",type=Path,help="Rebuild positive-only sensitivity using the original file cache")
    args=cli.parse_args()
    if args.build_from:
        build(args.build_from,args.root)
    check(args.root)
    if args.build_from or (args.root/"protein-detection.tsv").is_file():
        detection(args.root)
