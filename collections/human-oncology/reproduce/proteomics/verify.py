"""Check all measurement panels and optionally replay tissue summaries against original tables."""
from argparse import ArgumentParser
from collections import defaultdict, Counter
from pathlib import Path
from statistics import median
import csv
import gzip
import hashlib
import math
import re
import sys
import numpy as np
import h5py
from query import rows, labels, HERE


def flags(r):
    return any(int(r[k]) for k in ("reverse","contaminant","site_only"))


def emit(dest, name, data):
    path = dest/("protein-"+name+".tsv")
    dest.mkdir(parents=True, exist_ok=True)
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,list(data[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def check(root, report=None):
    meta={r["matrix"]:r for r in rows(root/"protein-matrices.tsv")}
    ch,features=defaultdict(list),defaultdict(list)
    for v in rows(root/"protein-channels.tsv"):
        ch[v["matrix"]].append(v)
    for v in rows(root/"protein-features.tsv.gz"):
        features[v["matrix"]].append(v)
    coverage,symbols=[],[]
    with h5py.File(root/"protein.h5","r") as h:
        assert set(h.keys())==set(ch)==set(features)==set(meta)
        for name,m in meta.items():
            x=h[name][:]
            ff=features[name]
            n,k=x.shape
            assert (n,k)==(int(m["feature_rows"]),int(m["output_columns"]))
            assert int(m["source_positions"])==int(m["numeric_positions"])+int(m["missing_positions"])==n*int(m["source_columns"])
            assert len(ff)==n and all(int(r["feature_row"])==i for i,r in enumerate(ff))
            assert all(int(r["source_row"])==i+2 for i,r in enumerate(ff))
            assert len(ch[name])==k and [int(r["output_column"]) for r in ch[name]]==list(range(k))
            assert not np.isinf(x).any()
            assert hashlib.sha256(x.astype("<f8").tobytes()).hexdigest()==m["output_values_sha256"]
            marked=np.array([flags(r) for r in ff],dtype=bool)
            assert marked.sum()==int(m["flagged_features"])
            core=dict(catalog_id=m["catalog_id"],pxd=m["pxd"],matrix=name)
            groups=[]
            if m["output_type"]=="source columns":
                assert m["source_values_sha256"]==m["output_values_sha256"]
                assert (x==0).sum()==int(m["zero_positions"])
                assert np.isnan(x).sum()==int(m["missing_positions"])
                assert (x<0).sum()==int(m["negative_positions"])
                assert all(r["statistic"]=="source value" for r in ch[name])
                measured=x
            else:
                assert m["output_type"]=="quartiles" and k%5==0
                for pos in range(0,k,5):
                    cols=ch[name][pos:pos+5]
                    assert [r["statistic"] for r in cols]==["observed","zeros","q25","median","q75"]
                    assert len({r["stratum"] for r in cols})==len({r["contributors"] for r in cols})==1
                    contributors=int(cols[0]["contributors"])
                    count,zero,lo,center,hi=x[:,pos:pos+5].T
                    assert np.all((count>=zero)&(zero>=0)&(count<=contributors))
                    assert np.all((count==np.floor(count))&(zero==np.floor(zero)))
                    valid=count>=10
                    for stat in (lo,center,hi):
                        assert np.array_equal(valid,np.isfinite(stat))
                    assert np.all((lo[valid]<=center[valid])&(center[valid]<=hi[valid]))
                    groups.append(valid)
                    coverage.append(dict(**core,stratum=cols[0]["stratum"],contributors=contributors,
                          feature_rows=n,reported_medians=int(valid.sum()),
                          unflagged_medians=int((valid&~marked).sum())))
                measured=x[:,3::5]
                if name=="PXD030422_rectal":
                    assert np.array_equal(x[:,:5],x[:,5:10],equal_nan=True)
                    assert int((groups[0]&groups[2]).sum())==2568
                    assert int((groups[1]&groups[3]).sum())==2447
            for page,gene in [(25,"LINC03112"),(322,"MITD1")]:
                which=[i for i,v in enumerate(ff) if gene in labels(v["gene_label"])]
                selection=measured[which,:]
                symbols.append(dict(**core,conjecture_id=page,query_symbol=gene,
                    labeled_rows=sum(bool(r["gene_label"]) for r in ff),matched_rows=len(which),
                    matched_ids=" | ".join(ff[i]["feature_id"] for i in which),
                    flagged_matches=int(marked[which].sum()),
                    available_values=int(np.isfinite(selection).sum()),available_slots=selection.size,
                    value_kind="median" if groups else "measurement"))
        for r in rows(root/"protein-reuse.tsv"):
            assert r["first_matrix"] in meta and r["second_matrix"] in meta
            assert (int(r["paired_positions"])==int(r["common_features"])*int(r["common_columns"])==
                  sum(int(r[k])for k in ("both_numeric","both_missing","one_missing")))
            assert int(r["equal_numeric"])<=int(r["both_numeric"])
    if report:
        emit(report,"support",coverage)
        emit(report,"conjectures",symbols)
    for name,items in (("support",coverage),("conjectures",symbols)):
        p=root/("protein-"+name+".tsv")
        if p.exists():
            assert list(rows(p))==[{k:str(v) for k,v in rec.items()}for rec in items]
    print("Validated",len(meta),"panels,",sum(len(v) for v in features.values()),"feature rows,",
          sum(int(r["source_positions"])for r in meta.values()),"source positions")
    return meta


def independent_stats(values):
    # Python order statistics with linear interpolation, independent of NumPy's quantile routine.
    x=sorted(v for v in values if v is not None and math.isfinite(v))
    final=[len(x),x.count(0.)]
    if len(x)<10:
        return final+[np.nan]*3
    for j in (1,2,3):
        i,f=divmod(j*(len(x)-1),4)
        final.append((x[i]*(4-f)+x[i+1]*f)/4)
    return final


def replay(root,source,meta):
    # Validate the official receipts separately before re-reading measurements.
    from design import Inputs, stem, key, RF, PERSON, RESP, LBL
    d=Inputs(source, root)
    clinical="PXD030422"
    files={stem(t[RF]):t for t in d.annotations[clinical] if t[LBL]=="SILAC light"}
    names=defaultdict(list)
    for t in rows(d.one(clinical,"*summary.txt")):
        if t["Experiment"]:
            names[t["Experiment"]].append(stem(t["Raw file"]))
    csv.field_size_limit(64*1024*1024)
    with h5py.File(root/"protein.h5","r")as h:
        for m,item in meta.items():
            if item["output_type"]!="quartiles":
                continue
            pxd=item["pxd"]
            with (source/pxd/item["local_file"]).open(encoding="utf-8-sig",newline="")as f:
                it=csv.reader(f,delimiter="\t")
                hdr=next(it)
                members=defaultdict(list)
                calculated=[]
                original=hashlib.sha256()
                if pxd==clinical:
                    indices=[j for j,label in enumerate(hdr)if label.startswith("Ratio H/L normalized ")]
                    for j in indices:
                        seq=names[hdr[j].removeprefix("Ratio H/L normalized ")]
                        if len(seq)==1 and seq[0] in files:
                            profile=files[seq[0]]
                            members[profile[RESP],profile[PERSON]].append(j)
                    assert len(members)==61 and sum(map(len,members.values()))==114
                    families=[[cols for (response,user),cols in members.items()
                             if response==flag and len(cols)>=cut]
                             for flag in ["Pathologic Complete Response","Residual Disease"] for cut in (1,2)]
                elif pxd=="PXD031705":
                    keys=set()
                    for x in d.annotations[pxd]:
                        keys.update(re.findall(r"_(CRC\d+[TN]|L\d+[TN])_",x[RF].replace("_CRC_","_CRC")))
                    indices=[j for j,label in enumerate(hdr) if label.startswith("LFQ intensity ")]
                    families=[[[j] for j in indices if (s:=hdr[j].split()[-1]) in keys and
                             s.startswith(prefix) and s.endswith(suffix)]
                             for prefix,suffix in [("CRC","T"),("CRC","N"),("L","T"),("L","N")]]
                    assert [len(g) for g in families]==[138,62,126,14]
                else:
                    assert pxd=="PXD055821"
                    indices=list(range(5 if hdr[0]=="Protein.Group" else 1,len(hdr)))
                    families=[[[j] for j in indices]]
                for row in it:
                    v={j:float(row[j]) if row[j] else math.nan for j in indices}
                    original.update(np.array(list(v.values()),dtype="<f8").tobytes())
                    stats=[]
                    for group in families:
                        medians=[]
                        for cols in group:
                            avail=[v[j] for j in cols if math.isfinite(v[j])]
                            if avail:
                                medians.append(median(avail))
                        stats.extend(independent_stats(medians))
                    calculated.append(stats)
                assert original.hexdigest()==item["source_values_sha256"]
                np.testing.assert_allclose(calculated,h[m][:],equal_nan=True,rtol=1e-12,atol=1e-12)
                print("Replayed",m,len(calculated),"rows",flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE)
    p.add_argument("--report",type=Path)
    p.add_argument("--originals",type=Path,help="Optional private cache for independent tissue quantiles")
    args=p.parse_args()
    meta=check(args.root,args.report)
    if args.originals:
        replay(args.root,args.originals,meta)
