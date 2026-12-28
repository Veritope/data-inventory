"""Reconcile PRISM Repurposing 19Q4 and 20Q2 with DepMap 24Q2 and 24Q4.

Source matrices are never reordered in place. The small HDF5 output holds the
original replicate-collapsed measurements for the two disease groups. The ZIP
keeps all original files including technical replicate and curve data.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
from contextlib import contextmanager
import zipfile
import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
PANELS = ("19Q4", "20Q2")
ARMS = ("primary", "secondary")
MODELS = ("24Q2", "24Q4")
COLLAPSED = "replicate_collapsed_logfold_change"
MATRICES = ("mfi", "logfold_change", COLLAPSED)
TARGETS = ("CRC","SCLC")
UNITS = "log2 fold change relative to assay vehicle control"
S = h5py.string_dtype("utf-8")


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


@contextmanager
def compressed(path, fields):
    with path.open("wb") as dest, gzip.GzipFile(fileobj=dest, filename="", mode="wb", mtime=0) as raw, \
         io.TextIOWrapper(raw, encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t",lineterminator="\n",extrasaction="ignore")
        w.writeheader()
        yield w


def records(z, name):
    with z.open(name) as b, io.TextIOWrapper(b, encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames and len(reader.fieldnames)==len(set(reader.fieldnames))
        for r in reader:
            assert None not in r and None not in r.values()
            yield r


def manifests(path):
    rows = table(path)
    assert len(rows) == len({r["file_id"] for r in rows}) == 33
    for r in rows:
        assert r["license"] == "CC BY 4.0"
        assert r["license_url"] == "https://creativecommons.org/licenses/by/4.0/"
        assert r["rights_url"] == "https://api.datacite.org/dois/"+r["doi"]
        assert r["release"] in PANELS and r["screen"] in ARMS
        assert r["file_id"].isdigit() and re.fullmatch(r"[a-z0-9.-]+", r["object_name"])
        assert r["url"] == "https://ndownloader.figshare.com/files/"+r["file_id"]
        r["member"] = r["release"] + "/" + r["object_name"]
    return rows


def check(z, source):
    assert len(z.infolist()) == len(source) == 33
    assert {r["member"] for r in source} == set(z.namelist())
    for r in source:
        info = z.getinfo(r["member"])
        assert info.file_size == int(r["bytes"]) < 320_000_000
        digest,md5 = hashlib.sha256(),hashlib.md5(usedforsecurity=False)
        with z.open(info) as f:
            while data := f.read(4 << 20):
                digest.update(data)
                md5.update(data)
        assert digest.hexdigest() == r["sha256"] and md5.hexdigest() == r["provider_md5"]


def registry(rows):
    keys = {(r["release"],r["model_id"]):r for r in rows}
    assert len(keys) == len(rows) == 4064
    return keys


def groups(items,key):
    lookup = defaultdict(list)
    for item in items:
        lookup[item[key]].append(item)
    return lookup


def cell_record(label, cell, reg):
    """Use only exact row names and unambiguous passed identities."""
    blanks = dict(model_id="", group_24q2="",group_24q4="",subtype_24q4="",rrid_24q4="")
    matches = cell.get(label, [])
    ids = {(r["depmap_id"],r["passed_str_profiling"]) for r in matches}
    if not matches:
        return dict(link_status="missing_row_key", **blanks)
    if len(ids) != 1:
        return dict(link_status="ambiguous_identity", **blanks)
    mid, flag = next(iter(ids))
    if flag != "TRUE":
        return dict(link_status="str_failed" if flag=="FALSE" else "unconfirmed", **blanks)
    if not re.fullmatch("ACH-[0-9]{6}",mid):
        return dict(link_status="control_or_unassigned", **blanks)
    a,b = (reg.get((q,mid),{}) for q in MODELS)
    return dict(link_status="accepted", model_id=mid, group_24q2=a.get("cohort","absent"),
                group_24q4=b.get("cohort","absent"), subtype_24q4=b.get("OncotreeSubtype",""),
                rrid_24q4=b.get("RRID",""))


def relevant(hit):
    return hit["link_status"]=="accepted" and (hit["group_24q2"] in TARGETS or hit["group_24q4"] in TARGETS)


def treatments(colmap, keys, common, writer):
    """A collapsed key can link several plates. Preserve the ambiguity count."""
    for col, name in enumerate(keys):
        rows = colmap[name]
        assert rows and all(r["column_name"] == name for r in rows)
        for k in rows[0]:
            if k != "compound_plate":
                assert len({r[k] for r in rows}) == 1
        plates = sorted({r.get("compound_plate","") for r in rows if r.get("compound_plate")})
        x = rows[0]
        writer.writerow(dict(**common,matrix_column=col,column_name=name,screen_id=x["screen_id"],
                             broad_id=x["broad_id"],reported_name=x["name"],dose_um=x["dose"],
                             metadata_records=len(rows),compound_plates=" | ".join(plates)))


def parse(line, n):
    # PRISM matrix fields contain unquoted numeric values, the literal NA or the source -inf anomaly.
    label, sep, data = line.rstrip(b"\r\n").partition(b",")
    assert sep and data.count(b",")==n-1 and b'"' not in data
    missing = data.count(b"NA")
    values = np.fromstring(data.replace(b"NA",b"nan").decode("ascii"), sep=",", dtype=np.float64)
    assert len(values)==n and int(np.isnan(values).sum())==missing and int(np.isinf(values).sum())==data.count(b"-inf")
    return label.decode("utf-8"),values


def one_matrix(z, src, cells, colmap, reg, common, target, treatment_output):
    key = src["data_kind"]
    labels = []
    accepted = defaultdict(list)
    counts = []
    nonfinite = 0
    hits = []
    m = []
    with z.open(src["member"]) as f:
        header = next(csv.reader([f.readline().decode("utf-8-sig")]))
        assert not header[0] and len(header)==len(set(header))
        columns = header[1:]
        assert set(columns) <= set(colmap)
        n = len(columns)
        matrix = np.empty((len(cells)+50,n), dtype="f8") if key==COLLAPSED else None
        if key==COLLAPSED:
            treatments(colmap,columns,common,treatment_output)
        for ix, line in enumerate(f):
            label, x = parse(line,n)
            infinities = np.flatnonzero(np.isinf(x))
            if len(infinities):
                assert key=="logfold_change" and common["screen"]=="primary"
                assert [(label,columns[j],x[j]) for j in infinities]==[("ACH-000331","PREP007_X3:K11::HTS",-np.inf)]
                nonfinite+=len(infinities)
            labels.append(label)
            counts.append(int(np.isfinite(x).sum()))
            hit = cell_record(label,cells,reg)
            hits.append(hit)
            if hit["link_status"]=="accepted":
                accepted[hit["model_id"]].append(ix)
            if key==COLLAPSED:
                matrix[ix] = x
                if relevant(hit):
                    m.append(ix)
    assert len(labels)==len(set(labels))
    status = Counter(h["link_status"] for h in hits)
    primary = {model for model,ix in accepted.items() if any(counts[i] for i in ix)}
    nco = Counter(reg.get(("24Q4",k),{}).get("cohort") for k in primary)
    errors = len(labels)-len(accepted)-sum(len(v)-1 for v in accepted.values())
    assert errors==len(labels)-status["accepted"]
    stats = dict(**common, matrix=key, file_id=src["file_id"], matrix_rows=len(labels),
                 matrix_columns=n, total_positions=len(labels)*n, numeric_positions=sum(counts),
                 missing_positions=len(labels)*n-sum(counts)-nonfinite, nonfinite_positions=nonfinite, rows_without_numbers=counts.count(0),
                 cell_metadata_rows=sum(map(len,cells.values())), cell_metadata_keys=len(cells),
                 column_metadata_rows=sum(map(len,colmap.values())), column_metadata_keys=len(colmap),
                 unused_column_keys=len(colmap)-n, missing_row_keys=status["missing_row_key"],
                 ambiguous_rows=status["ambiguous_identity"], failed_str_rows=status["str_failed"],
                 unconfirmed_rows=status["unconfirmed"], control_rows=status["control_or_unassigned"],
                 accepted_rows=status["accepted"], unique_model_ids=len(accepted),
                 measured_models=len(primary), sclc_models=nco["SCLC"], crc_models=nco["CRC"])
    if key!=COLLAPSED:
        return stats, [], [], None
    meta = []
    details = []
    for i, (name,hit) in enumerate(zip(labels,hits)):
        row = dict(**common,row_name=name,matrix_row=i,metadata_rows=len(cells.get(name,[])),
            **hit,numeric_positions=counts[i],matrix_columns=n)
        if i in m:
            row["panel_row"]=len(meta)
            meta.append(row)
        else:
            row["panel_row"]=""
        details.append(row)
    assert len(meta)==len(m)>0
    target.attrs["units"]=UNITS
    target.attrs["file_id"]=src["file_id"]
    target.attrs["source_sha256"]=src["sha256"]
    target.create_dataset("values",data=matrix[m,:],shuffle=True,compression="gzip",compression_opts=4)
    for col in ("row_name","model_id","group_24q2","group_24q4"):
        target.create_dataset(col,data=[v[col] for v in meta],dtype=S,compression="gzip")
    target.create_dataset("matrix_row",data=m,dtype="i8")
    target.create_dataset("column_name",data=columns,dtype=S,compression="gzip")
    return stats,meta,details,(labels,columns,matrix[:len(labels)],hits)


def compare(arm,one,two):
    # The historical secondary release omitted the PR500_ prefix. Match only
    # explicit PR500_ keys, with the same accepted ID. Never join PR300_ by ID.
    labels_a,cols_a,a,ids_a=one
    labels_b,cols_b,b,ids_b=two
    rb={name:j for j,name in enumerate(labels_b)}
    cb={name:j for j,name in enumerate(cols_b)}
    candidates=[]
    for i,name in enumerate(labels_a):
        if ids_a[i]["link_status"]!="accepted":
            continue
        fixed=name if arm=="primary" else "PR500_"+name
        j=rb.get(fixed)
        if j is not None and ids_b[j]["link_status"]=="accepted" and ids_a[i]["model_id"]==ids_b[j]["model_id"]:
            candidates.append((i,j))
    cols=[(i,cb[name]) for i,name in enumerate(cols_a) if name in cb]
    assert candidates and cols
    assert len({ids_a[i]["model_id"] for i,j in candidates})==len(candidates)
    x,y=np.asarray(cols).T
    result=[]
    for population in ("all","SCLC","CRC"):
        pairs=[(i,j) for i,j in candidates if population=="all" or ids_a[i]["group_24q4"]==population]
        counts=Counter()
        maxdiff=0.0
        for i,j in pairs:
            u,v=a[i,x],b[j,y]
            va,vb=np.isfinite(u), np.isfinite(v)
            n=va & vb
            dif=np.abs(u[n]-v[n])
            counts.update(both_numeric=int(n.sum()),earlier_only=int((va & ~vb).sum()),
                          later_only=int((vb & ~va).sum()),both_missing=int((~(va|vb)).sum()),
                          exact_positions=int((dif==0).sum()),above_tolerance=int((dif>1e-10).sum()),
                          rows_above_tolerance=int((dif>1e-10).any()))
            maxdiff=max(maxdiff,float(dif.max(initial=0)))
        total=len(pairs)*len(x)
        assert total==sum(counts[k] for k in ("both_numeric","earlier_only","later_only","both_missing"))
        result.append(dict(screen=arm,group_24q4=population,matched_models=len(pairs),matched_columns=len(x),
                           compared_positions=total,**counts,max_absolute_difference=maxdiff))
    return result


def curves(z,src,details,writer,common):
    labels={r["row_name"]:r for r in details}
    pairs=set()
    unique=set()
    target=set()
    seen=set()
    counts=Counter()
    for i,r in enumerate(records(z,src["member"])):
        name=r["row_name"]
        key=(name,r["broad_id"],r["screen_id"])
        assert key not in pairs
        pairs.add(key)
        seen.add(name)
        hit=labels.get(name)
        counts["curve_rows"]+=1
        if not hit:
            counts["missing_matrix_key"]+=1
            continue
        if r["passed_str_profiling"]!="TRUE":
            counts["excluded_str"]+=1
            continue
        if hit["link_status"]!="accepted" or r["depmap_id"]!=hit["model_id"]:
            counts["excluded_identity"]+=1
            continue
        unique.add(r["depmap_id"])
        counts["accepted"]+=1
        if relevant(hit):
            target.add(hit["model_id"])
            counts["in_panel"]+=1
            writer.writerow(dict(**common,source_row=i,model_id=hit["model_id"],panel_row=hit["panel_row"],
                                 group_24q4=hit["group_24q4"],group_24q2=hit["group_24q2"],**r))
    assert counts["curve_rows"]==sum(counts[k]for k in ("accepted","excluded_identity","excluded_str","missing_matrix_key"))
    return dict(**common,file_id=src["file_id"],curve_rows=counts["curve_rows"],distinct_row_names=len(seen),
                missing_matrix_key=counts["missing_matrix_key"],excluded_str=counts["excluded_str"],
                excluded_identity=counts["excluded_identity"],accepted_curves=counts["accepted"],
                accepted_models=len(unique),panel_curves=counts["in_panel"],panel_models=len(target))


def build(archive,manifest,model_file,out):
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    out.mkdir(parents=True,exist_ok=True)
    if (out/"response.h5").exists():
        raise FileExistsError("Use a new output folder")
    reg=registry(table(model_file))
    data=manifests(manifest)
    qc=[]
    selected=[]
    all_rows=[]
    curves_qc=[]
    cross=[]
    header="catalog_id release screen "
    tf=(header+"matrix_column column_name screen_id broad_id reported_name dose_um metadata_records compound_plates").split()
    cf=(header+"source_row panel_row model_id group_24q2 group_24q4 row_name screen_id broad_id name upper_limit lower_limit slope r2 auc ec50 ic50 passed_str_profiling").split()
    with zipfile.ZipFile(archive) as z:
        check(z,data)
        print("All 33 file digests match",flush=True)
        with h5py.File(out/"response.h5","x") as h, compressed(out/"treatments.tsv.gz",tf) as tx, \
             compressed(out/"curves.tsv.gz",cf) as cx:
            h.attrs.update(provider="Broad DepMap, PRISM Repurposing",license="CC BY 4.0",units=UNITS)
            for arm in ARMS:
                compare_data=[]
                for q in PANELS:
                    src={r["data_kind"]:r for r in data if r["release"]==q and r["screen"]==arm}
                    cat=src["cell_line_info"]["catalog_id"]
                    common=dict(catalog_id=cat,release=q,screen=arm)
                    cells=groups(records(z,src["cell_line_info"]["member"]),"row_name")
                    for matrix in MATRICES:
                        tm="replicate_collapsed_treatment_info" if matrix==COLLAPSED else "replicate_treatment_info"
                        cols=groups(records(z,src[tm]["member"]),"column_name")
                        group=h.create_group(q+"/"+arm) if matrix==COLLAPSED else None
                        row,meta,details,cmp=one_matrix(z,src[matrix],cells,cols,reg,common,group,tx)
                        qc.append(row)
                        print(q,arm,matrix,row["numeric_positions"],row["measured_models"],flush=True)
                        if matrix==COLLAPSED:
                            selected.extend(meta)
                            all_rows.extend(details)
                            compare_data.append(cmp)
                            if arm=="secondary":
                                curves_qc.append(curves(z,src["dose_response_curve_parameters"],details,cx,common))
                    del cells,cols
                cross.extend(compare(arm,*compare_data))
                del compare_data
    for name,rows in [("matrices",qc),("panel",selected),("observations",all_rows),
                      ("curve_checks",curves_qc),("release_comparisons",cross)]:
        write(out/(name+".tsv"),rows)
    print("Program panel",len(selected),"rows",len({r["model_id"]for r in selected}),"distinct model IDs")
    print("Matrix totals",sum(r["total_positions"]for r in qc),sum(r["numeric_positions"]for r in qc))
    print("Historical overlap",json.dumps([t for t in cross if t["group_24q4"]=="all"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--archive",type=Path,default=ROOT/"prism.zip")
    p.add_argument("--manifest",type=Path,default=ROOT/"files.tsv")
    p.add_argument("--registry",type=Path,default=ROOT.parent/"models"/"model_registry.tsv")
    args=p.parse_args()
    build(args.archive,args.manifest,args.registry,args.output)
