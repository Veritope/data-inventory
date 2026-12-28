"""Build the human cancer model reference from the two pinned Broad DepMap releases.

Python 3.11+, numpy and h5py. Inputs are the files from files.tsv stored under
24Q2/ and 24Q4/ within the input directory. No patient identifiers are exported.
"""
import argparse
import csv
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
RELEASES = ("24Q2", "24Q4")
MATRICES = {
    "all_rna": "OmicsExpressionAllGenesTPMLogp1Profile.csv",
    "coding_rna": "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    "absolute_cn": "OmicsAbsoluteCNGene.csv",
}
SIG = ("MSIScore","Ploidy","LoHFraction","WGD","CIN","Aneuploidy")
LABELS = ("CellLineName","StrippedCellLineName","RRID","DepmapModelType",
          "OncotreeLineage","OncotreePrimaryDisease","OncotreeSubtype","OncotreeCode","ModelType")
DTYPE = h5py.string_dtype("utf-8")


def read(path, sep=","):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=sep))


def write(path, records):
    if not records:
        raise ValueError("No rows for "+path.name)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(records[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def get_table(directory, name, key):
    rows = read(directory/(name+".csv"))
    lookup = {r[key]:r for r in rows}
    assert len(rows)==len(lookup) and all(lookup)
    return lookup


def group(m):
    if m["OncotreeCode"]=="SCLC":
        return "SCLC"
    if m["OncotreePrimaryDisease"]=="Colorectal Adenocarcinoma":
        return "CRC"
    return "other"


def names(header):
    symbols, ids = [], []
    for field in header:
        if re.fullmatch(r"ENSG[0-9]+",field):
            sy, key = "",field
        else:
            sy,key = field.rsplit(" (",1)
            assert key.endswith(")")
            key = key[:-1]
        assert key.isdigit() or re.fullmatch(r"ENSG[0-9]+",key)
        symbols.append(sy)
        ids.append(key)
    return symbols,ids


def check_file(path, record):
    if path.is_symlink() or path.stat().st_size != int(record["bytes"]):
        raise ValueError("File size mismatch for "+path.name)
    h = hashlib.sha256()
    m = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as f:
        while block := f.read(4<<20):
            h.update(block)
            m.update(block)
    if h.hexdigest()!=record["sha256"] or m.hexdigest()!=record["provider_md5"]:
        raise ValueError("Checksum mismatch for "+path.name)


def source_files(directory, manifest):
    sources = defaultdict(dict)
    for r in read(manifest,"\t"):
        q, name = r["release"],r["object_name"]
        if q not in RELEASES or not re.fullmatch(r"\w+\.(?:csv|txt)",name):
            raise ValueError("Unknown release or file")
        if r["license"]!="CC BY 4.0" or name in sources[q]:
            raise ValueError("Unexpected license or duplicate")
        check_file(directory/q/name,r)
        sources[q][name]=r
    assert len(sources["24Q2"])==11 and len(sources["24Q4"])==12
    return sources


def collect(q, directory, sources):
    meta = get_table(directory,"Model","ModelID")
    conditions = get_table(directory,"ModelCondition","ModelConditionID")
    profiles = get_table(directory,"OmicsProfiles","ProfileID")
    defaults = read(directory/"OmicsDefaultModelProfiles.csv")
    by_condition = read(directory/"OmicsDefaultModelConditionProfiles.csv")
    signatures = get_table(directory,"OmicsSignatures","")
    by_profile = get_table(directory,"OmicsSignaturesProfile","")
    chosen = {(d["ModelID"],d["ProfileType"]):d["ProfileID"] for d in defaults}
    chosen_condition = {(d["ModelConditionID"],d["ProfileType"]):d["ProfileID"] for d in by_condition}
    assert len(chosen)==len(defaults) and len(chosen_condition)==len(by_condition)
    assert {r["ModelID"] for r in profiles.values()}<=set(meta)
    assert set(signatures)=={m for m,t in chosen if t=="dna"}
    assert set(by_profile)=={p for p,r in profiles.items() if r["Datatype"] in ("wes","wgs")}
    for (unit,kind),pid in chosen.items():
        r=profiles[pid]
        assert r["ModelID"]==unit and (kind=="rna")== (r["Datatype"]=="rna")
        if kind=="dna":
            assert all(signatures[unit][k]==by_profile[pid][k] for k in SIG)
    for (unit,kind),pid in chosen_condition.items():
        assert profiles[pid]["ModelCondition"]==unit
        assert (kind=="rna")== (profiles[pid]["Datatype"]=="rna")
    profile_counts = Counter()
    key = sources["Model.csv"]["catalog_id"]
    pp=[]
    for pid,r in sorted(profiles.items()):
        unit = r["ModelID"]
        cid = r["ModelCondition"]
        assert conditions[cid]["ModelID"]==unit and r["Datatype"] in ("wes","wgs","rna")
        typ = "rna" if r["Datatype"]=="rna" else "dna"
        profile_counts[unit,typ]+=1
        pp.append(dict(catalog_id=key,release=q,model_id=unit,profile_id=pid,condition_id=cid,
                       datatype=r["Datatype"],default_model=int(chosen.get((unit,typ))==pid),
                       default_condition=int(chosen_condition.get((cid,typ))==pid),
                       **{k:by_profile.get(pid,{}).get(k,"") for k in SIG}))
    out=[]
    for mid,r in sorted(meta.items()):
        assert re.fullmatch("ACH-[0-9]+",mid)
        row = dict(catalog_id=key,release=q,model_id=mid,cohort=group(r))
        row.update({k:r.get(k,"") for k in LABELS})
        assert all("\n" not in value and "\t" not in value for value in row.values())
        row.update(default_rna=chosen.get((mid,"rna"),""),default_dna=chosen.get((mid,"dna"),""),
                   rna_profiles=profile_counts[mid,"rna"],dna_profiles=profile_counts[mid,"dna"])
        row.update({k:signatures.get(mid,{}).get(k,"") for k in SIG})
        out.append(row)
    return out, pp


def matrix(directory, r, kind, dest, models, profiles):
    source=directory/r["object_name"]
    labels = {m["model_id"]:m for m in models}
    mapped = {p["profile_id"]:p["model_id"] for p in profiles if p["datatype"]=="rna"}
    valid = (set(mapped) if kind=="all_rna" else
             {m["model_id"] for m in models if m["default_dna" if kind=="absolute_cn" else "default_rna"]})
    with source.open("r", encoding="utf-8-sig",newline="") as f:
        reader = csv.reader(f)
        head = next(reader)
        header = head[1:]
        assert head[0]=="" and len(set(header))==len(header)
        codes, features = names(header)
        w = len(header)
        assert all(v.startswith("ENSG")==(kind=="all_rna") for v in features)
        g = dest.create_group(kind)
        g.attrs.update(file_id=r["file_id"],source_sha256=r["sha256"],url=r["url"],
                       identifier="Ensembl" if kind=="all_rna" else "Entrez",
                       index="profile" if kind=="all_rna" else "model",
                       units="absolute copy number" if kind=="absolute_cn" else "log2(TPM + 1)")
        for name,v in [("column_label",header),("symbol",codes),("feature_id",features)]:
            g.create_dataset(name,data=v,dtype=DTYPE,compression="gzip")
        ids=[]
        missing=0
        buf = np.empty((96,w),dtype=np.float64)
        values=g.create_dataset("values",shape=(0,w),maxshape=(None,w),chunks=(96,256),
                                compression="gzip",compression_opts=3,shuffle=True,dtype="f8")
        def flush(n):
            if n:
                values.resize((len(ids),w))
                values[-n:,:]=buf[:n,:]
        for i,row in enumerate(reader):
            assert len(row)==w+1 and row[0] in valid
            ids.append(row[0])
            # Empty numeric cells remain missing. An observed zero is kept as zero.
            vec = np.asarray([v if v else "nan" for v in row[1:]],dtype=np.float64)
            assert not np.isinf(vec).any() and not (vec<0).any()
            missing+=int(np.isnan(vec).sum())
            buf[i%len(buf)] = vec
            if len(ids)%len(buf)==0:
                flush(len(buf))
        flush(len(ids)%len(buf))
        assert ids and len(ids)==len(set(ids)) and values.shape==(len(ids),w)
        if kind!="absolute_cn":
            assert set(ids)==valid
        model_ids = [mapped[x] for x in ids] if kind=="all_rna" else ids
        g.create_dataset("row_id",data=ids,dtype=DTYPE,compression="gzip")
        g.create_dataset("model_id",data=model_ids,dtype=DTYPE,compression="gzip")
        if kind=="all_rna":
            default={m["default_rna"] for m in models if m["default_rna"]}
            g.create_dataset("default_profile",data=[x in default for x in ids],dtype=bool)
        covered=Counter(labels[k]["cohort"] for k in set(model_ids))
        distinct = Counter(features)
        summary = dict(catalog_id=r["catalog_id"],release=r["release"],matrix=kind,
                       object_name=r["object_name"],file_id=r["file_id"],matrix_rows=len(ids),
                       models=len(set(model_ids)),features=w,distinct_ids=len(distinct),
                       repeated_ids=sum(n>1 for n in distinct.values()),missing_positions=missing,
                       total_positions=w*len(ids),sclc_models=covered["SCLC"],crc_models=covered["CRC"])
        print(summary,flush=True)
        return summary, set(model_ids)


def build(raw, output, manifest):
    if not __debug__:
        raise ValueError("Enable assertions")
    sources=source_files(raw,manifest)
    output.mkdir(exist_ok=True,parents=True)
    manifest_copy=output/"files.tsv"
    if manifest_copy.exists():
        if manifest_copy.read_bytes()!=manifest.read_bytes():
            raise ValueError("Output folder refers to a different release")
    else:
        with manifest_copy.open("xb") as destination:
            destination.write(manifest.read_bytes())
    if (output/"models.h5").exists() or (output/"models.h5.partial").exists():
        raise FileExistsError("Use a new output folder for the model matrices")
    records,profiles,matrices,totals=[],[],[],[]
    tmp=output/"models.h5.partial"
    with h5py.File(tmp,"w") as h:
        h.attrs.update(provider="Broad DepMap via Figshare+",license="CC BY 4.0",
                       description="Selected published data, regrouped by release. Input floats preserved as binary64.")
        for q in RELEASES:
            d=raw/q
            sub=h.create_group(q)
            src=sources[q]
            sub.attrs.update(doi=src["Model.csv"]["doi"],catalog_id=src["Model.csv"]["catalog_id"])
            m,p=collect(q,d,src)
            seen={}
            for kind,f in MATRICES.items():
                qc,seen[kind]=matrix(d,src[f],kind,sub,m,p)
                matrices.append(qc)
            assert seen["all_rna"]==seen["coding_rna"]
            for row in m:
                mid=row["model_id"]
                row["has_absolute_cn"]=int(mid in seen["absolute_cn"])
                assert bool(row["default_rna"])==(mid in seen["coding_rna"])
            for co in ["SCLC","CRC","other"]:
                subset=[row for row in m if row["cohort"]==co]
                totals.append(dict(catalog_id=sub.attrs["catalog_id"],release=q,cohort=co,model_count=len(subset),
                    rna_models=sum(bool(r["default_rna"]) for r in subset),
                    dna_models=sum(bool(r["default_dna"]) for r in subset),
                    rna_and_dna=sum(bool(r["default_dna"] and r["default_rna"]) for r in subset),
                    absolute_cn_models=sum(r["has_absolute_cn"] for r in subset),
                    rna_and_cn=sum(bool(r["default_rna"] and r["has_absolute_cn"]) for r in subset),
                    msi_reported=sum(bool(r["MSIScore"]) for r in subset),
                    rna_cn_msi=sum(bool(r["default_rna"] and r["has_absolute_cn"] and r["MSIScore"]) for r in subset)))
            records.extend(m)
            profiles.extend(p)
    tmp.replace(output/"models.h5")
    write(output/"model_registry.tsv",records)
    write(output/"model_profiles.tsv",profiles)
    write(output/"model_matrices.tsv",matrices)
    write(output/"model_coverage.tsv",totals)
    ref=read(raw/"24Q4"/"Gene.csv")
    write(output/"gene_map_24q4.tsv",[
        {k:r[k] for k in ("hgnc_id","symbol","entrez_id","ensembl_gene_id","status")}
        for r in ref])
    return dict(model_release_rows=len(records),profile_release_rows=len(profiles),reference_gene_rows=len(ref),
                matrix_positions=sum(r["total_positions"] for r in matrices),
                missing_positions=sum(r["missing_positions"] for r in matrices))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--manifest",type=Path,default=ROOT/"files.tsv")
    args=p.parse_args()
    print(json.dumps(build(args.raw,args.output,args.manifest),indent=2))
