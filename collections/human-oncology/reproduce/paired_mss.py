"""Build matched, descriptive RNA detection summaries from the colorectal atlas.

Run python paired_mss.py INPUT.h5ad NEW_DIRECTORY. Use only the pinned version.
By default, compare tumor with normal specimens within a tissue. Pass --liver
to compare liver metastases with colorectal tumor specimens in the same donors.
The second comparison pools colorectal sites within each study and stratum.
The detection difference compares specimen classes and is descriptive.
No sample or donor identifiers are exported. Groups can share donor labels.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import sys

import h5py
import numpy as np

from atlas import CATALOG, DIGEST, VERSION, read_field, save_table

MATCH = ("study_id", "assay", "treatment_status_before_resection",
         "mismatch_repair_deficiency_status","tissue","anatomic_region",
         "cell_type_coarse_crc_atlas", "cell_type")
KEYS = MATCH + ("donor_id", "sample_type", "microsatellite_status", "matrix_type",
                "sample_id", "disease")
MIN_CELLS = 10
MIN_LABELS = 3


def match_cells(cols, primary, liver=False):
    """Create an internal assignment from each cell to an anonymous donor and specimen class."""
    if not __debug__:
        raise RuntimeError("Validation requires assertions")
    assert all(len(cols[k][1]) == len(primary) for k in KEYS)

    def include(key, *values):
        labels, codes = cols[key]
        return np.isin(codes, np.flatnonzero(np.isin(labels, values)))

    def label(key, i):
        lab, code = cols[key]
        return str(lab[code[i]])

    arms = ("primary", "liver") if liver else ("normal", "tumor")
    match_fields = tuple(k for k in MATCH if k not in ("tissue", "anatomic_region")) if liver else MATCH
    side = include("sample_type", "metastasis" if liver else "tumor")
    eligible = primary & include("matrix_type","raw counts") & include("microsatellite_status","MSS")
    eligible &= include("mismatch_repair_deficiency_status", "pMMR", "unassigned")
    if liver:
        colon = include("tissue", "colon", "rectum", "ascending colon", "descending colon", "transverse colon",
                        "sigmoid colon", "caecum", "right colon", "left colon", "colorectal mucosa",
                        "hepatic flexure of colon", "splenic flexure of colon", "rectosigmoid junction")
        eligible &= (side & include("tissue", "liver")) | (include("sample_type", "tumor") & colon)
    else:
        eligible &= include("sample_type", "tumor", "normal")
    eligible &= include("treatment_status_before_resection", "naive", "treated")
    eligible &= ~include("cell_type_coarse_crc_atlas", "unassigned")
    if not liver:
        eligible &= ~include("cell_type_coarse_crc_atlas", "Cancer cell")
    eligible &= ~include("donor_id", "unknown", "unassigned", "", "na", "not applicable")
    obs = np.flatnonzero(eligible)
    nd = len(cols["donor_id"][0])
    assert math.prod(len(cols[k][0]) for k in match_fields) * nd * 2 < 2**63
    code = np.zeros(len(obs),dtype=np.int64)
    for key in match_fields:
        code *= len(cols[key][0])
        code += cols[key][1][obs]
    paired = code * nd + cols["donor_id"][1][obs]
    # Even codes are the baseline arm. Odd codes are the comparison arm.
    bins = paired * 2 + side[obs]
    keys, sizes = np.unique(bins, return_counts=True)
    large = keys[sizes >= MIN_CELLS]
    candidates = np.intersect1d(large[large%2 == 0]//2, large[large%2 == 1]//2)
    groups, sizes = np.unique(candidates//nd, return_counts=True)
    supported = groups[sizes >= MIN_LABELS]
    pairs = candidates[np.isin(candidates//nd, supported)]
    take = np.isin(paired, pairs)
    sel = obs[take]
    # Indices are compact only within the calculation. They never leave memory.
    members = np.full(len(primary), -1, dtype=np.int64)
    members[sel] = np.searchsorted(pairs,paired[take]) * 2 + side[sel]
    sample = cols["sample_id"][1]
    n = np.bincount(members[sel])
    assert len(n) == 2 * len(pairs) and n.min() >= MIN_CELLS
    assert not np.intersect1d(sample[sel[~side[sel]]],sample[sel[side[sel]]]).size
    size = n.reshape(-1,2)
    report, groups_idx = [], []
    for code_value in supported:
        key_rows = sel[code[take] == code_value]
        ix = np.flatnonzero(pairs//nd == code_value)
        groups_idx.append(ix)
        metadata = {k:label(k,key_rows[0]) for k in match_fields}
        r = dict(catalog_id=CATALOG,version=VERSION,paired_row=len(report),**metadata,
                 matched_donor_labels=len(ix))
        if liver:
            for k in ("tissue", "anatomic_region"):
                labels, codes = cols[k]
                ids = np.unique(codes[key_rows[~side[key_rows]]])
                r["primary_" + k + "_labels"] = " | ".join(sorted(str(labels[j]) for j in ids))
        for arm,typ in enumerate(arms):
            cell_group=key_rows[side[key_rows]==arm]
            r[typ+"_cells"] = len(cell_group)
            r[typ+"_sample_labels"] = len(np.unique(sample[cell_group]))
            r[typ+"_disease_normal_cells"] = int(np.sum(cols["disease"][1][cell_group] ==
                                                  cols["disease"][0].tolist().index("normal")))
            assert len(cell_group) == size[ix,arm].sum()
            assert len(np.unique(cols["donor_id"][1][cell_group])) == len(ix)
        report.append(r)
    # Verify all eligible pairs independently by counting tuples without mixed-radix indices.
    independent = Counter(zip(*(cols[k][1][obs] for k in match_fields+("donor_id",)), side[obs]))
    valid = [k[:-1] for k,nobs in independent.items() if k[-1] and nobs >= MIN_CELLS and
             independent[k[:-1]+(False,)] >= MIN_CELLS]
    independently_supported = Counter(k[:-1] for k in valid)
    expected = {tuple(str(cols[key][0][i]) for key,i in zip(match_fields,k)):j
                for k,j in independently_supported.items() if j >= MIN_LABELS}
    actual = {tuple(row[key] for key in match_fields):row["matched_donor_labels"] for row in report}
    assert len(valid)==len(candidates) and actual==expected
    qc = dict(version=VERSION,sha256=DIGEST,candidate_cells=len(obs),
              minimum_cells_per_arm=MIN_CELLS,minimum_pairs=MIN_LABELS,
              pairs_before_group_threshold=len(candidates),groups_before_threshold=len(groups),
              groups=len(report),donor_group_pairs=len(pairs),studies=len({r["study_id"] for r in report}),
              distinct_donor_labels=len(np.unique(pairs%nd)),distinct_sample_labels=len(np.unique(sample[sel])),
              **{"matched_"+arms[0]+"_cells":int(n[::2].sum()), "matched_"+arms[1]+"_cells":int(n[1::2].sum())})
    return members,n,groups_idx,report,qc


def counts(x, members, sizes, progress=False):
    ptr = x["indptr"][:].astype("int64")
    n, p = map(int,x.attrs["shape"])
    assert n == len(members) and len(ptr)==n+1
    assert ptr[0]==0 and np.all(np.diff(ptr)>=0) and ptr[-1]==len(x["data"])==len(x["indices"])
    hits = np.zeros((len(sizes),p),dtype=np.uint32)
    data, column = x["data"], x["indices"]
    for start in range(0,n,1024):
        stop = min(n,start+1024)
        labels = members[start:stop]
        if labels.max() < 0:
            continue
        sl = slice(ptr[start],ptr[stop])
        ids = column[sl]
        values = data[sl]
        local = np.repeat(np.arange(stop-start),np.diff(ptr[start:stop+1]))
        mask = labels[local]>=0
        values = values[mask]
        assert np.all(np.isfinite(values)) and np.all(values>=0) and np.all(np.rint(values)==values)
        mask[mask] = values>0
        ids = ids[mask]
        local = local[mask]
        assert ids.size == 0 or (ids.min()>=0 and ids.max()<p)
        # Deduplicate feature indices within a cell before counting detection.
        if np.any((local[1:]==local[:-1])&(ids[1:]<=ids[:-1])):
            local,ids = divmod(np.unique(local*p+ids),p)
        np.add.at(hits.ravel(),labels[local]*p+ids,1)
        if progress and start%65536==0:
            print("Processed through",stop,flush=True)
    assert np.all(hits<=sizes[:,None])
    return hits


def verify_selected(x, members, hits, sizes, groups, rows, arms):
    """Rescan the smallest retained group within each contributing study from direct row slices."""
    chosen=[]
    for study in sorted({r["study_id"] for r in rows}):
        ix=min((i for i,r in enumerate(rows) if r["study_id"]==study),
               key=lambda i: rows[i][arms[0]+"_cells"]+rows[i][arms[1]+"_cells"])
        chosen.extend(groups[ix].tolist())
    checked = 0
    p = x.attrs["shape"][1]
    # Use consecutive slices of up to 1024 rows to avoid rereading tiny compressed HDF chunks.
    lookup = {2*q+side:i for i,(q,side) in enumerate((q,side) for q in chosen for side in [0,1])}
    test = np.zeros((len(lookup),p),dtype="int64")
    ptr=x["indptr"][:]
    use=np.flatnonzero(np.isin(members,list(lookup)))
    data,ids=x["data"],x["indices"]
    for batch in np.unique(use//1024):
        ix=use[use//1024==batch]
        left=ptr[ix[0]]
        right=ptr[ix[-1]+1]
        v=data[left:right]
        c=ids[left:right]
        for i in ix:
            sl=slice(ptr[i]-left,ptr[i+1]-left)
            positive=np.unique(c[sl][v[sl]>0])
            test[lookup[members[i]],positive]+=1
            checked+=1
    assert checked==int(sizes[list(lookup)].sum())
    for j,k in lookup.items():
        assert np.array_equal(hits[j],test[k])
    return dict(independent_groups=len({r["study_id"] for r in rows}),
                independent_rows=checked,features_per_group=int(p))


def calculate(h, cols, primary, out, liver=False):
    arms = ("primary", "liver") if liver else ("normal", "tumor")
    baseline, target = arms
    prefix = "paired_liver" if liver else "paired_mss"
    members,n,subgroups,rows,qc=match_cells(cols,primary,liver)
    print("Cohort",qc,flush=True)
    raw=h["raw"]
    x=raw["X"]
    assert x.attrs["encoding-type"]=="csr_matrix"
    p=int(x.attrs["shape"][1])
    hits=counts(x,members,n,True)
    print("Checking study groups",flush=True)
    qc.update(verify_selected(x,members,hits,n,subgroups,rows,arms))
    qc["feature_group_pairs"]=len(rows)*p
    layers={}
    for field in [baseline+"_detected_cells",target+"_detected_cells","pairs_higher_"+target,"pairs_lower_"+target,
                  baseline+"_mean",target+"_mean","paired_delta","paired_sd"]:
        layers[field]=np.zeros((len(rows),p),dtype="float64" if field.endswith(("mean","delta","sd")) else "uint32")
    for i,ix in enumerate(subgroups):
        a,b=2*ix,2*ix+1
        nt,tt=n[a,None],n[b,None]
        control,case=hits[a].astype("int64"),hits[b].astype("int64")
        reference, comparison = control/nt, case/tt
        delta = comparison-reference
        layers[baseline+"_detected_cells"][i]=control.sum(axis=0)
        layers[target+"_detected_cells"][i]=case.sum(axis=0)
        layers["pairs_higher_"+target][i]=(case*nt>control*tt).sum(axis=0)
        layers["pairs_lower_"+target][i]=(case*nt<control*tt).sum(axis=0)
        layers[baseline+"_mean"][i]=reference.mean(axis=0)
        layers[target+"_mean"][i]=comparison.mean(axis=0)
        layers["paired_delta"][i]=delta.mean(axis=0)
        layers["paired_sd"][i]=delta.std(axis=0,ddof=1)
        assert np.allclose(layers[target+"_mean"][i]-layers[baseline+"_mean"][i],layers["paired_delta"][i])
        assert np.all(layers["pairs_higher_"+target][i]+layers["pairs_lower_"+target][i]<=len(ix))
    out.mkdir(parents=True,exist_ok=True)
    tmp=out/(prefix+".h5.partial")
    var=raw["var"]
    with h5py.File(tmp,"w") as dest:
        dest.attrs.update(source_sha256=DIGEST,version=VERSION,catalog_id=CATALOG,license="CC BY 4.0")
        for label,name in [("feature_id",var.attrs["_index"]),("feature_name","feature_name")]:
            node=var[name]
            names=node["categories"].asstr()[:][node["codes"][:]] if isinstance(node,h5py.Group) else node.asstr()[:]
            assert len(names)==p
            dest.create_dataset(label,data=names,dtype=h5py.string_dtype("utf-8"),compression="gzip")
        for k,v in layers.items():
            dest.create_dataset(k,data=v,compression="gzip",shuffle=True,chunks=(min(len(rows),40),256))
    tmp.replace(out/(prefix+".h5"))
    save_table(out/(prefix+".tsv"),rows)
    (out/(prefix+".json")).write_text(json.dumps(qc,indent=2)+"\n",encoding="utf-8")
    return qc


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h5ad",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--liver",action="store_true",help="Liver metastases minus primary colorectal tumor specimens")
    args=parser.parse_args()
    with args.h5ad.open("rb") as inp:
        if hashlib.file_digest(inp,"sha256").hexdigest()!=DIGEST:
            raise ValueError("Source version or checksum mismatch")
    with h5py.File(args.h5ad,"r") as h:
        obs=h["obs"]
        cols={k:read_field(obs[k]) for k in KEYS}
        print(calculate(h,cols,obs["is_primary_data"][:].astype(bool),args.out,args.liver))

if __name__=="__main__":
    main()
