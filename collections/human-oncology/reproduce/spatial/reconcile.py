"""Reconcile versioned Space Ranger, pathology and CELLxGENE inputs.

Only the public HDF5 matrices, text tables and low resolution tissue images
are read. No supplied analysis code or serialized R objects run here.
"""
from argparse import ArgumentParser
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import struct
import time
from urllib.request import Request, urlopen
from urllib.parse import urlparse
import zipfile

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.io import mmread


HERE = Path(__file__).resolve().parent
SITE = "zenodo-7760264-crc-visium-pathology"
CX = "cellxgene-crc-cms-visium"
LAYER = "all annotated"
LEVELS = ("CMS1","CMS2","CMS3","CMS4")


def require(test, text):
    if not test:
        raise ValueError(text)


def table(path, data):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def load(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def binary_hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def input_path(source, tenx, cx, fetch):
    key, name, target = source["cache_key"], source["object_name"], source["url"]
    n = int(source["object_bytes"])
    require(n>0 and n==int(source["checked_bytes"]) and source["verification"]=="full", "Full file required")
    if source["catalog_id"]==CX:
        require(re.fullmatch(r"[0-9a-f-]{36}\.h5ad",key) and name==key and
                target=="https://datasets.cellxgene.cziscience.com/"+key, "Invalid CELLxGENE source")
        path = cx/key
    else:
        require(re.fullmatch("file[0-9]{2}",key) and re.fullmatch(r"[a-zA-Z0-9_]+\.zip",name)
                and target=="https://zenodo.org/api/records/7760264/files/"+name+"/content", "Invalid Zip source")
        path = tenx/key
    if not path.is_file() and fetch:
        time.sleep(1.5)
        req = Request(target,headers={"User-Agent":"Veritope-inventory/1.0 (+https://github.com/Veritope/data-inventory)"})
        with urlopen(req,timeout=250) as response:
            data = response.read(n+1)
        require(len(data)==n and hashlib.sha256(data).hexdigest()==source["sha256"], "Changed "+key)
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open("xb") as f:
            f.write(data)
    require(path.stat().st_size==n and binary_hash(path)==source["sha256"],"Check failed for "+key)
    return path


def code(label):
    hit = re.search(r"A[0-9]{6}[_ ]Rep[12]",label)
    require(hit is not None, "Unrecognized section name")
    return hit[0].replace(" ","_")


def pathology(path):
    panels = {}
    with zipfile.ZipFile(path) as z:
        for info in z.infolist():
            if not info.filename.endswith(".csv"):
                continue
            require(info.file_size<1_000_000,"Large annotation file")
            key = code(info.filename)
            require(key not in panels, "Repeated pathology section")
            rows = list(csv.reader(io.StringIO(z.read(info).decode("utf-8-sig"))))
            fields = rows.pop(0)
            require(len(fields)==2 and fields[0]=="Barcode" and fields[1] in {
                "Pathologist Annotation","Pathologist annotation","Pathologist Annotations","Pathologist_KH"},
                    "Unknown pathology format")
            data = {barcode:(j,group) for j,(barcode,group) in enumerate(rows)}
            require(len(data)==len(rows),"Repeated pathology barcode")
            panels[key] = (fields[1],data)
    require(len(panels)==14,"Incomplete pathology archive")
    return panels


def labels(h):
    if isinstance(h,h5py.Group):
        cats = h["categories"].asstr()[:]
        return [cats[j] if j>=0 else "" for j in h["codes"][:]]
    return h.asstr()[:].tolist()


def compressed(group, shape):
    data = group["data"][:]
    require(np.isfinite(data).all() and np.min(data)>0 and np.max(data)<65536 and (data==np.floor(data)).all(),
            "Unexpected value in sparse matrix")
    m = csr_matrix((data.astype(np.int32), group["indices"][:], group["indptr"][:]),shape=shape)
    m.check_format(full_check=True)
    m.sort_indices()
    require(m.has_canonical_format, "Duplicated sparse coordinate")
    return m


def which(z, suffix):
    members = [t for t in z.infolist() if t.filename.endswith("/"+suffix) and not t.filename.startswith("__MACOSX/")]
    require(len(members)==1 and members[0].file_size < 500_000_000, "Missing or repeated "+suffix)
    return members[0]


def archive_matrix(z, kind, verify_mtx):
    prefix = kind+"_feature_bc_matrix"
    with h5py.File(io.BytesIO(z.read(which(z,prefix+".h5"))),"r") as h:
        g = h["matrix"]
        genes = labels(g["features/id"])
        names = labels(g["features/name"])
        bars = labels(g["barcodes"])
        require(len(set(genes))==len(genes)==len(names) and len(set(bars))==len(bars), "Bad 10x keys")
        require(tuple(g["shape"][:])==(len(genes),len(bars)), "Bad 10x shape")
        require(set(labels(g["features/feature_type"]))=={"Gene Expression"}, "Unexpected feature type")
        x = compressed(g,(len(bars),len(genes)))
    if verify_mtx:
        def member(filename):
            return gzip.decompress(z.read(which(z,prefix+"/"+filename))).decode().splitlines()
        require(member("barcodes.tsv.gz")==bars, "Barcodes differ between formats")
        ids = [r.split("\t")[:2] for r in member("features.tsv.gz")]
        require(ids==[list(t) for t in zip(genes,names)], "Gene keys differ between formats")
        with gzip.open(z.open(which(z,prefix+"/matrix.mtx.gz")), "rb") as stream:
            y = mmread(stream).T.tocsr()
        require(y.shape==x.shape and y.nnz==x.nnz and (y!=x).nnz==0, "Matrix Market and HDF5 differ")
    return genes,names,bars,x


def archive(z, verify):
    meta = json.loads(z.read(which(z,"spatial/scalefactors_json.json")))
    image = z.read(which(z,"spatial/tissue_lowres_image.png"))
    require(image[:8]==b"\x89PNG\r\n\x1a\n" and image[12:16]==b"IHDR", "Missing low-resolution image")
    width,height = struct.unpack(">II", image[16:24])
    scale = float(meta["tissue_lowres_scalef"])
    diameter = float(meta["spot_diameter_fullres"])*scale
    lines = csv.reader(io.StringIO(z.read(which(z,"spatial/tissue_positions_list.csv")).decode()))
    coords = {}
    for key,*values in lines:
        require(len(values)==5 and key not in coords,"Unexpected coordinate row")
        coords[key] = tuple(map(int,values))
    genes, names, bars, raw = archive_matrix(z,"raw",verify)
    fi, fn, filtered, tissue = archive_matrix(z,"filtered",verify)
    require(genes==fi and names==fn, "10x feature order changed")
    require(set(bars)==set(coords) and set(filtered)=={b for b,v in coords.items() if v[0]}, "Tissue mask changed")
    indices = {b:i for i,b in enumerate(bars)}
    index = [indices[b] for b in filtered]
    require((raw[index]!=tissue).nnz==0,"Raw and filtered values differ")
    return genes,names,bars,raw,filtered,tissue,coords,image,width,height,scale,diameter


def add_sparse(h, counts):
    """Store the full filtered UMI matrix in feature-major order for fast queries."""
    t = counts.T.tocsr()
    t.sort_indices()
    require(t.nnz<2**32 and t.shape[1]<65536 and t.data.max()<65536, "Encoding overflow")
    h.attrs["shape"]=t.shape
    for key,a,dtype in [("indptr",t.indptr,"<u4"),("spot",t.indices,"<u2"),("umi",t.data,"<u2")]:
        h.create_dataset(key,data=a.astype(dtype),compression="gzip",compression_opts=4,shuffle=True,track_times=False)


def metric(m):
    x = np.asarray(m.sum(axis=0,dtype=np.int64)).flatten()
    require(x.sum()>0,"Empty group")
    return x


def finite_number(x):
    return repr(float(x)) if np.isfinite(x) else ""


def section(zpath, hpath, src, xs, annotation, out, store, verify):
    key, pair, ver = src["section"], src["replicate_group"], xs["version"]
    with zipfile.ZipFile(zpath) as z:
        (ids,names,bars,m,filtered,xf,coords,image,width,height,scale,diameter) = archive(z,verify)
    with h5py.File(hpath,"r") as h:
        o,v = h["obs"],h["var"]
        cb = labels(o["_index"])
        ci = labels(v["_index"])
        cn = labels(v["feature_name"])
        require(len(cb)==len(set(cb))==len(bars) and set(cb)==set(bars), "Spot identifiers changed")
        require(len(ci)==len(set(ci))==len(cn) and not v["feature_is_filtered"][:].any(), "Filtered features")
        require(h["X"].attrs["encoding-type"]=="csr_matrix" and o["is_primary_data"][:].all(), "Unexpected matrix")
        cx = compressed(h["X"],(len(cb),len(ci)))
        donors,sites = set(labels(o["donor_id"])),set(labels(o["tissue"]))
        require(len(donors)==len(sites)==1, "Heterogeneous section")
        donor = next(iter(donors))
        site = next(iter(sites))
        loc = np.asarray([coords[b] for b in cb],dtype=np.int64)
        for j,k in enumerate(("in_tissue","array_row","array_col")):
            require(np.array_equal(loc[:,j],o[k][:]), "Array positions changed")
        require(np.array_equal(loc[:,[4,3]],h["obsm/spatial"][:]), "Different pixel positions")
        pat = [k for k in o if k.casefold().startswith("pathologist")]
        require(len(pat)==1, "Pathology field ambiguity")
        groups = labels(o[pat[0]])
        scores = np.stack([o["q05_spot_factors"+k][:] for k in LEVELS],axis=1)
    require(not np.isinf(scores).any() and np.all(np.isnan(scores)==np.isnan(scores[:,:1])), "Unexpected score coverage")
    source_field, lookup = annotation
    require(set(lookup)==set(filtered), "Pathology coverage differs from tissue mask")
    require(all(g==(lookup[b][1] if b in lookup else "") for b,g in zip(cb,groups)), "Pathology labels differ")
    raw_index = {b:j for j,b in enumerate(bars)}
    cx_index = {b:j for j,b in enumerate(cb)}
    space_pos = {g:i for i,g in enumerate(ids)}
    cx_pos = {g:i for i,g in enumerate(ci)}
    shared = sorted(space_pos.keys() & cx_pos.keys())
    za = [space_pos[g] for g in shared]
    ca = [cx_pos[g] for g in shared]
    common = m[[raw_index[b] for b in cb]][:,za]
    alternate = cx[:,ca]
    require((common!=alternate).nnz==0, "Counts differ on common Ensembl IDs")
    common_total = int(common.sum())
    shared_nonzero = int(common.nnz)
    del alternate, common
    group = store.create_group(key)
    group.attrs["version"] = ver
    add_sparse(group,xf)
    (out/"images"/(key+".png")).write_bytes(image)
    tissue_cx = [cx_index[b] for b in filtered]
    values = scores[tissue_cx]
    cx_assignment = np.asarray(groups,dtype=object)[tissue_cx]
    raw_sums = xf.sum(axis=1,dtype=np.int64).A1
    n_features = np.diff(xf.indptr)
    require(np.min(raw_sums)>0 and np.min(n_features)>0, "Empty tissue profile")
    spots = []
    for j,b in enumerate(filtered):
        _,y,x,py,px = coords[b]
        require(0<=px*scale<width and 0<=py*scale<height, "Image coordinate out of bounds")
        spot = dict(section=key, filtered_row=j, raw_row=raw_index[b], atlas_row=cx_index[b],
                    annotation_row=lookup[b][0], array_row=y, array_col=x, pixel_row=py, pixel_col=px,
                    label=lookup[b][1], sum_counts=int(raw_sums[j]), features=int(n_features[j]))
        spot.update({"q05_"+k:finite_number(v) for k,v in zip(LEVELS,values[j])})
        spots.append(spot)
    unique = sorted(set(cx_assignment))
    masks = {g:cx_assignment==g for g in unique}
    eligible = np.array([s.strip().casefold() not in {"","exclude","unassigned"} for s in cx_assignment])
    outputs = {}
    summary = []
    for tag,mask in [(LAYER,eligible),*masks.items()]:
        n = int(mask.sum())
        x = metric(xf[mask])
        included = tag not in {"","exclude","unassigned"} and n>=10
        summary.append(dict(catalog_id=SITE,section=key,version=ver,category=tag or "(blank)",
                            tissue_spots=n, scored_spots=int(np.isfinite(values[mask,0]).sum()),
                            sum_counts=int(x.sum()), detected_features=int(np.count_nonzero(x)), eligible=int(included)))
        if included:
            outputs[tag] = x
    scores_ok = int(np.isfinite(values[:,0]).sum())
    exact_names = sum(names[space_pos[g]]==cn[cx_pos[g]] for g in shared)
    info = dict(catalog_id=SITE,section=key,replicate_group=pair,version=ver,tissue=site,annotation_field=source_field,
                array_positions=len(bars),tissue_spots=len(filtered),excluded_spots=int((cx_assignment=="exclude").sum()),
                blank_spots=int((cx_assignment=="").sum()),annotated_spots=int(eligible.sum()),
                scored_spots=scores_ok,source_features=len(ids),atlas_features=len(ci),shared_features=len(shared),
                same_symbol=exact_names,same_row=sum(g==t for g,t in zip(ids,ci)),shared_nonzero=shared_nonzero,
                equal_positions=len(bars)*len(shared),shared_counts=common_total,raw_counts=int(m.sum()),
                atlas_counts=int(cx.sum()),tissue_counts=int(raw_sums.sum()),tissue_nonzero=int(xf.nnz),
                image_width=width,image_height=height,scale=repr(scale),spot_diameter=repr(diameter),
                image_sha256=hashlib.sha256(image).hexdigest(),formats_checked="h5 and mtx" if verify else "h5")
    return info,summary,spots,outputs,donor,(ids,names,ci,cn)


def summarize(dup,counts):
    records = []
    keys = sorted(counts)
    for j,key in enumerate(keys):
        for other in keys[j+1:]:
            labels_used = sorted(set(counts[key]) & set(counts[other]))
            for tag in labels_used:
                a,b = counts[key][tag],counts[other][tag]
                p,q = a/a.sum(),b/b.sum()
                distance = float(np.sum(np.abs(p-q))/2)
                records.append(dict(catalog_id=SITE,first_section=key,second_section=other,category=tag,
                                    same_donor=int(dup[key]==dup[other]), first_umis=int(a.sum()),second_umis=int(b.sum()),
                                    shared_positive=int(((a>0)&(b>0)).sum()), total_variation=f"{distance:.9f}"))
    return records


def features(meta):
    ids,names,ci,cn = meta
    where = {k:j for j,k in enumerate(ci)}
    for j,(k,name) in enumerate(zip(ids,names)):
        i = where.pop(k,None)
        yield dict(feature_row=j, ensembl=k, symbol=name, atlas_index=i,
                   atlas_symbol=cn[i] if i is not None else None, coverage="both" if i is not None else "original only")
    for k,i in where.items():
        yield dict(feature_row=None,ensembl=k,symbol=None,atlas_index=i,atlas_symbol=cn[i],coverage="atlas only")


def save_compressed(path, records):
    with path.open("wb") as stream, gzip.GzipFile(fileobj=stream,filename="",mode="wb",mtime=0) as binary:
        with io.TextIOWrapper(binary,encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter="\t",lineterminator="\n")
            w.writeheader()
            w.writerows(records)


def build(sources, tenx, cx, out, fetch=False, verify=True):
    by_key = {r["section"]:r for r in sources if r["role"]=="section"}
    alt = {r["section"]:r for r in sources if r["role"]=="atlas"}
    require(set(by_key)==set(alt) and len(by_key)==14 and
            all(re.fullmatch("S0[1-7][AB]",k) for k in by_key), "Incomplete section key")
    anno = next(r for r in sources if r["role"]=="annotation")
    annotations = pathology(input_path(anno,tenx,cx,fetch))
    require(set(annotations)=={code(r["object_name"]) for r in by_key.values()}, "Section key mismatch")
    out.mkdir(exist_ok=True, parents=True)
    (out/"images").mkdir(exist_ok=True)
    donors, vectors = {}, {}
    reference = None
    details, aggregates, coordinate_rows = [], [], []
    with h5py.File(out/"spatial.h5", "w") as store:
        store.attrs["source"] = "10.5281/zenodo.7760264"
        for key in sorted(by_key):
            print(key,flush=True)
            source, xs = by_key[key], alt[key]
            require(source["version"]==xs["version"] and source["replicate_group"]==xs["replicate_group"]==key[:-1],
                    "Section map changed")
            v = section(input_path(source,tenx,cx,fetch),input_path(xs,tenx,cx,fetch),source,xs,
                        annotations[code(source["object_name"])],out,store,verify)
            info,summary,spots,profiles,donor,meta = v
            if reference is None:
                reference = meta
            require(reference==meta,"Feature definitions differ between sections")
            details.append(info)
            aggregates.extend(summary)
            coordinate_rows.extend(spots)
            donors[key] = donor
            vectors[key] = profiles
    require(len(set(donors.values()))==7 and all((a[:-1]==b[:-1])==(donors[a]==donors[b])
              for a in by_key for b in by_key),"Pair groups inconsistent with atlas donor labels")
    save_compressed(out/"spots.tsv.gz",coordinate_rows)
    save_compressed(out/"features.tsv.gz",list(features(reference)))
    table(out/"cms-sections.tsv",details)
    table(out/"cms-pathology.tsv",aggregates)
    table(out/"cms-comparisons.tsv",summarize(donors,vectors))
    print("Verified",len(details),"sections and",len(coordinate_rows),"tissue positions")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--manifest",type=Path,default=HERE.parents[1]/"cms-files.tsv")
    p.add_argument("--space-ranger",type=Path,required=True)
    p.add_argument("--atlas",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--skip-mtx",action="store_true",help="Skip the additional Matrix Market checks")
    args=p.parse_args()
    build(load(args.manifest),args.space_ranger,args.atlas,args.out,args.fetch,not args.skip_mtx)
