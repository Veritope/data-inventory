"""Build source-specific protein measurement panels and tissue summaries from verified files."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import csv
import gzip
import hashlib
import io
import math
import re
import warnings

import h5py
import numpy as np
from design import HERE, Inputs, stem, key, single, sheet, rows, save, rectal, h69, RF, LBL


def field(value):
    return "" if value is None else str(value).strip()


def numeric(v):
    if v is None or field(v) in ("", "NA", "NaN", "N/A", "nan"):
        return np.nan
    x = float(v)
    if not math.isfinite(x):
        raise ValueError("Non-finite value other than a declared missing value")
    return x


def feature(i, identifier, symbol="", contaminant=False, reverse=False, site=False, confidence=""):
    return dict(source_row=i, feature_id=field(identifier), gene_label=field(symbol),
                contaminant=int(contaminant), reverse=int(reverse), site_only=int(site),
                confidence=field(confidence))


def values_digest(a):
    return hashlib.sha256(np.ascontiguousarray(a, dtype="<f8").tobytes()).hexdigest()


def observation(a):
    return int(np.isfinite(a).sum())


def quantiles(a):
    """Missing observations stay missing. Preserve the literal zeros in the source."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanpercentile(a,[25,50,75],axis=1,method="linear").T


def median_pair(a):
    if a.shape[1] not in (1,2):
        raise ValueError("Unexpected replicate count")
    if a.shape[1]==1:
        return a[:,0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",category=RuntimeWarning)
        return np.nanmean(a,axis=1)


def summary(a, min_observed=10):
    quart = quantiles(a)
    n = np.isfinite(a).sum(axis=1)
    quart[n<min_observed] = np.nan
    return np.column_stack((n, (a==0).sum(axis=1), quart))


def same(a, b):
    joint = np.isfinite(a) & np.isfinite(b)
    return dict(paired_positions=int(a.size), both_numeric=int(joint.sum()),
                equal_numeric=int((joint & (a==b)).sum()),
                both_missing=int((np.isnan(a)&np.isnan(b)).sum()),
                one_missing=int((np.isnan(a)^np.isnan(b)).sum()))


STATS = ("observed","zeros","q25","median","q75")


class Output:
    def __init__(self, d, root):
        self.d,self.root=d,root
        self.root.mkdir(parents=True,exist_ok=True)
        self.out=h5py.File(root/"protein.h5","w")
        self.out.attrs["note"]="CC0 PRIDE measurement panels. Interpret using protein-matrices.tsv."
        self.channels=[]
        self.matrices=[]
        self.all_features={}
        self.matches=[]

    def add(self,k,code,path,tab,kind,unit,features,a,labels=None,groups=None,cell_names=None):
        m = k+"_"+code
        if m in self.out:
            raise ValueError("Repeated table name")
        a=np.asarray(a,dtype=np.float64)
        assert a.ndim==2 and a.shape[0]==len(features)
        assert not np.isinf(a).any()
        assert len(features)>0
        mode="source columns" if groups is None else "quartiles"
        if groups is None:
            assert labels and len(labels)==len(set(labels))==a.shape[1]
            data=a
            details=[(label,1,[label]) for label in labels]
        else:
            if any(x.ndim!=2 or x.shape[0]!=len(features) or x.shape[1]<10 for x in groups.values()):
                raise ValueError("Group below summary threshold")
            data=np.concatenate([summary(arr) for arr in groups.values()],axis=1)
            details=[(name,arr.shape[1],STATS) for name,arr in groups.items()]
        offset=0
        for name,n,cols in details:
            for label in cols:
                self.channels.append(dict(matrix=m, output_column=offset, stratum=name,
                    statistic=label if groups is not None else "source value", contributors=n,
                    column_note=(cell_names or {}).get(name,"")))
                offset+=1
        assert offset==data.shape[1]
        self.out.create_dataset(m, data=data.astype("<f8"), compression="gzip",compression_opts=5,
            shuffle=True, chunks=(min(256,len(features)),data.shape[1]),fletcher32=True)
        self.all_features[m]=features
        self.matrices.append(dict(catalog_id=self.d.meta[k]["catalog_id"],pxd=k,matrix=m,
            local_file=path.name,worksheet=tab,quantity=kind,unit=unit,feature_rows=len(features),
            distinct_ids=len(set(r["feature_id"] for r in features if r["feature_id"])),
            flagged_features=sum(any(row[x] for x in ("reverse","contaminant","site_only")) for row in features),
            source_columns=a.shape[1],source_positions=a.size,numeric_positions=observation(a),
            missing_positions=int(np.isnan(a).sum()),zero_positions=int((a==0).sum()),
            negative_positions=int((a<0).sum()),output_type=mode,output_columns=data.shape[1],
            source_values_sha256=values_digest(a),output_values_sha256=values_digest(data)))
        print(m,a.shape,data.shape,observation(a),flush=True)
        return m

    def compare(self,m,n,features1,features2,a,b,c1,c2,reason):
        """Compare exact common labels. Primary IDs must be unique in each table."""
        def pairs(u,v):
            x={k:i for i,k in enumerate(u)}
            y={k:i for i,k in enumerate(v)}
            if len(x)!=len(u) or len(y)!=len(v):
                raise ValueError("An ambiguous label prevents the requested comparison")
            present=sorted(x.keys()&y.keys())
            return [x[k] for k in present],[y[k] for k in present]
        ii,jj=pairs(features1,features2)
        ic,jc=pairs(c1,c2)
        assert ii and ic
        stats=same(a[np.ix_(ii,ic)],b[np.ix_(jj,jc)])
        self.matches.append(dict(first_matrix=m,second_matrix=n,scope=reason,
                       common_features=len(ii),common_columns=len(ic),**stats))

    def finish(self):
        self.out.close()
        save(self.root/"protein-matrices.tsv",self.matrices)
        save(self.root/"protein-channels.tsv",self.channels)
        save(self.root/"protein-reuse.tsv",self.matches)
        with (self.root/"protein-features.tsv.gz").open("wb") as dst, gzip.GzipFile(
            filename="", fileobj=dst, mode="wb",mtime=0) as raw, io.TextIOWrapper(raw,encoding="utf-8",newline="") as f:
            header=["matrix","feature_row"]+list(next(iter(self.all_features.values()))[0])
            w=csv.DictWriter(f,header,delimiter="\t",lineterminator="\n")
            w.writeheader()
            for m,ff in self.all_features.items():
                for j,feat in enumerate(ff):
                    w.writerow(dict(matrix=m,feature_row=j,**feat))


def mq(path, prefix):
    csv.field_size_limit(64*1024*1024)
    features, data = [], []
    with path.open(encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t")
        head=next(reader)
        labels={x[len(prefix):]:i for i,x in enumerate(head) if x.startswith(prefix)}
        assert len(labels)==sum(t.startswith(prefix) for t in head) and labels
        index={k:head.index(k) for k in ("Majority protein IDs","Only identified by site","Reverse","Potential contaminant")}
        sym=head.index("Gene names") if "Gene names" in head else None
        for i,row in enumerate(reader,2):
            if len(row)!=len(head):
                raise ValueError(f"Bad row width in {path.name} line {i}")
            features.append(feature(i,row[index["Majority protein IDs"]],row[sym] if sym is not None else "",
                row[index["Potential contaminant"]]=="+", row[index["Reverse"]]=="+", row[index["Only identified by site"]]=="+"))
            data.append([numeric(row[col]) for col in labels.values()])
    return features,np.array(data,dtype="float64"),labels


def maxquant(d,out):
    labels_note={}
    for k in ("PXD015270","PXD030422","PXD031705","PXD036441"):
        for path in d.find(k,"*proteinGroups.txt"):
            is_ratio = k=="PXD030422" or "Secretome" in path.name
            prefix="Ratio H/L normalized " if is_ratio else "LFQ intensity "
            unit="normalized heavy / light" if is_ratio else "reported LFQ intensity"
            features,a,col=mq(path,prefix)
            if k=="PXD030422":
                selected,_=rectal(d)
                by_donor=defaultdict(list)
                for j,offset in enumerate(col.values()):
                    if offset+1 in selected:
                        by_donor[selected[offset+1]].append(j)
                assert len(by_donor)==61 and Counter(map(len,by_donor.values()))=={2:53,1:8}
                groups={}
                for name in ("pCR","Non-pCR"):
                    for req in (1,2):
                        # One equally weighted entry per individual. Eligibility is determined
                        # by unambiguous columns before checking each feature for missingness.
                        vals=[median_pair(a[:,entries]) for uid,entries in by_donor.items() if uid[1]==name and len(entries)>=req]
                        groups[name+(" at least one" if req==1 else " two linked runs")]=np.column_stack(vals)
                assert [v.shape[1] for v in groups.values()]==[32,32,29,21]
                out.add(k,"rectal",path,"",prefix.strip(),"within-label median of normalized reference / tissue",
                       features,a,groups=groups)
            elif k=="PXD031705":
                if "QC" in path.name:
                    assert a.shape[1]==36
                    out.add(k,"qc",path,"",prefix.strip(),"QC runs, "+unit,features,a,list(col))
                else:
                    # Raw-file stems contain either CRC{number}{T/N} or L{number}{T/N}.
                    # For two keys there is an underscore immediately after CRC.
                    stems = [r["source name"] for r in d.annotations[k]]
                    assert {key(x)for x in stems}==d.raw[k]
                    names = [m[1].replace("_","") for s in stems if (m:=re.search(
                        r"(?:^|_)((?:L|CRC)_?\d+[NT])(?:_|$)",s))]
                    assert len(names)==len(set(names))==340
                    assert set(names)<=set(col) and len(set(col)-set(names))==7
                    groups={}
                    for code in ["CRC_T","CRC_N","L_T","L_N"]:
                        pat=code.replace("_",r"\d+")
                        pos=[j for j,name in enumerate(col) if name in names and re.fullmatch(pat,name)]
                        groups[code]=a[:,pos]
                    assert [v.shape[1] for v in groups.values()]==[138,62,126,14]
                    out.add(k,"specimen",path,"",prefix.strip(),"raw-name-linked specimen columns, "+unit,features,a,groups=groups)
            else:
                if k=="PXD015270":
                    code="four_lines"
                elif is_ratio:
                    code="secretome_1" if "-0-" in path.name else "secretome_2"
                else:
                    code="organoid"
                out.add(k,code,path,"",prefix.strip(),unit,features,a,list(col),cell_names=labels_note)


def diann(d,out):
    k="PXD067850"
    p=d.one(k, "*.pg_matrix.tsv")
    notes={r["matrix_label"]:r["label_check"] for r in h69(d)}
    with p.open(encoding="utf-8-sig",newline="") as f:
        it=csv.reader(f,delimiter="\t")
        h=next(it)
        assert h[0]=="Protein.Group" and h[3]=="Genes" and set(h[5:])==set(notes)
        ff,aa=[],[]
        for i,line in enumerate(it,2):
            assert len(line)==len(h)
            ff.append(feature(i,line[0],line[3]))
            aa.append([numeric(x) for x in line[5:]])
    out.add(k,"h69",p,"","protein group","DIA-NN source value",ff,np.array(aa),h[5:],cell_names=notes)
    k="PXD055821"
    design_keys={key(x[RF]) for x in d.annotations[k]}
    assert len(design_keys)==92 and len(d.raw[k])==152
    for prefix,code in [("pg","protein_groups"),("gg","gene_groups"),("unique_genes","unique_genes")]:
        specs=[]
        files=d.find(k,"*."+prefix+"_matrix.tsv")
        assert len(files)==2
        for path in sorted(files,key=lambda x:"-first-pass" not in x.name):
            first = "-first-pass" in path.name
            with path.open(encoding="utf-8-sig",newline="") as f:
                it=csv.reader(f,delimiter="\t")
                head=next(it)
                start=5 if prefix=="pg" else 1
                assert head[0]==("Protein.Group" if start==5 else "Genes")
                channels=[key(x) for x in head[start:]]
                # The file stems of the DIA tables partition, rather than overlap, the SDRF names.
                assert len(channels)==len(set(channels))==60
                assert set(channels)==d.raw[k]-design_keys
                a,features=[],[]
                for i,row in enumerate(it,2):
                    assert len(row)==len(head)
                    features.append(feature(i,row[0],row[3] if start==5 else row[0]))
                    a.append([numeric(v) for v in row[start:]])
            a=np.array(a,dtype="float64")
            m=out.add(k,code+("_first" if first else "_final"),path,"",code.replace("_"," "),
                      "DIA-NN source value",features,a,groups={"all 60 file stems":a})
            specs.append((m,[r["feature_id"] for r in features],a,channels))
        (m,ix,a,coll),(n,jx,b,colr)=specs
        out.compare(m,n,ix,jx,a,b,coll,colr,"same files, two processing passes")


def organoids(d,out):
    k="PXD031634"
    p=d.one(k,"*Proteins.xlsx")
    data=sheet(p)
    h=data[0]
    assert h[1:3]==["Accession","Gene Symbol"] and h[5]=="Contaminant"
    features=[feature(i,r[1],r[2],r[5]=="X",confidence=r[0])for i,r in enumerate(data[1:],2)]
    s=d.annotations[k]
    by_label={r[LBL]:r["characteristics[treatment]"]=="untreated" for r in s}
    assert len(s)==224 and len(by_label)==8
    assert Counter(r[LBL] for r in s)=={x:28 for x in by_label}
    for start,code in [(14,"source"),(22,"normalized"),(30,"scaled")]:
        labels=["TMT"+v.split(": ",1)[1].split(",")[0] for v in h[start:start+8]]
        assert set(labels)==set(by_label)
        assert all(v.endswith("_UT")==by_label[l] for v,l in zip(h[start:start+8],labels))
        a=np.array([[numeric(v) for v in r[start:start+8]] for r in data[1:]])
        out.add(k,code,p,p.stem,"protein abundance",code+" channel value",features,a,labels)
    k="PXD038149"
    specs=[]
    for filename,tab,code in [("Quantitation.xlsx","AreesNoNormalized","source"),
                              ("Quantitation.xlsx","AreesNormalized","normalized"),
                              ("Quantitation2.xlsx","Normalized Areas","expanded")]:
        p=d.one(k,filename)
        data=sheet(p,tab)
        assert data[0][2:4]==["Peak Name","Group"]
        h=data[0][4:]
        ff,aa,ix=[],[],[]
        for i,r in enumerate(data[1:],2):
            pid=field(r[2])
            gene=re.search(r"(?:^|\s)GN=([^\s]+)", field(r[3]))
            ix.append(pid)
            ff.append(feature(i,pid,gene[1] if gene else ""))
            aa.append([numeric(v) for v in r[4:]])
        a=np.array(aa,dtype="float64")
        m=out.add(k,code,p,tab,"peak area","source area" if code=="source" else "normalized area",ff,a,
                  ["column "+str(i)for i in range(5,5+len(h))])
        if code!="source":
            specs.append((m,ix,a,h))
    (m,ix,a,coll),(n,jx,b,colr)=specs
    out.compare(m,n,ix,jx,a,b,coll,colr,"shared peak and measurement names in two workbooks")


def batches(d,out):
    k="PXD029968"
    pair=[]
    for p in d.find(k,"*Batch*.xlsx"):
        batch=int(re.search(r"Batch(\d+)\.xlsx$",p.name)[1])
        for name in (["Proteins","Sheet1"] if batch==6 else ["Proteins"]):
            data=sheet(p,name)
            assert data[0][:2]==["Accession","Gene Symbol"]
            labels=[s.split(": ")[-1] for s in data[0][7:23]]
            assert len(labels)==16 and all(t.startswith("Abundances (Grouped):") for t in data[0][7:23])
            features=[feature(i,r[0],r[1],r[3] is True)for i,r in enumerate(data[1:],2)]
            a=np.array([[numeric(v) for v in r[7:23]]for r in data[1:]])
            m=out.add(k,"batch"+str(batch)+("_copy" if name=="Sheet1" else ""),p,name,
                      "grouped abundance","reported channel abundance",features,a,labels)
            if batch==6:
                pair.append((m,[f["feature_id"] for f in features],a,labels))
    (m,ix,a,coll),(n,jx,b,colr)=pair
    out.compare(m,n,ix,jx,a,b,coll,colr,"same batch, repeated worksheet")


def pooled_tissue(d,out):
    """The workbook spans three RAW file rows for each MaxQuant pool label."""
    k="PXD056781"
    design={key(r[RF]):r for r in d.annotations[k]}
    assert len(design)==39 and set(design)==d.raw[k]
    assert all(r["characteristics[pooled sample]"]=="pooled" for r in design.values())
    table=sheet(d.one(k,"*.xlsx"))[1:]
    assert len(table)==39
    sources,used,notes = set(),set(),{}
    for start in range(0,39,3):
        part=table[start:start+3]
        assert all(r[2] is None and r[3] is None for r in part[1:])
        code=part[0][2]
        group=part[0][3].replace("Sessil Serrated","Sessile Serrated")
        matches=[design[key(r[1])] for r in part]
        assert all(x["characteristics[sample group]"]==group for x in matches)
        source=single(x["source name"] for x in matches)
        assert code not in notes and source not in sources
        used.update(key(r[1]) for r in part)
        sources.add(source)
        notes[code]=group+" pooled material, three RAW files"
    assert used==set(design) and len(sources)==13
    path=d.one(k,"*proteinGroups.txt")
    ff,a,labels=mq(path,"LFQ intensity ")
    assert set(labels)==set(notes)
    out.add(k,"pools",path,"","LFQ intensity","one reported pool",ff,a,list(labels),cell_names=notes)


def hct116(d,out):
    """Keep the original cell-line measurement labels. Report unresolved archive joins."""
    k="PXD067308"
    assert len(d.raw[k])==28 and d.raw[k]=={key(r[RF]) for r in d.annotations[k]}
    results=[]
    joins=[]
    covered=set()
    for path in d.find(k,"*_PG_Quant.tsv"):
        records=rows(path)
        fields=list(records[0])
        assert fields[:2]==["PG.ProteinGroups","PG.Genes"]
        cols=fields[2:]
        assert all(len(r)==len(fields) and None not in r and None not in r.values() for r in records)
        code=path.name.removesuffix("_PG_Quant.tsv")
        simple=[re.sub(r"(?:_raw)?[_.]PG\.Quantity$","",s,flags=re.I) for s in cols]
        base=[("MEKi_"+s if code.startswith("MEKi_") and not s.upper().startswith("MEKI_") else s)
              for s in simple]
        assert len(set(base))==len(set(cols))
        notes={}
        for old,bare,new in zip(cols,simple,base,strict=True):
            if key(new) in d.raw[k]:
                notes[old]="RAW stem match" if bare==new else "RAW stem match after adding MEKi_"
                covered.add(key(new))
            else:
                notes[old]="no RAW stem match"
        ff=[feature(i,r[fields[0]],r[fields[1]]) for i,r in enumerate(records,2)]
        ids=[v["feature_id"] for v in ff]
        assert len(set(ids))==len(ids) and all(ids)
        a=np.array([[np.nan if r[c]=="0.,0001" else numeric(r[c]) for c in cols] for r in records])
        bad=sum(r[c]=="0.,0001" for r in records for c in cols)
        assert np.isnan(a).sum()==bad
        m=out.add(k,code,path,"","PG.Quantity","reported protein group quantity",ff,a,cols,cell_names=notes)
        joins.append(dict(matrix=m,measurement_columns=len(cols),
                          direct_raw=sum(note=="RAW stem match" for note in notes.values()),
                          prefix_raw=sum(note.startswith("RAW stem match after") for note in notes.values()),
                          unmatched_raw=sum(note=="no RAW stem match" for note in notes.values()),
                          malformed_token="0.,0001",malformed_values=bad))
        results.append((m,ids,a,base))
    assert covered==d.raw[k] and len(results)==4
    assert sum(x["malformed_values"] for x in joins)==18955
    for i,j in [(0,1),(2,3)]:
        m,ff,a,cc=results[i]
        n,gg,b,dd=results[j]
        out.compare(m,n,ff,gg,a,b,cc,dd,"exact protein groups and recurring lysate labels")
    save(out.root/"protein-hct116.tsv",joins)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("cache",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--sources",type=Path,default=HERE)
    args=p.parse_args()
    d=Inputs(args.cache,args.sources)
    if (args.output/"protein.h5").exists():
        raise FileExistsError("Use a new output directory")
    out=Output(d,args.output)
    try:
        batches(d,out)
        organoids(d,out)
        diann(d,out)
        maxquant(d,out)
        pooled_tissue(d,out)
        hct116(d,out)
        out.finish()
    finally:
        out.out.close()


if __name__=="__main__":
    main()
