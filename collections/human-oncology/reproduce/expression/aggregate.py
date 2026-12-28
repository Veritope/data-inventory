"""Rebuild the group-level RNA summaries from licensed CELLxGENE H5AD files.

Run python aggregate.py PATH_TO_H5AD_FILES OUTPUT_DIRECTORY [SOURCES_JSON].
The input can use subdirectories. No source code embedded in datasets is run.
Python 3.12, h5py 3.16 and NumPy 2.3 were used to produce the release.
"""
import csv
from functools import lru_cache
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
STR = h5py.string_dtype(encoding="utf-8")
MIN_ROWS = 10

def strings(node):
    if isinstance(node, h5py.Group):
        categories = node["categories"].asstr()[:]
        codes = node["codes"][:].astype(np.int64)
        assert np.all((codes >= -1) & (codes < len(categories)))
        categories = np.concatenate([categories, np.array(["unassigned"], dtype=object)])
        return categories[codes]
    return node.asstr()[:]

def read_labels(obs, extras, spatial):
    n = len(obs["is_primary_data"])
    eligible = obs["is_primary_data"][:].astype(bool)
    if spatial:
        matching = [x for x in obs if x.lower().startswith("pathologist")]
        assert len(matching) <= 1
        if matching:
            label = strings(obs[matching[0]])
        else:
            # A mapped Visium label does not identify a homogeneous single cell.
            assert set(strings(obs['assay']))=={'Visium Spatial Gene Expression V1'}
            label = np.array(['Mapped spot · '+str(x) for x in strings(obs['cell_type'])],dtype=object)
        mask = obs["in_tissue"][:] == 1
        in_tissue = int(mask.sum())
        eligible &= mask & np.array([s.strip().casefold() not in ("exclude", "unassigned", "") for s in label])
    else:
        label = strings(obs["cell_type"])
        in_tissue = None
    # The CRC atlas mixes matrices from contributing studies. Only use rows
    # explicitly marked as raw counts when that source field is requested.
    if 'matrix_type' in extras:
        types=strings(obs['matrix_type'])
        if set(types)!={'raw counts','log norm'}:
            raise ValueError('Review unfamiliar source matrix types')
        eligible &= types=='raw counts'
    factors = [strings(obs["tissue"]), strings(obs["disease"]), label]
    if extras:
        cols = []
        for key in extras:
            if key == 'treatment_group':
                # Only used for the Chan release. Its nine documented labels either say
                # Naive or explicitly name a regimen. Unknown/future labels fail closed.
                labels = strings(obs['treatment'])
                treated = {'Platinum Doublet','Platinum Doublet,Immunotherapy','Platinum Doublet,PARP inhibitor,TMZ',
                           'Platinum Doublet,TKI','Platinum Doublet,Immunotherapy,TKI',
                           'Platinum Doublet,Immunotherapy,TMZ,Other chemotherapy,VEGF inhibitor',
                           'Platinum Doublet,Immunotherapy,TMZ,Other chemotherapy','Immunotherapy'}
                assert set(labels) == treated | {'Naive'}
                cols.append(np.where(labels=='Naive','Naive','regimen listed'))
            else:
                cols.append(strings(obs[key]))
        @lru_cache(maxsize=65536)
        def describe(values):
            assert all(' | ' not in v for v in values)
            return " | ".join(k+"="+v for k,v in zip(extras,values))
        factors.append([describe(vs) for vs in zip(*cols)])
    else:
        factors.append([""]*n)
    keys = list(zip(*factors))
    freq = Counter(k for k,ok in zip(keys,eligible) if ok)
    labels = sorted(k for k,v in freq.items() if v >= MIN_ROWS)
    lookup = {k:i for i,k in enumerate(labels)}
    group = np.fromiter((lookup.get(k,-1) if ok else -1 for k,ok in zip(keys,eligible)),np.int64)
    donor = strings(obs["donor_id"])
    pairs = {}
    memberships = np.full(n,-1,dtype=np.int64)
    for i,j in enumerate(group):
        if j >= 0 and donor[i].strip().casefold() not in ("unknown", "na", "nan", "unassigned", "not applicable", ""):
            memberships[i] = pairs.setdefault((int(j),donor[i]),len(pairs))
    pg = np.array([pair[0] for pair in pairs],dtype=np.int64)
    sizes = np.array([freq[l] for l in labels],dtype=np.int64)
    ndonor = np.bincount(pg,minlength=len(labels))
    assert len(labels) and int(sum(sizes)) == int((group>=0).sum())
    fields = dict(primary_rows=int(obs["is_primary_data"][:].sum()),in_tissue_rows=in_tissue,
                  eligible_rows=int(eligible.sum()),below_minimum_rows=int(eligible.sum()-sum(sizes)),
                  profiled_rows=int(sum(sizes)),groups=len(labels))
    return labels,group,sizes,ndonor,memberships,pg,fields

def aggregate(path,src,dest,*,collect_donors=None,progress=None):
    with h5py.File(path,'r') as h:
        matrix = 'raw/X' if 'raw/X' in h else 'X'
        x = h[matrix]
        assert x.attrs['encoding-type']=='csr_matrix'
        var = h['raw/var' if matrix=='raw/X' else 'var']
        features = strings(var[var.attrs['_index']])
        symbols = strings(var['feature_name'])
        n,p = (int(l) for l in x.attrs['shape'])
        assert n==src['cell_count'] and p==len(features)==len(symbols)==len(set(features))
        spatial = src['unit']=='spot'
        obs = h['obs']
        labels,g,sizes,ndonor,member,membergroup,qc=read_labels(obs,src['strata'],spatial)
        assert qc['primary_rows']==src['primary_cell_count']
        qc.update(matrix=matrix,input_rows=n,features=p)
        ptr=x['indptr'][:].astype(np.int64)
        assert ptr[0]==0 and ptr[-1]==len(x['indices'])==len(x['data']) and len(ptr)==n+1
        assert np.all(ptr[1:]>=ptr[:-1])
        sums=np.zeros((len(labels),p),dtype=np.uint64)
        hits=np.zeros((len(labels),p),dtype=np.uint32)
        if collect_donors is None:
            detected=np.zeros((len(membergroup),p),dtype=bool)
        else:
            if spatial or not np.all((member>=0)==(g>=0)):
                raise ValueError('Donor identifiers required for each retained observation')
            detected=np.zeros((len(membergroup),p),dtype=np.uint32)
            collect_donors.extend([member,membergroup,np.bincount(member[member>=0],minlength=len(membergroup)),detected])
        independent_total=0
        block_rows=2048
        for start in range(0,n,block_rows):
            if progress and start % (64 * block_rows) == 0:
                progress(start,n,independent_total)
            stop=min(n,start+block_rows)
            chunk=slice(ptr[start],ptr[stop])
            col=x['indices'][chunk].astype(np.int64)
            values=x['data'][chunk]
            assert (col>=0).all() and (col<p).all() and np.all(np.isfinite(values))
            rows=np.repeat(np.arange(start,stop,dtype=np.int64),np.diff(ptr[start:stop+1]))
            if 'matrix_type' in src['strata']:
                # Omit untrusted, non-primary and small groups before interpreting counts.
                use=g[rows]>=0
                values=values[use]
                col=col[use]
                rows=rows[use]
            assert np.all(values>=0) and np.equal(values,np.rint(values)).all()
            # A gene counts once per observation, even for duplicate CSR indices.
            if np.any((rows[1:]==rows[:-1])&(col[1:]<=col[:-1])):
                ix=rows*p+col
                uniq,where=np.unique(ix,return_inverse=True)
                values=np.bincount(where,weights=values)
                rows,col=uniq//p,uniq%p
            valid=(g[rows]>=0)&(values>0)
            values=values[valid]
            rows=rows[valid]
            col=col[valid]
            if not len(rows):continue
            independent_total+=int(values.sum(dtype=np.float64))
            local,inv=np.unique(g[start:stop],return_inverse=True)
            # Index the small per-block array, avoiding a sort of the full nonzero vector.
            first=int(local[0]==-1)
            local=local[first:]
            flat=(inv[rows-start]-first)*p+col
            bins=len(local)*p
            sums[local]+=np.bincount(flat,weights=values,minlength=bins).reshape(len(local),p).astype(np.uint64)
            hits[local]+=np.bincount(flat,minlength=bins).reshape(len(local),p).astype(np.uint32)
            ok=member[rows]>=0
            if collect_donors is None:
                detected[member[rows[ok]],col[ok]]=True
            else:
                np.add.at(detected.ravel(),member[rows]*p+col,1)
        donor_hits=np.zeros((len(labels),p),dtype=np.uint32)
        for i,j in enumerate(membergroup):
            donor_hits[j]+=(detected[i]>0)
        assert independent_total==int(sums.sum()) and (sums>=hits).all()
        assert np.all(hits<=sizes[:,None]) and np.all(donor_hits<=ndonor[:,None]) and (hits>=donor_hits).all()
        qc['sum_counts']=independent_total
        group_info=[]
        for i,l in enumerate(labels):
            unit=src['unit']
            if unit=='mixed':
                # Only split published suspension units, always before applying the group threshold.
                assert 'suspension_type' in src['strata']
                unit=dict(x.split('=',1) for x in l[3].split(' | '))['suspension_type']
                assert unit in ('cell','nucleus')
            group_info.append(dict(catalog_id=src['catalog_id'],version=src['version'],row=i,unit=unit,
                                   tissue=l[0],disease=l[1],annotation=l[2],stratum=l[3],observations=int(sizes[i]),
                                   donor_labels=int(ndonor[i]),sum_counts=int(sums[i].sum())))
        with h5py.File(dest,'w') as w:
            w.attrs['version']=src['version']
            w.attrs['source_sha256']=src['sha256']
            w.attrs['catalog_id']=src['catalog_id']
            w.attrs['source_matrix']=matrix
            w.attrs['license']='CC BY 4.0'
            for name,arr in [('feature_id',features),('feature_name',symbols)]:
                w.create_dataset(name,data=arr,dtype=STR,compression='gzip')
            for name,arr in [('sum_counts',sums),('detected_rows',hits),('detected_donor_labels',donor_hits)]:
                w.create_dataset(name,data=arr,chunks=(min(48,len(labels)),min(512,p)),shuffle=True,compression='gzip')
            w.create_dataset('observations',data=sizes)
            w.create_dataset('donor_labels',data=ndonor)
        return qc,group_info

def write_table(path,rows):
    with path.open('w',newline='',encoding='utf-8') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def main():
    raw,out=map(Path,sys.argv[1:3])
    manifest = Path(sys.argv[3]) if len(sys.argv)>3 else HERE/"sources.json"
    sources=json.loads(manifest.read_text())
    assert len(sources)==len({r['version'] for r in sources})
    files={p.stem:p for p in raw.rglob('*.h5ad')}
    out.mkdir(parents=True,exist_ok=True)
    if manifest.resolve() != (out/'sources.json').resolve():
        (out/'sources.json').write_bytes(manifest.read_bytes())
    results=[]
    for src in sources:
        key=src['version']
        path=files[key]
        with path.open('rb') as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
        assert digest==src['sha256'] and path.stat().st_size==src['bytes']
        tmp=out/(key+'.h5')
        meta=out/(key+'.json')
        # Resume only for an identical source, transformation and complete temporary file.
        method=hashlib.sha256(Path(__file__).read_bytes()+json.dumps(src,sort_keys=True).encode()).hexdigest()
        saved=None
        if tmp.is_file() and meta.is_file():
            try:
                candidate=json.loads(meta.read_text())
                with tmp.open('rb') as prior:
                    if candidate.get('method')==method and candidate.get('output_sha256')==hashlib.file_digest(prior,'sha256').hexdigest():
                        saved=candidate
            except (OSError,ValueError):
                pass
        if saved is None:
            part=tmp.with_suffix('.h5.partial')
            qc,groups=aggregate(path,src,part)
            doc=dict(version=key,catalog_id=src['catalog_id'],**qc)
            with part.open('rb') as ready:
                saved=dict(qc=doc,groups=groups,method=method,output_sha256=hashlib.file_digest(ready,'sha256').hexdigest())
            part.replace(tmp)
            metadata_part=meta.with_suffix('.json.partial')
            metadata_part.write_text(json.dumps(saved,ensure_ascii=False))
            metadata_part.replace(meta)
        results.append(saved)
        print(src['catalog_id'],results[-1]['qc']['profiled_rows'],results[-1]['qc']['groups'],flush=True)
    with h5py.File(out/'expression.h5','w') as target:
        target.attrs['unit']='Per source version and group. See groups.tsv and sources.json.'
        for r in results:
            k=r['qc']['version']
            with h5py.File(out/(k+'.h5'),'r') as f:
                group=target.create_group(k)
                for n in f: f.copy(n,group)
                for n in f.attrs:group.attrs[n]=f.attrs[n]
    write_table(out/'groups.tsv',[row for r in results for row in r['groups']])
    write_table(out/'qc.tsv',[r['qc'] for r in results])

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for validation')
    main()
