"""Compute equal-donor detection summaries, retaining no donor identifiers.

Run python donor_support.py RAW_DIRECTORY [OUTPUT_ROOT]. The root must contain
the released expression files, groups and sources for the two resolutions.
"""
from collections import defaultdict
import argparse
import csv
import hashlib
import json
from pathlib import Path
import h5py
import numpy as np
from aggregate import read_labels, strings, write_table

ROOT=Path(__file__).resolve().parent
MIN_ROWS=10
MIN_DONORS=3


def prepare(src,obs,master,rows,p):
    labels,group,counts,nd,member,pg,qc=read_labels(obs,src['strata'],False)
    assert np.array_equal(master['observations'][:],counts)
    assert np.array_equal(master['donor_labels'][:],nd)
    assert len(rows)==len(labels) and np.all((member>=0)==(group>=0))
    assert labels==[(t['tissue'],t['disease'],t['annotation'],t['stratum']) for t in rows]
    return member,pg,np.bincount(member[member>=0],minlength=len(pg)),np.zeros((len(pg),p),dtype=np.uint32)


def save_group(src,out,master,rows,inputs):
    member,pg,sizes,hits=inputs
    n=len(rows)
    p=hits.shape[1]
    group=out.create_group(src['version'])
    group.attrs['source_sha256']=src['sha256']
    group.attrs['catalog_id']=src['catalog_id']
    observed=master['detected_rows'][:]
    positive=master['detected_donor_labels'][:]
    eligible_donors=np.zeros(n,dtype=np.int32)
    eligible_rows=np.zeros(n,dtype=np.int32)
    ok=[]
    metadata=[]
    for i,r in enumerate(rows):
        ix=np.flatnonzero(pg==i)
        assert int(sizes[ix].sum())==int(r['observations'])
        assert np.array_equal(hits[ix].sum(axis=0),observed[i])
        assert np.array_equal(np.count_nonzero(hits[ix],axis=0),positive[i])
        keep=ix[sizes[ix]>=MIN_ROWS]
        eligible_donors[i]=len(keep)
        eligible_rows[i]=sizes[keep].sum()
        use=len(keep)>=MIN_DONORS
        ndx=len(ok) if use else ''
        if use:
            ok.append((i,keep))
        metadata.append(dict(catalog_id=src['catalog_id'],version=src['version'],row=i,
                             observations=r['observations'],donor_labels=r['donor_labels'],
                             eligible_observations=int(eligible_rows[i]),eligible_donor_labels=int(eligible_donors[i]),
                             support_row=ndx,status='available' if use else 'fewer_than_three_eligible_labels'))
    group.create_dataset('parent_row',data=np.array([i for i,_ in ok],dtype=np.int32))
    if not ok:
        return metadata
    shape=(len(ok),p)
    dpos=np.zeros(shape,dtype='uint16')
    cpos=np.zeros(shape,dtype='uint32')
    det=np.zeros(shape,dtype='float32')
    for j,(i,ix) in enumerate(ok):
        h=hits[ix]
        assert len(ix)<65536 and np.all(h<=sizes[ix,None])
        dpos[j]=np.count_nonzero(h,axis=0)
        cpos[j]=h.sum(axis=0)
        det[j]=(h/sizes[ix,None]).mean(axis=0)
        assert np.all(dpos[j]<=positive[i]) and np.all(cpos[j]<=observed[i])
        assert np.all((det[j]>0)==(dpos[j]>0)) and np.all(det[j]<=1)
    for key,a in [('detected_donor_labels',dpos),('detected_rows',cpos),('mean_donor_detection',det)]:
        group.create_dataset(key,data=a,compression='gzip',shuffle=True,chunks=(min(32,len(ok)),min(p,512)))
    return metadata


def make(raw,root,only=False):
    if not __debug__:
        raise RuntimeError('Enable assertions')
    from contextlib import ExitStack
    paths={t.stem:t for t in raw.rglob('*.h5ad')}
    roots=[root] if only else [root,root/'stratified']
    manifests=defaultdict(dict)
    rows=defaultdict(list)
    metadata=defaultdict(list)
    with ExitStack() as stack:
        output={}
        original={}
        for d in roots:
            for r in json.loads((d/'sources.json').read_text(encoding='utf-8')):
                if r['unit']!='spot':
                    manifests[r['version']][d]=r
            with (d/'groups.tsv').open(encoding='utf-8',newline='') as fh:
                for t in csv.DictReader(fh,delimiter='\t'):
                    rows[d,t['version']].append(t)
            original[d]=stack.enter_context(h5py.File(d/'expression.h5','r'))
            h=output[d]=stack.enter_context(h5py.File(d/'donor_support.h5.partial','w'))
            h.attrs['min_rows_per_donor']=MIN_ROWS
            h.attrs['min_donors']=MIN_DONORS
            h.attrs['unit']='Cell or nucleus. Interpret within a source version and one group.'
        for v,specs in sorted(manifests.items(),key=lambda t:next(iter(t[1].values()))['bytes']):
            path=paths[v]
            src=next(iter(specs.values()))
            with path.open('rb') as f:
                assert hashlib.file_digest(f,'sha256').hexdigest()==src['sha256']
            with h5py.File(path,'r') as f:
                matrix='raw/X' if 'raw/X'in f else 'X'
                x=f[matrix]
                var=f['raw/var' if matrix=='raw/X' else 'var']
                n,p=map(int,x.attrs['shape'])
                ids=strings(var[var.attrs['_index']])
                parts=[]
                for d,s in specs.items():
                    m=original[d][v]
                    assert m.attrs['source_sha256']==s['sha256']==src['sha256']
                    assert np.array_equal(ids,m['feature_id'].asstr()[:])
                    parts.append((d,s,m,prepare(s,f['obs'],m,rows[d,v],p)))
                ptr=x['indptr'][:].astype('int64')
                for first in range(0,n,1024):
                    stop=min(first+1024,n)
                    span=slice(ptr[first],ptr[stop])
                    col=x['indices'][span].astype('int64')
                    dat=x['data'][span]
                    row=np.repeat(np.arange(first,stop),np.diff(ptr[first:stop+1]))
                    assert np.isfinite(dat).all() and (dat>=0).all() and (col>=0).all() and (col<p).all()
                    if not np.all(dat>0):
                        col,row=col[dat>0],row[dat>0]
                    if np.any((row[1:]==row[:-1])&(col[1:]<=col[:-1])):
                        unique=np.unique(row*p+col)
                        row,col=unique//p,unique%p
                    for d,s,m,(membership,_,_,hits) in parts:
                        members=membership[row]
                        use=members>=0
                        indices=members[use]*p+col[use]
                        np.add.at(hits.ravel(),indices,1)
                for d,s,m,part in parts:
                    meta=save_group(s,output[d],m,rows[d,v],part)
                    metadata[d].extend(meta)
                    output[d].flush()
                del parts,part,hits
                print(src['catalog_id'],v,n,len(specs),flush=True)
    for d in roots:
        (d/'donor_support.h5.partial').replace(d/'donor_support.h5')
        write_table(d/'donor_support.tsv',sorted(metadata[d],key=lambda t:(t['version'],t['row'])))
        print('Summary',d,len(metadata[d]),sum(v['status']=='available' for v in metadata[d]))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw',type=Path)
    parser.add_argument('root',type=Path,nargs='?',default=ROOT)
    parser.add_argument('--single',action='store_true',help='Process only the supplied root')
    args=parser.parse_args()
    make(args.raw,args.root,args.single)
