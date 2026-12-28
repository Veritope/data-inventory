"""Verify public RNA and protein files and build case-weighted summaries.

python build.py path/to/private-cache path/to/new-output
Keep the private cache out of version control.
"""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
import hashlib
import io
from pathlib import Path
import warnings
import h5py
import numpy as np
import pandas as pd
from cohorts import BASE, STAMP, SITES, PROJECTS, aggregate_metadata, table, read

GENES=['gene_id','gene_name','gene_type','unstranded','stranded_first','stranded_second',
       'tpm_unstranded','fpkm_unstranded','fpkm_uq_unstranded']
PROTEINS=['AGID','lab_id','catalog_number','set_id','peptide_target','protein_expression']
CONTROL=('N_unmapped','N_multimapping','N_noFeature','N_ambiguous')
THRESHOLD=10
PRIMARY='Primary Tumor'
NORMAL='Solid Tissue Normal'
MODEL='Next Generation Cancer Model'
META='Metastatic'


def open_file(root,fid,d):
    f=root/'checked'/(fid+'.gz')
    with gzip.open(f,'rb') as r:
        b=r.read(d['size']+1)
    info=read(f.with_suffix('.info'))
    assert fid==info['file_id'] and len(b)==d['size']==info['bytes']
    assert hashlib.sha256(b).hexdigest()==info['sha256']
    assert hashlib.md5(b,usedforsecurity=False).hexdigest()==d['md5']==info['provider_md5']
    assert info['url']==BASE+'data/'+fid
    return b,info


def rna(b,features):
    top,header=b.split(b'\n',2)[:2]
    assert top in (b'# gene-model: GENCODE v36',b'# gene-model: GENCODE vv36')
    assert header.decode().split('\t')==GENES
    x=pd.read_csv(io.BytesIO(b),sep='\t',skiprows=1,na_filter=False,quoting=csv.QUOTE_NONE,
                  dtype=str,usecols=['gene_id','gene_name','gene_type','unstranded','tpm_unstranded'])
    assert len(x)==60664 and tuple(x.gene_id[:4])==CONTROL and (x.tpm_unstranded[:4]=='').all()
    y=x.iloc[4:]
    ref=y[GENES[:3]].reset_index(drop=True)
    if not features:
        assert ref.gene_id.is_unique and ref.gene_id.str.startswith('ENSG').all()
        features.append(ref)
    else:
        assert ref.equals(features[0]),'Feature order or annotation changed'
    v=y.tpm_unstranded.to_numpy(dtype='float64')
    n=y.unstranded.to_numpy(dtype='int64')
    assert np.isfinite(v).all() and (v>=0).all() and (n>=0).all()
    return v,dict(annotation=top.decode().split()[-1],observed_values=len(v),missing_values=0,
                  assay_rows=len(v),panel='',sum_tpm=f'{v.sum():.5f}',sum_unstranded=int(n.sum()))


def rppa(b,annotations):
    tab=csv.DictReader(io.StringIO(b.decode()),delimiter='\t')
    assert tab.fieldnames==PROTEINS
    sites=set()
    panel=set()
    vals={}
    for r in tab:
        key=r['AGID']
        assert key not in sites
        sites.add(key)
        desc=(r['lab_id'],r['catalog_number'],r['peptide_target'])
        stored,versions=annotations.setdefault(key,(desc,set()))
        assert desc==stored
        versions.add(r['set_id'])
        panel.add(r['set_id'])
        if r['protein_expression']!='NA':
            v=float(r['protein_expression'])
            assert np.isfinite(v)
            vals[key]=v
    assert len(sites) in (247,487)
    return vals,dict(annotation='',observed_values=len(vals),missing_values=len(sites)-len(vals),
                     assay_rows=len(sites),panel=','.join(sorted(panel)),sum_tpm='',sum_unstranded='')


def groups(data,assay):
    """Each analysis is a single project. Match roles by case and assays by sample."""
    samples={(d['project'],d['sample']) for d in data.values()
             if d['assay']!=assay and d['role']==PRIMARY}
    by=defaultdict(lambda:defaultdict(list))
    for fid,d in sorted(data.items()):
        if d['assay']!=assay or d['screen']!='colorectal' or d['site'] not in SITES:
            continue
        pid=d['project']
        if pid not in PROJECTS:
            continue
        role=d['role']
        if pid=='PECGS-COPECC':
            assert role=='unspecified' and d['descriptor']=='Primary' and d['tissue']=='Tumor'
        if role not in (PRIMARY,MODEL,NORMAL,META,'unspecified'):
            continue
        status=['all']
        if d['msi'] in ('MSS','MSI-L','MSI-H'):
            status.append(d['msi'])
        for label in status:
            by[pid,label,role][d['case']].append(fid)
            if role==PRIMARY and (pid,d['sample']) in samples:
                by[pid,label,'Primary Tumor (same sample RNA and RPPA)'][d['case']].append(fid)
    for (pid,label,role),ids in sorted(by.items()):
        if len(ids)<THRESHOLD:
            continue
        yield pid,label,role,'',ids,{}
        if assay=='rna' and role in (PRIMARY,META):
            for left,base in ((role,NORMAL),(MODEL,role)):
                a=by.get((pid,label,left),{})
                b=by.get((pid,label,base),{})
                common=sorted(set(a)&set(b))
                if len(common)>=THRESHOLD:
                    yield pid,label,left,base,{c:a[c] for c in common},{c:b[c] for c in common}


def mean(values):
    x=np.asarray(values,dtype='float64')
    n=np.isfinite(x).sum(axis=0)
    return np.divide(np.nansum(x,axis=0),n,where=n>0,out=np.full(n.shape,np.nan))


def case_values(ids,values,data):
    """First average files per sample, then samples of the same role per case."""
    out=[]
    for cid,fids in sorted(ids.items()):
        samples=defaultdict(list)
        for k in fids:
            samples[data[k]['sample']].append(values[k])
        out.append(mean([mean(v) for v in samples.values()]))
    return np.stack(out)


def describe(g,assay,i,proj,label,role,base,a,b,values,data):
    x=case_values(a,values,data)
    if b:
        assert a.keys()==b.keys()
        x=x-case_values(b,values,data)
    n=np.isfinite(x).sum(axis=0)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='All-NaN slice encountered',category=RuntimeWarning)
        q=np.nanquantile(x,[.25,.5,.75],axis=0,method='linear')
    counts=(x>0).sum(axis=0)
    for field,array in [('contributors',n),('mean',mean(x)),('q25',q[0]),('median',q[1]),('q75',q[2]),('positive',counts)]:
        if field in ('positive','contributors'):
            array=array.astype('uint16')
            if field=='positive':
                array[n<THRESHOLD]=0
        else:
            array[n<THRESHOLD]=np.nan
        if field not in g:
            g.create_dataset(field,shape=(0,len(array)),maxshape=(None,len(array)),dtype=array.dtype,
                             chunks=(1,min(4096,len(array))),compression='gzip',shuffle=True,fletcher32=True)
        g[field].resize(i+1,axis=0)
        g[field][i]=array
    stats={}
    for which,dct in [('target',a),('reference',b)]:
        used=[f for group in dct.values() for f in group]
        stats[which+'_files']=len(used)
        stats[which+'_samples']=len({data[f]['sample'] for f in used})
    return dict(assay=assay,row=i,project=proj,msi_status=label,target_role=role,reference_role=base,
                summary='paired_difference' if b else 'case_distribution',cases=len(a),**stats,
                features=len(n),reported_features=int((n>=THRESHOLD).sum()),minimum_contributors=THRESHOLD)


def build(root,out):
    out.mkdir(parents=True,exist_ok=False)
    data=aggregate_metadata(root,out)
    files=[]
    annotation={}
    features=[]
    values={}
    for j,(fid,d) in enumerate(sorted(data.items()),1):
        raw,r=open_file(root,fid,d)
        if d['assay']=='rna':
            values[fid],qc=rna(raw,features)
        else:
            values[fid],qc=rppa(raw,annotation)
        files.append(dict(screen=d['screen'],project=d['project'],assay=d['assay'],file_id=fid,
                          url=r['url'],bytes=d['size'],provider_md5=d['md5'],sha256=r['sha256'],
                          checked_utc=r['checked_at'],**qc))
        if j%150==0:
            print('Checked',j,flush=True)
    assert len({r['sha256'] for r in files})==len(files)
    table(out/'gdc-files.tsv',files)
    ag=sorted(annotation)
    assert len(ag)==487
    ag_ref=[dict(agid=k,lab_id=annotation[k][0][0],catalog_number=annotation[k][0][1],
                 peptide_target=annotation[k][0][2],sets=','.join(sorted(annotation[k][1]))) for k in ag]
    for fid,d in data.items():
        if d['assay']=='rppa':
            values[fid]=np.asarray([values[fid].get(k,np.nan) for k in ag])
    features[0].to_csv(out/'genes.tsv',sep='\t',index=False)
    table(out/'gdc-antibodies.tsv',ag_ref)
    panels=[]
    with h5py.File(out/'summary.h5','x') as h:
        h.attrs['data_release']=STAMP
        h.attrs['minimum_contributors']=THRESHOLD
        for assay in ('rna','rppa'):
            g=h.create_group(assay)
            for i,args in enumerate(groups(data,assay)):
                panels.append(describe(g,assay,i,*args,values,data))
    table(out/'gdc-groups.tsv',panels)
    print('Files',len(files),'bytes',sum(x['bytes'] for x in files))
    print('Groups',Counter(r['assay'] for r in panels))
    print('Reported positions',sum(r['reported_features'] for r in panels))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep Python assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('output',type=Path)
    ns=p.parse_args()
    build(ns.cache,ns.output)
