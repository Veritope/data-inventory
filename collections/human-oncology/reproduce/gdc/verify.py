"""Check released summaries. Supply --cache for an independent numeric audit."""
from collections import Counter,defaultdict
import argparse
import csv
import gzip
import hashlib
import io
import math
from pathlib import Path
import statistics
import warnings
import h5py
import numpy as np
from cohorts import read_table,collect,SITES
ROOT=Path(__file__).resolve().parent


def check(out):
    groups=read_table(out/'gdc-groups.tsv')
    inputs=read_table(out/'gdc-files.tsv')
    assert len({r['file_id'] for r in inputs})==len(inputs)==1726
    assert sum(int(r['bytes']) for r in inputs)==5185756542
    assert sum(int(r['missing_values']) for r in inputs)==12734
    assert Counter(r['assay'] for r in inputs)=={'rna':1226,'rppa':500}
    assert len(read_table(out/'genes.tsv'))==60660
    assert len(read_table(out/'gdc-antibodies.tsv'))==487
    total=0
    with h5py.File(out/'summary.h5','r') as h:
        assert h.attrs['data_release']=='46.0'
        for a,n in [('rna',60660),('rppa',487)]:
            rows=[r for r in groups if r['assay']==a]
            assert h[a+'/mean'].shape==(len(rows),n)
            for i,r in enumerate(rows):
                assert int(r['row'])==i and int(r['features'])==n
                matrix={k:v[i] for k,v in h[a].items()}
                support=matrix['contributors']
                assert int(support.max())<=int(r['cases'])
                good=support>=int(r['minimum_contributors'])
                assert good.sum()==int(r['reported_features'])
                assert np.all(matrix['positive']<=support) and np.all(matrix['positive'][~good]==0)
                for field in ('mean','median','q25','q75'):
                    assert np.array_equal(np.isfinite(matrix[field]),good)
                assert (matrix['q25'][good]<=matrix['median'][good]).all()
                assert (matrix['median'][good]<=matrix['q75'][good]).all()
                if a=='rna':
                    assert (support==int(r['cases'])).all()
                    if not r['reference_role']:
                        assert matrix['mean'].min()>=0
                total+=int(good.sum())
    print('Checked',len(groups),'groups and',total,'supported positions',flush=True)


def raw(out,root):
    """Re-read every source as delimited text with independent aggregation."""
    data,*rest=collect(root)
    genes=read_table(out/'genes.tsv')
    gene_keys=[r['gene_id'].encode() for r in genes]
    antigens=[r['agid'] for r in read_table(out/'gdc-antibodies.tsv')]
    samples=defaultdict(set)
    arrays={}
    for i,r in enumerate(read_table(out/'gdc-files.tsv'),1):
        fid=r['file_id']
        m=data[fid]
        b=gzip.decompress((root/'checked'/(fid+'.gz')).read_bytes())
        assert hashlib.sha256(b).hexdigest()==r['sha256']
        assert hashlib.md5(b,usedforsecurity=False).hexdigest()==m['md5']==r['provider_md5']
        if r['assay']=='rna':
            rows=b.splitlines()[6:]
            assert len(rows)==60660
            def parsed():
                for line,key in zip(rows,gene_keys):
                    q=line.split(b'\t')
                    assert q[0]==key and len(q)==9
                    yield float(q[6])
            values=np.fromiter(parsed(),dtype=np.float64,count=len(rows))
            assert np.isclose(float(r['sum_tpm']),values.sum(),rtol=0,atol=.00001)
        else:
            records=list(csv.reader(io.StringIO(b.decode()),delimiter='\t'))[1:]
            lookup={line[0]:float(line[5]) for line in records if line[5]!='NA'}
            values=np.array([lookup.get(x,np.nan) for x in antigens])
            assert len(records)-len(lookup)==int(r['missing_values'])
        if m['role']=='Primary Tumor':
            samples[m['sample']].add(m['assay'])
        arrays[fid]=values
        if i%200==0:
            print('Re-read',i,flush=True)
    paired={s for s,kinds in samples.items() if len(kinds)==2}
    def case_arrays(row,role):
        by_case=defaultdict(lambda:defaultdict(list))
        for fid,m in data.items():
            if m['screen']!='colorectal' or m['site'] not in SITES or m['project']!=row['project'] or m['assay']!=row['assay']:
                continue
            if row['msi_status']!='all' and row['msi_status']!=m['msi']:
                continue
            if 'same sample' in role:
                if m['sample'] not in paired or m['role']!='Primary Tumor':
                    continue
            elif m['role']!=role:
                continue
            by_case[m['case']][m['sample']].append(arrays[fid])
        def avg(xs):
            return xs[0] if len(xs)==1 else np.nanmean(xs,axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            return {key:avg([avg(vals) for vals in blocks.values()]) for key,blocks in by_case.items()}
    checked=0
    with h5py.File(out/'summary.h5','r') as h:
        for g in read_table(out/'gdc-groups.tsv'):
            q=case_arrays(g,g['target_role'])
            if g['reference_role']:
                ref=case_arrays(g,g['reference_role'])
                q={cid:x-ref[cid] for cid,x in q.items() if cid in ref}
            assert len(q)==int(g['cases'])
            m=np.stack(list(q.values()))
            n=np.count_nonzero(np.isfinite(m),axis=0)
            indices=np.where(n>=int(g['minimum_contributors']))[0]
            val=m[:,indices]
            expect={'mean':np.nanmean(val,axis=0),'positive':np.sum(val>0,axis=0),
                    'contributors':n[indices],'median':np.nanmedian(val,axis=0)}
            expect['q25'],expect['q75']=np.nanpercentile(val,[25,75],axis=0)
            for field,vals in expect.items():
                released=h[g['assay']+'/'+field][int(g['row'])][indices]
                np.testing.assert_allclose(released,vals,rtol=1e-12,atol=1e-12)
            checked+=len(indices)
    print('Recomputed',checked,'supported positions across all six statistics',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path,nargs='?',default=ROOT)
    parser.add_argument('--cache',type=Path)
    args=parser.parse_args()
    check(args.out)
    if args.cache:
        raw(args.out,args.cache)
