"""Reconcile each assay stratum with its parent group. The releases overlap."""
import csv
import json
from collections import defaultdict, Counter
from pathlib import Path
import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent


def table(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def verify(root=ROOT):
    if not __debug__:
        raise RuntimeError('Enable assertions for validation')
    extra=root/'stratified'
    meta={s['version']:s for s in json.loads((root/'sources.json').read_text())}
    q={s['version']:s for s in json.loads((extra/'sources.json').read_text())}
    def key(g):
        v=g['version']
        fields=g['stratum'].split(' | ') if g['stratum'] else []
        base=meta[v]['strata']
        assert [f.split('=',1)[0] for f in fields[:len(base)]]==base
        return (v,g['unit'],g['tissue'],g['disease'],g['annotation'],tuple(fields[:len(base)]))
    base_rows=table(root/'groups.tsv')
    parent={key(g):g for g in base_rows}
    assert len(parent)==len(base_rows)
    strata=defaultdict(list)
    assays=defaultdict(set)
    primary=Counter()
    for r in table(root/'assays.tsv'):
        v=r['version']
        assert r['catalog_id']==meta[v]['catalog_id']
        assays[v].add(r['assay'])
        primary[v]+=int(r['primary_rows'])
    assert set(assays)==set(meta)
    assert all(primary[v]==s['primary_cell_count'] for v,s in meta.items())
    assert set(q)=={k for k,v in assays.items() if len(v)>1}
    for s in table(extra/'groups.tsv'):
        pk=key(s)
        assert pk in parent
        assert dict(t.split('=',1) for t in s['stratum'].split(' | '))['assay'] in assays[s['version']]
        strata[pk].append(s)
    summary=Counter()
    with h5py.File(root/'expression.h5','r') as a, h5py.File(extra/'expression.h5','r') as b:
        assert set(a)==set(meta) and set(b)==set(q)
        for v in sorted(q):
            x,y=a[v],b[v]
            assert meta[v]['sha256']==q[v]['sha256']
            for f in ('feature_id','feature_name'):
                assert np.array_equal(x[f][:],y[f][:])
            ax={n:x[n][:] for n in ('sum_counts','detected_rows','detected_donor_labels')}
            by={n:y[n][:] for n in ax}
            for pk,group in parent.items():
                if pk[0]!=v:
                    continue
                j=int(group['row'])
                children=strata.get(pk,[])
                ix=[int(s['row']) for s in children]
                total=sum(int(s['observations']) for s in children)
                difference=int(group['observations'])-total
                assert difference>=0
                summary['parent_groups']+=1
                summary['complete_groups' if difference==0 else 'groups_with_omissions']+=1
                summary['strata']+=len(children)
                summary['retained_observations']+=total
                summary['omitted_observations']+=difference
                for field,values in by.items():
                    arow=ax[field][j]
                    chunks=values[ix]
                    if field=='detected_donor_labels':
                        # One donor can contribute to multiple strata.
                        assert np.all(chunks<=arow)
                        if not difference:
                            assert np.all(chunks.sum(axis=0)>=arow)
                    else:
                        agg=chunks.sum(axis=0)
                        assert np.all(agg<=arow)
                        if not difference:
                            assert np.array_equal(agg,arow)
                        if field=='detected_rows':
                            assert np.all(arow-agg<=difference)
                summary['parent_features_compared']+=ax['sum_counts'].shape[1]
    return dict(summary)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    args=parser.parse_args()
    print(json.dumps(verify(args.root),indent=2))
