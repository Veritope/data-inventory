"""Test donor coverage and independently recompute selected groups if --raw is set."""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import hashlib
import json

import h5py
import numpy as np
from verify import read, unpack

ROOT = Path(__file__).resolve().parent


def independent(path, src, g, support, matrix):
    with path.open('rb') as f:
        assert hashlib.file_digest(f, 'sha256').hexdigest() == src['sha256']
    return independent_stream(path, src, g, support, matrix)


def independent_stream(path, src, g, support, matrix):
    """Input must already be authenticated against the pinned source digest."""
    with h5py.File(path, 'r') as f:
        obs=f['obs']
        use=obs['is_primary_data'][:].astype(bool)
        for name,value in [('tissue',g['tissue']),('disease',g['disease']),('cell_type',g['annotation'])]:
            use &= unpack(obs,name)==value
        for factor in g['stratum'].split(' | ') if g['stratum'] else []:
            name,value=factor.split('=',1)
            if name=='treatment_group':
                naive=unpack(obs,'treatment')=='Naive'
                use &= naive if value=='Naive' else ~naive
            else:
                use &= unpack(obs,name)==value
        donors=unpack(obs,'donor_id')
        d=defaultdict(list)
        for j in np.flatnonzero(use):
            d[donors[j]].append(j)
        rows=[ix for ix in d.values() if len(ix)>=10]
        assert len(rows)==int(support['eligible_donor_labels'])>=3
        assert sum(map(len,rows))==int(support['eligible_observations'])
        x=f['raw/X'] if 'raw/X'in f else f['X']
        pos=x['indptr'][:]
        width=x.attrs['shape'][1]
        ncell=np.zeros(width,'int64')
        ndonor=np.zeros(width,'int64')
        mean=np.zeros(width,'float64')
        ids=x['indices']
        vals=x['data']
        for ix in rows:
            hits=np.zeros(width,'int64')
            for j in ix:
                sl=slice(pos[j],pos[j+1])
                hits[np.unique(ids[sl][vals[sl]>0])]+=1
            mean+=hits/len(ix)
            ncell+=hits
            ndonor+=hits>0
        q=int(support['support_row'])
        assert np.array_equal(ncell,matrix['detected_rows'][q])
        assert np.array_equal(ndonor,matrix['detected_donor_labels'][q])
        assert np.allclose(mean/len(rows),matrix['mean_donor_detection'][q],rtol=1e-6,atol=1e-9)
        return sum(map(len,rows))


def verify(root=ROOT,raw=None):
    if not __debug__:
        raise RuntimeError('Enable assertions')
    gs={(r['version'],r['row']):r for r in read(root,'groups.tsv') if r['unit']!='spot'}
    ss=read(root,'donor_support.tsv')
    meta={s['version']:s for s in json.loads((root/'sources.json').read_text()) if s['unit']!='spot'}
    assert len(gs)==len(ss) and set(gs)=={(s['version'],s['row'])for s in ss}
    if raw:
        paths={f.stem:f for f in raw.rglob('*.h5ad')}
    counts=Counter()
    with h5py.File(root/'expression.h5','r') as source, h5py.File(root/'donor_support.h5','r') as h:
        assert h.attrs['min_rows_per_donor']==10 and h.attrs['min_donors']==3
        assert set(h)==set(meta)
        for v in sorted(h):
            m=h[v]
            parent=source[v]
            assert m.attrs['source_sha256']==meta[v]['sha256']
            sel=[s for s in ss if s['version']==v]
            keep=[]
            for s in sel:
                g=gs[v,s['row']]
                assert all(g[f]==s[f] for f in ['catalog_id','observations','donor_labels'])
                obs,nd,no,nl=(int(s[f])for f in ['observations','donor_labels','eligible_observations','eligible_donor_labels'])
                assert 0<=nl<=nd and 10*nl<=no<=obs and nd-nl<=obs-no<=9*(nd-nl)
                assert (nl>=3)==(s['status']=='available')==(s['support_row']!='')
                if nl>=3:
                    assert int(s['support_row'])==len(keep)
                    keep.append(s)
                counts['assessed_groups']+=1
            ix=[int(s['row'])for s in keep]
            assert np.array_equal(m['parent_row'][:],ix)
            if not keep:
                continue
            n=np.array([int(s['eligible_observations']) for s in keep])[:,None]
            d=np.array([int(s['eligible_donor_labels']) for s in keep])[:,None]
            cell,donor,mean=[m[k][:]for k in ('detected_rows','detected_donor_labels','mean_donor_detection')]
            assert cell.shape==donor.shape==mean.shape==(len(ix),len(parent['feature_id']))
            assert np.all(cell>=donor) and np.all(cell<=n) and np.all(donor<=d)
            assert np.all(cell<=parent['detected_rows'][ix]) and np.all(donor<=parent['detected_donor_labels'][ix])
            assert np.array_equal(cell>0,donor>0) and np.array_equal(cell>0,mean>0)
            assert np.all((mean>=0)&(mean<=1)) and np.all(mean<=donor/d+1e-6)
            counts['available_groups']+=len(ix)
            counts['feature_group_pairs']+=cell.size
            counts['eligible_rows_in_available_groups']+=int(n.sum())
            counts['versions_with_available_groups']+=1
            if raw:
                picked=min(keep,key=lambda r:int(r['eligible_observations']))
                count=independent(paths[v],meta[v],gs[v,picked['row']],picked,m)
                counts['independent_groups_checked']+=1
                counts['independent_rows_checked']+=count
    return dict(counts)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--raw',type=Path)
    args=parser.parse_args()
    print(json.dumps(verify(args.root,args.raw),indent=2))
