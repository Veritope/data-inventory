"""Check the tables and HDF5 file. Supply --raw to independently re-sum one group per input."""
from collections import Counter, defaultdict
import argparse
import csv
import hashlib
import json
from pathlib import Path
import h5py
import numpy as np

HERE = Path(__file__).resolve().parent

def read(root, name):
    with (root / name).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def unpack(obs, key):
    v = obs[key]
    if isinstance(v, h5py.Group) and 'categories' in v:
        categories = v['categories'].asstr()[:].tolist()
        return np.array([categories[i] if i >= 0 else 'unassigned' for i in v['codes'][:]], dtype=object)
    return v.asstr()[:]

def recompute(path, src, group, target):
    """Use direct per-observation slicing and integer accumulation, independent of aggregate.py."""
    with path.open('rb') as raw:
        assert hashlib.file_digest(raw, 'sha256').hexdigest() == src['sha256']
    return recompute_stream(path, src, group, target)


def recompute_stream(path, src, group, target):
    """Input must already be authenticated against the pinned source digest."""
    with h5py.File(path, 'r') as f:
        obs = f['obs']
        keep = obs['is_primary_data'][:] == True
        label = 'cell_type'
        if group['unit'] == 'spot':
            label = next((k for k in obs if k.casefold().startswith('pathologist')), 'cell_type')
            keep &= obs['in_tissue'][:] == 1
        annotation=group['annotation']
        if group['unit']=='spot'and label=='cell_type':
            assert annotation.startswith('Mapped spot · ')
            annotation=annotation.removeprefix('Mapped spot · ')
        for key, expected in [('tissue',group['tissue']), ('disease',group['disease']), (label,annotation)]:
            keep &= unpack(obs,key) == expected
        for field in group['stratum'].split(' | ') if group['stratum'] else []:
            key,value = field.split('=',1)
            if key=='treatment_group':
                labels=unpack(obs,'treatment')
                assert value in ('Naive','regimen listed')
                keep &= (labels=='Naive') if value=='Naive' else (labels!='Naive')
            else:
                keep &= unpack(obs,key) == value
        if group['unit']!='spot':
            assert set(unpack(obs,'suspension_type')[keep]) == {group['unit']}
        assert int(sum(keep)) == int(group['observations'])
        donors = unpack(obs,'donor_id')
        d = defaultdict(set)
        raw = f['raw'] if 'raw/X' in f else f
        var = raw['var']
        assert np.array_equal(unpack(var,var.attrs['_index']),target['feature_id'].asstr()[:])
        assert np.array_equal(unpack(var,'feature_name'),target['feature_name'].asstr()[:])
        x = raw['X']
        p = len(target['feature_id'])
        counts, hits, unique_donors = np.zeros((3,p),dtype=np.int64)
        ptr = x['indptr'][:]
        data,indices = x['data'], x['indices']
        for i in np.nonzero(keep)[0]:
            sl = slice(ptr[i],ptr[i+1])
            values = data[sl].astype(np.int64)
            keys = indices[sl]
            np.add.at(counts, keys, values)
            active = np.unique(keys[values > 0])
            hits[active] += 1
            name = donors[i]
            if name.strip().casefold() not in {'unknown','na','nan','unassigned','not applicable',''}:
                d[name].update(active.tolist())
        assert len(d) == int(group['donor_labels'])
        for keys in d.values():
            if keys:
                unique_donors[list(keys)] += 1
        for k,v in (('sum_counts',counts),('detected_rows',hits),('detected_donor_labels',unique_donors)):
            assert np.array_equal(target[k][int(group['row'])],v), (src['version'], k)

def verify(root,raw=None):
    if not __debug__:
        raise RuntimeError('Use Python without -O so assertions are enabled')
    sources = json.loads((root/'sources.json').read_text(encoding='utf-8'))
    qc = read(root,'qc.tsv')
    groups = read(root,'groups.tsv')
    by_version = defaultdict(list)
    for g in groups:
        by_version[g['version']].append(g)
    if raw:
        inputs = {p.stem:p for p in raw.rglob('*.h5ad')}
    total = Counter()
    with h5py.File(root/'expression.h5','r') as h:
        assert len(h) == len(sources) == len(qc)
        assert set(h) == set(by_version) == {s['version'] for s in sources}
        for s,r in zip(sources,qc):
            key = s['version']
            m = h[key]
            rows = by_version[key]
            n,p = len(rows),int(r['features'])
            assert key == r['version'] == m.attrs['version']
            assert m.attrs['catalog_id'] == r['catalog_id'] == s['catalog_id']
            assert m.attrs['source_sha256'] == s['sha256']
            assert n == int(r['groups'])
            assert int(r['input_rows']) == s['cell_count'] >= int(r['primary_rows']) == s['primary_cell_count']
            assert int(r['primary_rows']) >= int(r['eligible_rows'])
            assert int(r['eligible_rows']) == int(r['profiled_rows']) + int(r['below_minimum_rows'])
            assert len(set(m['feature_id'].asstr()[:])) == p == len(m['feature_name'])
            assert all(int(g['row']) == i and g['catalog_id']==s['catalog_id'] for i,g in enumerate(rows))
            if s['unit']=='mixed':
                assert 'suspension_type'in s['strata']
                assert {g['unit'] for g in rows}=={'cell','nucleus'}
                for g in rows:
                    assert 'suspension_type='+g['unit']in g['stratum'].split(' | ')
            else:
                assert all(g['unit']==s['unit'] for g in rows)
            for field in ['observations','donor_labels']:
                assert np.array_equal(m[field][:],[int(g[field]) for g in rows])
            a,b,c = (m[field][:] for field in ['sum_counts','detected_rows','detected_donor_labels'])
            assert a.shape == b.shape == c.shape == (n,p)
            assert np.all(a>=b) and np.all(b>=c) and np.all((a>0)==(b>0))
            assert np.all(b<=m['observations'][:][:,None])
            assert np.all(c<=m['donor_labels'][:][:,None])
            assert np.all(m['donor_labels'][:] <= m['observations'][:])
            assert np.all(m['observations'][:] >= 10) and m['observations'][:].sum()==int(r['profiled_rows'])
            assert int(a.sum())==int(r['sum_counts'])
            assert np.array_equal(a.sum(axis=1),[int(g['sum_counts']) for g in rows])
            total['feature_group_pairs'] += n*p
            for g in rows:
                total[g['unit']]+=int(g['observations'])
            total['groups'] += n
            total['versions'] += 1
            if raw:
                selected = min(rows, key=lambda g:abs(int(g['observations'])-53))
                recompute(inputs[key],s,selected,m)
                total['independent_groups_checked'] += 1
                total['independent_features_checked'] += p
                total['independent_rows_checked'] += int(selected['observations'])
    return dict(total)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for validation')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw', type=Path)
    parser.add_argument('--root', type=Path, default=HERE)
    args = parser.parse_args()
    print(json.dumps(verify(args.root,args.raw),indent=2))
