"""Find exact feature symbols or IDs across the released CELLxGENE summaries.

Example: python query_expression.py EPCAM --all --tissue colon --unit cell --require-support
The default uses the main panel only. --all includes the additional reference panel.
Use --root for a particular folder, including the overlapping stratified summaries.
"""
import argparse
from contextlib import ExitStack
import csv
import sys
from collections import defaultdict
from pathlib import Path
import h5py

ROOT=Path(__file__).resolve().parent
FIELDS=['query','status','resolution','catalog_id','version','row','unit','tissue','disease','annotation','stratum',
        'feature_id','feature_name','observations','donor_labels','detected_rows','detected_donor_labels',
        'row_fraction','donor_label_fraction','gene_sum_counts','group_sum_counts','assay','tissue_type',
        'support_status','eligible_observations','eligible_donor_labels','eligible_detected_rows',
        'eligible_detected_donor_labels','eligible_pooled_fraction','mean_donor_detection']

def gen(terms,root=ROOT,*,catalog='',tissue='',disease='',unit='',annotation='',min_donors=0,
        min_observations=0,version='',stratum=None,assay='',tissue_type='',require_support=False):
    """Return source-specific numbers without pooling subjects or feature versions."""
    terms=list(dict.fromkeys(t.strip() for t in terms if t.strip()))
    if not terms:
        raise ValueError('At least one nonblank symbol or ID is required')
    targets=set(terms)
    context=defaultdict(list)
    info={}
    files=[root/'assays.tsv',root.parent/'assays.tsv']
    if any(p.exists() for p in files):
        with next(p for p in files if p.exists()).open(newline='',encoding='utf-8') as f:
            for s in csv.DictReader(f,delimiter='\t'):
                context[s['version']].append(s)
    if (root/'donor_support.tsv').exists():
        with (root/'donor_support.tsv').open(newline='',encoding='utf-8') as f:
            info={(s['version'],s['row']):s for s in csv.DictReader(f,delimiter='\t')}
    if require_support and not info:
        raise ValueError('Missing donor support tables')
    groups=defaultdict(list)
    with (root/'groups.tsv').open(newline='',encoding='utf-8') as fh:
        for row in csv.DictReader(fh,delimiter='\t'):
            if catalog and row['catalog_id']!=catalog: continue
            if version and row['version']!=version: continue
            if unit and row['unit']!=unit:continue
            if int(row['donor_labels'])<min_donors or int(row['observations'])<min_observations:continue
            if not all(term.casefold() in row[col].casefold() for col,term in
                       [('tissue',tissue),('disease',disease),('annotation',annotation)]):continue
            factors=row['stratum'].split(' | ') if row['stratum'] else []
            if not set(stratum or []).issubset(factors):continue
            ctx=[r for r in context[row['version']]if r['unit']==row['unit']]
            assay_label=next((s[6:]for s in factors if s.startswith('assay=')),None)
            assays={assay_label} if assay_label else {s['assay']for s in ctx}
            tissue_label=next((s[len('tissue_type='):]for s in factors if s.startswith('tissue_type=')),None)
            types={tissue_label} if tissue_label else {s['tissue_type']for s in ctx}
            if assay and assays!={assay}:continue
            if tissue_type and types!={tissue_type}:continue
            row['assay']=' | '.join(sorted(assays))
            row['tissue_type']=' | '.join(sorted(types))
            match=info.get((row['version'],row['row']))
            if not match:
                row['support_status']='spatial_unit' if row['unit']=='spot' else 'unavailable'
            else:
                row['support_status']=match['status']
                row['eligible_observations']=match['eligible_observations']
                row['eligible_donor_labels']=match['eligible_donor_labels']
            if require_support and row['support_status']!='available':continue
            row['group_sum_counts']=row.pop('sum_counts')
            groups[row['version']].append(row)
    with ExitStack() as stack:
        h=stack.enter_context(h5py.File(root/'expression.h5','r'))
        support=stack.enter_context(h5py.File(root/'donor_support.h5','r')) if info else None
        for key,rows in groups.items():
            m=h[key]
            if m.attrs['catalog_id']!=rows[0]['catalog_id']:
                raise ValueError('Group metadata mismatch')
            columns=defaultdict(list)
            identifiers=m['feature_id'].asstr()[:]
            symbols=m['feature_name'].asstr()[:]
            for i,(id_,name) in enumerate(zip(identifiers,symbols)):
                if id_ in targets:columns[id_].append(i)
                if name in targets and name!=id_:columns[name].append(i)
            for term in terms:
                if term not in columns:
                    for row in rows:
                        yield dict(row,query=term,status='not_in_matrix')
                    continue
                for j in columns[term]:
                    a,b,c=(m[k][:,j]for k in ('sum_counts','detected_rows','detected_donor_labels'))
                    have=any(r['support_status']=='available'for r in rows)
                    if have:
                        sm=support[key]
                        if sm.attrs['source_sha256']!=m.attrs['source_sha256']:
                            raise ValueError('Donor data are from a different source version')
                        sc,sd,av=(sm[k][:,j] for k in ['detected_rows','detected_donor_labels','mean_donor_detection'])
                    for row in rows:
                        i=int(row['row'])
                        extra={}
                        if row['support_status']=='available':
                            ix=int(info[key,row['row']]['support_row'])
                            if int(sm['parent_row'][ix])!=i:
                                raise ValueError('Donor row mismatch')
                            extra=dict(eligible_detected_rows=int(sc[ix]),eligible_detected_donor_labels=int(sd[ix]),
                                       eligible_pooled_fraction=round(int(sc[ix])/int(row['eligible_observations']),9),
                                       mean_donor_detection=round(float(av[ix]),9))
                        n=int(row['observations'])
                        nd=int(row['donor_labels'])
                        yield dict(row,query=term,status='counts_present' if a[i] else 'no_counts_in_group',
                                   feature_id=identifiers[j],feature_name=symbols[j],
                                   gene_sum_counts=int(a[i]),detected_rows=int(b[i]),detected_donor_labels=int(c[i]),
                                   row_fraction=round(int(b[i])/n,9),
                                   donor_label_fraction=round(int(c[i])/nd,9) if nd else '',**extra)

def search(terms, root=ROOT, include_reference=False, **filters):
    """Keep panels distinct. The overlapping stratified summaries are opt-in only."""
    roots = [(root.name if root.name in {"reference","stratified"} else "main", root)]
    if include_reference:
        if root.name in {"reference","stratified"}:
            raise ValueError("--all requires the main measurements directory")
        roots.append(("reference",root/"reference"))
    versions = set()
    for resolution, panel in roots:
        with (panel/"qc.tsv").open(encoding="utf-8",newline="") as src:
            ids={r["version"] for r in csv.DictReader(src,delimiter="\t")}
        if ids & versions:
            raise ValueError("Overlapping versions in main and reference")
        versions.update(ids)
        if filters.get("version") and filters["version"] not in ids:
            continue
        for record in gen(terms, panel, **filters):
            yield dict(resolution=resolution,**record)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('terms',nargs='+',help='Exact, case-sensitive gene symbols or IDs. Multiple matches stay separate.')
    p.add_argument('--root',type=Path,default=ROOT)
    p.add_argument('--all',dest='include_reference',action='store_true',
                   help='Search both main and reference. Excludes the overlapping stratified view.')
    p.add_argument('--catalog',default='',help='Exact inventory ID')
    p.add_argument('--version',default='',help='Exact CELLxGENE version ID')
    for name in ['tissue','disease','annotation']:
        p.add_argument('--'+name,default='',help='Case-insensitive substring')
    p.add_argument('--unit',choices=['cell','nucleus','spot'],default='')
    p.add_argument('--min-donors',type=int,default=0,help='Minimum distinct nonmissing donor labels in a group')
    p.add_argument('--stratum',action='append',help='Exact field=value pair in stratum. Repeat to require each pair.')
    p.add_argument('--assay',default='',help='Exact assay label. Excludes groups pooled across assays.')
    p.add_argument('--tissue-type',default='',help='Exact source type such as tissue or organoid.')
    p.add_argument('--require-support',action='store_true',help='At least three donor labels with ten or more observations each.')
    p.add_argument('--min-observations',type=int,default=0)
    args=p.parse_args()
    if args.min_donors<0 or args.min_observations<0:p.error('Minimum values must be nonnegative')
    w=csv.DictWriter(sys.stdout,delimiter='\t',fieldnames=FIELDS,lineterminator='\n')
    w.writeheader()
    n=0
    try:
        for rec in search(**vars(args)):
            w.writerow(rec)
            n+=1
    except (ValueError,FileNotFoundError) as e:
        p.error(str(e))
    if not n:p.error('No groups match the selected filters')

if __name__=='__main__':
    try:main()
    except BrokenPipeError:pass
