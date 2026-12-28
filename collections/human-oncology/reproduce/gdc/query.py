"""Query one or more exact RNA symbols, full Ensembl IDs, AGIDs or RPPA target labels."""
import argparse
import csv
from pathlib import Path
import sys
import h5py
from cohorts import read_table

HERE=Path(__file__).resolve().parent
FIELDS=['query','status','feature_id','source_label','assay','project','msi_status','target_role',
        'reference_role','summary','cases','contributors','mean','q25','median','q75','positive','units']


def extract(root,terms,assay='rna',project=None,msi=None,paired=False,matched=False):
    if assay=='rna':
        features=read_table(root/'genes.tsv')
        fields=['gene_id','gene_name']
    else:
        features=read_table(root/'gdc-antibodies.tsv')
        fields=['agid','peptide_target']
    groups=[g for g in read_table(root/'gdc-groups.tsv') if g['assay']==assay
            and (not project or project==g['project']) and (not msi or msi==g['msi_status'])
            and (not paired or g['reference_role']) and (not matched or 'same sample' in g['target_role'])]
    with h5py.File(root/'summary.h5','r') as f:
        data=f[assay]
        for term in terms:
            found=[(i,r) for i,r in enumerate(features) if term in [r[k] for k in fields]]
            if not found:
                yield dict(query=term,status='feature_absent',assay=assay)
                continue
            if not groups:
                yield dict(query=term,status='no_eligible_group',assay=assay)
                continue
            for col,meta in found:
                nums={k:a[:,col] for k,a in data.items()}
                for group in groups:
                    row=int(group['row'])
                    n=int(nums['contributors'][row])
                    ok=n>=int(group['minimum_contributors'])
                    result=dict(query=term,status='reported' if ok else 'insufficient_support',
                                feature_id=meta[fields[0]],source_label=meta[fields[1]],
                                contributors=n,units='TPM' if assay=='rna' else 'protein_expression')
                    result.update({k:group[k] for k in FIELDS if k in group})
                    if ok:
                        for k in ('mean','q25','median','q75','positive'):
                            result[k]=nums[k][row].item()
                    yield result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('terms',nargs='+')
    p.add_argument('--root',type=Path,default=HERE)
    p.add_argument('--assay',choices=['rna','rppa'],default='rna')
    p.add_argument('--project')
    p.add_argument('--msi',choices=['MSS','MSI-H','MSI-L','all'])
    selector=p.add_mutually_exclusive_group()
    selector.add_argument('--paired',action='store_true',help='Show within-case differences only')
    selector.add_argument('--matched',action='store_true',help='Primary samples with both assays')
    args=p.parse_args()
    w=csv.DictWriter(sys.stdout,FIELDS,delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(extract(**vars(args)))
