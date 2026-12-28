"""Validate selected publication workbooks in an authorized private directory.

No acquisition or export of individual rows. See workbook-inputs.tsv for the
expected filenames, checksums and primary article identifiers.
"""
from collections import Counter
from pathlib import Path
import csv
import hashlib
import json
import math
import argparse
import openpyxl

HERE=Path(__file__).resolve().parent
REVIEW=HERE.parents[1] if (HERE.parents[1]/'workbook-inputs.tsv').is_file() else HERE.parent/'catalog'/'review'


def load(root,review):
    by_key={}
    with (review/'workbook-inputs.tsv').open(encoding='utf-8',newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            key=r['check_key']
            p=(root/r['cache_file']).resolve()
            assert p.is_relative_to(root.resolve()) and key not in by_key
            with p.open('rb') as h:
                assert hashlib.file_digest(h,'sha256').hexdigest()==r['sha256']
            by_key[key]=(p,r['catalog_id'])
    return by_key


def validate(root,review):
    inputs=load(root,review)
    records=[]
    def book(k):
        return openpyxl.load_workbook(inputs[k][0],read_only=True,data_only=True,keep_links=False)
    def report(k,unit,subset,metric,a,b):
        assert type(a)==type(b)==int and 0<=a<=b
        records.append(dict(catalog_id=inputs[k][1],unit=unit,subset=subset,measure=metric,
                            matched=a,denominator=b))

    w=book('plasma')
    sheets=w.worksheets
    samples=list(sheets[1].values)[2:]
    patients={r[1] for r in list(sheets[2].values)[2:]}
    biopsy=list(sheets[3].values)[2:]
    times=list(sheets[4].values)[2:]
    labels={r[0]:r[1] for r in list(sheets[6].values)[2:]}
    reads={r[0] for r in list(sheets[7].values)[2:]}
    assert len(labels)==len(reads)==441 and labels.keys()==reads
    assert len({r[1] for r in samples})==len(samples)==285
    assert patients=={r[2] for r in samples} and len(patients)==139
    for k,n in sorted(Counter(labels.values()).items()):
        report('plasma','sample','all','label '+k,n,len(labels))
    assert {r[1] for r in samples}=={k for k,v in labels.items() if v in {'SCLC','NEC'}}
    assert {r[3] for r in samples}=={'train','validation'}
    for disease in ('SCLC','NEC','combined'):
        section=[r for r in samples if disease=='combined' or labels[r[1]]==disease]
        a={r[2] for r in section if r[3]=='train'}
        b={r[2] for r in section if r[3]=='validation'}
        for name,target in [('train',a),('validation',b),('both partitions',a & b)]:
            report('plasma','patient label',disease,name,len(target),len(a|b))
        v=[r for r in section if r[3]=='validation']
        report('plasma','validation sample',disease,'patient also in training',sum(r[2] in a for r in v),len(v))
    q={r[1] for r in biopsy}
    report('plasma','biopsy patient label','biopsy','patient sheet match',len(q&patients),len(q))
    assert {r[1] for r in times}<={r[1] for r in samples}
    for name,n in sorted(Counter(r[2] for r in times).items()):
        report('plasma','sample','time matching',name,n,len(times))
    w.close()

    w=book('dfci')
    clinical={str(r[0]):r[8] for r in list(w['Table S1'].values)[5:]}
    profiles=[r for r in list(w['Table S2'].values)[4:] if any(v is not None for v in r)]
    tumor={r[0].split('-')[0]:str(r[1]) for r in profiles if r[2]=='Tumor'}
    normal={r[0].split('-')[0]:str(r[1]) for r in profiles if r[2]=='Normal'}
    assert tumor==normal and set(tumor.values())==set(clinical) and len(tumor)==len(clinical)==619
    assert len(profiles)==len({r[0] for r in profiles})==1238
    assert all(k=='T'+v for k,v in tumor.items())
    portal=json.loads(inputs['portal'][0].read_bytes())
    portal_id='coadread_dfci_2016'
    assert all(r['studyId']==portal_id and r['sampleId']==r['patientId'] for r in portal)
    keys={portal_id+'_'+k:k for k in clinical}
    assert keys.keys()=={r['patientId'] for r in portal}
    status={keys[r['patientId']]:r['value'] for r in portal if r['clinicalAttributeId']=='MSI_STATUS'}
    assert all(status.get(k,'NA')==v for k,v in clinical.items())
    for name,n in sorted(Counter(clinical.values()).items()):
        report('dfci','individual','paired exomes','MSI '+name,n,len(clinical))
    counts=Counter()
    mutations=Counter()
    for rec in w['Table S3'].iter_rows(min_row=5,values_only=True):
        counts[rec[9]]+=1
        mutations[rec[5]]+=1
    report('dfci','case barcode','mutation table','shared by both specimen types',len(counts.keys()&tumor.keys()&normal.keys()),len(counts))
    assert counts.keys()==tumor.keys() and sum(counts.values())==331423
    for kind,n in sorted(mutations.items()):
        report('dfci','mutation row','Table S3',kind,n,sum(counts.values()))
    w.close()

    w=book('velo')
    baseline={r[0]:r[1:] for r in list(w['eTable4'].values)[1:]}
    follow={r[0]:r[1:] for r in list(w['eTable5'].values)[1:]}
    assert len(baseline)==46 and len(follow)==24 and follow.keys()<=baseline.keys()
    report('velo','patient label','baseline','paired progression',len(follow),len(baseline))
    for col,name in enumerate(('arm','baseline text')):
        report('velo','patient label','paired progression',name+' agrees',sum(v[col]==baseline[k][col] for k,v in follow.items()),len(follow))
    w.close()

    w=book('mss')
    panel=[r for r in list(w['Biomarkers'].values)[2:] if r[1] is not None and r[2]]
    assert len(panel)==len({r[0] for r in panel})==101
    assert all((type(r[6]) in (float,int) and math.isfinite(r[6]))==(r[9]=='Yes') for r in panel)
    for group in ['all']+sorted({r[2] for r in panel}):
        sub=[r for r in panel if group=='all' or r[2]==group]
        report('mss','patient label',group,'RNA inclusion marked Yes',sum(r[9]=='Yes' for r in sub),len(sub))
        report('mss','patient label',group,'CR PR SD or PD',sum(r[3] in {'CR','PR','SD','PD'} for r in sub),len(sub))
    w.close()

    for key in ('permad1','permad2'):
        w=book(key)
        rows=list(w.worksheets[0].values)
        assert len(rows[0])==107 and len(set(rows[0][5:]))==102
        data=[r for r in rows[1:] if r[0] is not None]
        assert {r[0] for r in data}==set(range(1,len(data)+1))
        readings=[x for r in data for x in r[5:]]
        report(key,'analyte cell',key,'numeric',sum(type(x) in (float,int) for x in readings),len(readings))
        report(key,'analyte cell',key,'text with inequality',sum(isinstance(x,str) and x.strip().startswith(('<','>')) for x in readings),len(readings))
        w.close()
    return records


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--review',type=Path,default=REVIEW)
    args=p.parse_args()
    rows=validate(args.cache,args.review)
    with args.output.open('x',encoding='utf-8',newline='') as f:
        wr=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)
    print('Wrote',len(rows),'aggregate checks')
