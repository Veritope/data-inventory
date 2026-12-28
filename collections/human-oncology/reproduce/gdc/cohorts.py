"""Build aggregate coverage and ephemeral case/sample links for the GDC review."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import io
import json
import math
import re
import hashlib

PROJECTS = ('TCGA-COAD','TCGA-READ','CPTAC-2','HCMI-CMDC','PECGS-COPECC','EXCEPTIONAL_RESPONDERS-ER')
SITES = {'Colon','Rectum','Rectosigmoid junction'}
PORTAL = ('coadread_tcga_pub','coad_cptac_2019','coadread_tcga_pan_can_atlas_2018')
SCREEN = ('colorectal','lung')
DTYPES = {'Gene Expression Quantification':'rna','Protein Expression Quantification':'rppa'}
BASE = 'https://api.gdc.cancer.gov/'
STAMP = '46.0'


def read(p):
    with p.open(encoding='utf-8') as f:
        return json.load(f)


def read_table(p):
    with p.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def table(p,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        for row in rows:
            assert row.keys()==rows[0].keys()
            assert not any(re.search(r'[\t\n\r]',str(v)) for v in row.values())
            w.writerow(row)


def hits(root,screen,entity):
    offset=0
    seen=set()
    while True:
        d=read(root/f'{screen}-{entity}-{offset}.json')
        assert not d.get('warnings')
        data=d['data']
        assert data['pagination']['from']==offset and data['hits']
        for item in data['hits']:
            assert item['id']==item[entity[:-1]+'_id'] and item['id'] not in seen
            seen.add(item['id'])
            yield item
        offset+=len(data['hits'])
        if offset==data['pagination']['total']:
            break
        assert offset<data['pagination']['total']


def sample_index(cases):
    """Index only the entity types used by the expression assays."""
    index={}
    for cid,case in cases.items():
        for s in case.get('samples',[]):
            def add(obj,kind):
                key=obj[kind+'_id']
                assert key not in index
                index[key]=(cid,s,kind)
            for part in s.get('portions',[]):
                add(part,'portion')
                for mat in part.get('analytes',[]):
                    for ali in mat.get('aliquots',[]):
                        add(ali,'aliquot')
    return index


def annotation(root,files,cases):
    msi={}
    patient_ids={}
    score=defaultdict(dict)
    bcr={}
    for name in PORTAL:
        annot=read(root/name/'s.json')
        sample_list=read(root/name/'all.json')
        samples={r['sampleId']:r['patientId'] for r in annot}
        assert set(samples)==set(sample_list) and len(samples)==len(set(samples.values()))
        for r in annot:
            assert r['studyId']==name and samples[r['sampleId']]==r['patientId']
            key=r['patientId']
            field=r['clinicalAttributeId']
            if field=='MSI_STATUS':
                assert key not in msi and name in PORTAL[:2]
                msi[key]=r['value']
            if field in ('MSI_SENSOR_SCORE','MSI_SCORE_MANTIS'):
                assert name==PORTAL[2] and field not in score[key] and math.isfinite(float(r['value']))
                score[key][field]=float(r['value'])
    for pid in PROJECTS:
        data=read(root/('map-'+pid+'.json'))['data']
        assert len(data['hits'])==data['pagination']['total']
        keys={c['case_id'] for c in data['hits']}
        assert keys=={c for c,r in cases.items() if r['project']['project_id']==pid}
        for c in data['hits']:
            cid=c['case_id']
            assert cid not in patient_ids and c['primary_site']==cases[cid]['primary_site']
            patient_ids[cid]=c['submitter_id']
    assert len(patient_ids)==len(set(patient_ids.values()))
    for r,pid in files:
        if pid not in PROJECTS[:2] or r['data_type']!='Clinical Supplement' or r['data_format']!='BCR Biotab':
            continue
        b=(root/'biotab'/(r['file_id']+'.tsv')).read_bytes()
        assert hashlib.md5(b,usedforsecurity=False).hexdigest()==r['md5sum']
        reader=csv.DictReader(io.StringIO(b.decode('utf-8')),delimiter='\t')
        if 'microsatellite_instability' not in reader.fieldnames:
            continue
        for row in list(reader)[2:]:
            key=row['bcr_patient_barcode']
            assert key not in bcr and patient_ids[row['bcr_patient_uuid'].lower()]==key
            bcr[key]=row['microsatellite_instability']
    assert len(msi)==381 and len(bcr)==630
    info={}
    for cid,key in patient_ids.items():
        info[cid]=(msi.get(key,'absent'),bcr.get(key,'absent'),
                   'MSI_SCORE_MANTIS' in score[key],'MSI_SENSOR_SCORE' in score[key])
    return info


def collect(root):
    data={}
    summary=[]
    counts=[]
    types=[]
    for screen in SCREEN:
        cases={r['case_id']:r for r in hits(root,screen,'cases')}
        index=sample_index(cases)
        by_project=defaultdict(set)
        for cid,r in cases.items():
            by_project[r['project']['project_id']].add(cid)
        files=[]
        groups=defaultdict(list)
        patient=defaultdict(lambda:defaultdict(set))
        source=defaultdict(set)
        for r in hits(root,screen,'files'):
            assert r['access']=='open' and r['state']=='released'
            cids={c['case_id'] for c in r['cases']} & cases.keys()
            pids={cases[c]['project']['project_id'] for c in cids}
            assert len(pids)==1
            pid=next(iter(pids))
            files.append((r,pid))
            groups[pid,r['data_type'],r['data_format']].append(r)
            source[pid].update(cids)
            assay=DTYPES.get(r['data_type'])
            if not assay:
                continue
            assert r['file_id'] not in data and len(cids)==1
            cid=next(iter(cids))
            sample={}
            for ent in r['associated_entities']:
                owner,s,kind=index[ent['entity_id']]
                assert owner==cid==ent['case_id'] and kind==ent['entity_type']
                sample[s['sample_id']]=s
            assert len(sample)==1 and r['data_format']=='TSV'
            sid,s=next(iter(sample.items()))
            role=s.get('sample_type','unspecified')
            if assay=='rna':
                assert r['analysis']['workflow_type']=='STAR - Counts' and r['experimental_strategy']=='RNA-Seq'
            else:
                assert r['experimental_strategy']=='Reverse Phase Protein Array'
            patient[cid][assay].add(sid)
            if assay=='rna':
                patient[cid][role].add(sid)
            if role=='Primary Tumor':
                patient[cid]['primary_'+assay].add(sid)
            data[r['file_id']]=dict(screen=screen,project=pid,assay=assay,role=role,case=cid,sample=sid,
                                    site=cases[cid]['primary_site'],size=r['file_size'],md5=r['md5sum'],
                                    descriptor=s.get('tumor_descriptor',''),tissue=s.get('tissue_type',''))
        if screen=='colorectal':
            clinical=annotation(root,files,cases)
            for fid,d in data.items():
                d['msi']=clinical.get(d['case'],('absent',))[0]
        for (pid,dt,fmt),rs in sorted(groups.items()):
            types.append(dict(screen=screen,project=pid,data_type=dt,data_format=fmt,files=len(rs),
                              bytes=sum(r['file_size'] for r in rs)))
        for pid,keys in sorted(by_project.items()):
            rs=[r for r,p in files if p==pid]
            ps=[patient[k] for k in keys]
            dim={}
            for a in ['rna','rppa']:
                dim[a+'_files']=sum(DTYPES.get(r['data_type'])==a for r in rs)
                dim[a+'_samples']=sum(len(p[a]) for p in ps)
                dim[a+'_cases']=sum(bool(p[a]) for p in ps)
            summary.append(dict(screen=screen,project=pid,cases=len(keys),cases_with_open_files=len(source[pid]),
                colorectal_site_cases=sum(cases[k]['primary_site'] in SITES for k in keys),
                open_files=len(rs),bytes=sum(r['file_size'] for r in rs),**dim,
                shared_samples=sum(len(p['rna'] & p['rppa']) for p in ps),
                same_sample_cases=sum(bool(p['rna'] & p['rppa']) for p in ps),
                primary_normal_cases=sum(bool(p['Primary Tumor'] and p['Solid Tissue Normal']) for p in ps),
                tumor_model_cases=sum(bool((p['Primary Tumor'] or p['Metastatic']) and p['Next Generation Cancer Model']) for p in ps)))
            if screen!='colorectal' or pid not in PROJECTS[:3]:
                continue
            strat=defaultdict(list)
            for cid in keys:
                status='colorectal' if cases[cid]['primary_site'] in SITES else 'other_or_unknown'
                strat[status,clinical[cid][0]].append(cid)
            for (site,label),ids in sorted(strat.items()):
                cs=[clinical[k] for k in ids]
                ss=[patient[k] for k in ids]
                counts.append(dict(project=pid,site_scope=site,msi_source=PORTAL[1 if pid=='CPTAC-2' else 0],
                    msi_status=label,cases=len(ids),primary_rna_cases=sum(bool(p['primary_rna']) for p in ss),
                    primary_rppa_cases=sum(bool(p['primary_rppa']) for p in ss),
                    same_primary_sample_cases=sum(bool(p['primary_rna'] & p['primary_rppa']) for p in ss),
                    primary_normal_cases=sum(bool(p['Primary Tumor'] and p['Solid Tissue Normal']) for p in ss),
                    bcr_no=sum(x[1]=='NO' for x in cs),bcr_yes=sum(x[1]=='YES' for x in cs),
                    bcr_unknown=sum(x[1]=='[Unknown]' for x in cs),bcr_unavailable=sum(x[1]=='[Not Available]' for x in cs),
                    bcr_absent=sum(x[1]=='absent' for x in cs),mantis_cases=sum(x[2] for x in cs),
                    msisensor_cases=sum(x[3] for x in cs),both_score_cases=sum(x[2] and x[3] for x in cs)))
    assert len(data)==len(set(r['md5'] for r in data.values()))==1726
    return data,summary,counts,types


def aggregate_metadata(root,out):
    data,projects,msi,types=collect(root)
    table(out/'gdc-projects.tsv',projects)
    table(out/'gdc-msi.tsv',msi)
    table(out/'gdc-types.tsv',types)
    return data
