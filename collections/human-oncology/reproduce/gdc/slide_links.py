"""Compare open colorectal slide and assay coverage without releasing case-level joins.

The default mode is offline. With --fetch, get only the pinned metadata and
legacy slide annotations before processing. Header checks run separately.
"""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import csv
import hashlib
import math
from pathlib import Path
from statistics import mean,median

from acquire import MANIFEST,safe,verify,request
from cohorts import SITES,DTYPES,read,read_table,hits,annotation,table
from image_headers import PROJECTS,records

FIELDS=('percent_tumor_cells','percent_tumor_nuclei','percent_necrosis',
        'percent_normal_cells','percent_stromal_cells','percent_lymphocyte_infiltration')


def meta(root,manifest,fetch):
    source=read_table(manifest/'slide-inputs.tsv')
    assert len(source)==10
    for r in read_table(manifest/'gdc-inputs.tsv')+source:
        f=safe(root,r['object_name'])
        if not f.exists() and fetch:
            b=request(r['url'],int(r['bytes']))
            verify(b,r)
            with f.open('xb') as out:
                out.write(b)
        b=f.read_bytes()
        verify(b,r)
        if r.get('provider_md5'):
            assert hashlib.md5(b,usedforsecurity=False).hexdigest()==r['provider_md5']
    return source


def section_index(root,cases):
    current={}
    paths=defaultdict(set)
    for pr in PROJECTS:
        obj=read(root/'slide'/('slides-'+pr+'.json'))
        assert not obj.get('warnings')
        q=obj['data']
        assert q['pagination']['total']==len(q['hits'])
        seen=set()
        for case in q['hits']:
            cid=case['case_id']
            assert case['project']['project_id']==pr==cases[cid]['project']['project_id']
            assert cid not in seen and cases[cid]['primary_site']==case['primary_site']
            seen.add(cid)
            for s in case.get('samples',[]):
                for p in s.get('portions',[]):
                    for t in p.get('slides',[]):
                        key=t['slide_id']
                        rec=(cid,s['sample_id'],s.get('sample_type','unspecified'),t)
                        if key in current:
                            assert current[key]==rec
                        current[key]=rec
                        for field in FIELDS:
                            if t.get(field) is not None:
                                assert math.isfinite(t[field]) and 0<=t[field]<=100
                        paths[key].add(p['portion_id'])
        assert seen=={k for k,v in cases.items() if v['project']['project_id']==pr}
    original=defaultdict(set)
    for cid,c in cases.items():
        if c['project']['project_id'] not in PROJECTS:
            continue
        for s in c.get('samples',[]):
            for p in s.get('portions',[]):
                for t in p.get('slides',[]):
                    key=t['slide_id']
                    assert current[key][:3]==(cid,s['sample_id'],s.get('sample_type','unspecified'))
                    original[key].add(p['portion_id'])
    assert original==paths
    return current,paths


def legacy(root,manifest,current,paths,images):
    out=[]
    for item in manifest:
        if item['kind'] not in ('bcr_slide_uuid','ffpe_slide_uuid'):
            continue
        p=root/item['object_name']
        with p.open(encoding='utf-8',newline='') as f:
            reader=csv.DictReader(f,delimiter='\t')
            rows=list(reader)[2:]
        key=item['kind']
        grouped=defaultdict(list)
        for row in rows:
            grouped[row[key].lower()].append(row)
        matches=set(grouped)&set(current)
        counts=Counter()
        for sid in matches:
            cid,_,_,slide=current[sid]
            orig=grouped[sid]
            assert {r['bcr_patient_uuid'].lower() for r in orig}=={cid}
            if key=='bcr_slide_uuid':
                sections={r['section_location'] for r in orig}
                counts['both']+=len(sections)>1
                counts['mismatch']+=slide['section_location'] not in sections
                if len(paths[sid])==1:
                    assert sections=={slide['section_location']}
                for field in FIELDS:
                    values={None if r[field]=='[Not Available]' else float(r[field]) for r in orig}
                    assert values=={slide.get(field)}
                    counts['available']+=slide.get(field) is not None
                    counts['agreed']+=1
        out.append(dict(project=item['project'],legacy_key=key,original_rows=len(rows),distinct_keys=len(grouped),
                 repeated_keys=sum(len(r)>1 for r in grouped.values()),matched_slides=len(matches),
                 matches_with_images=len(matches&images),multiple_portions=sum(len(paths[k])>1 for k in matches),
                 both_section_labels=counts['both'],discordant_section_labels=counts['mismatch'],
                 checked_field_values=counts['agreed'],numeric_field_values=counts['available']))
    return sorted(out,key=lambda t:(t['project'],t['legacy_key']))


def link(root):
    cases={r['case_id']:r for r in hits(root,'colorectal','cases')}
    current,paths=section_index(root,cases)
    entities={}
    for cid,c in cases.items():
        if c['project']['project_id'] not in PROJECTS:
            continue
        for s in c.get('samples',[]):
            for p in s.get('portions',[]):
                item=(cid,s['sample_id'],p['portion_id'],s.get('sample_type','unspecified'))
                for aid in [p['portion_id']]+[x['aliquot_id'] for a in p.get('analytes',[]) for x in a.get('aliquots',[])]:
                    assert aid not in entities
                    entities[aid]=item
    sources=records(root)
    by_assay=defaultdict(set)
    files=[]
    images={}
    for r in hits(root,'colorectal','files'):
        keys={z['case_id'] for z in r['cases']} & cases.keys()
        projs={cases[k]['project']['project_id'] for k in keys}
        assert len(projs)==1
        project=next(iter(projs))
        files.append((r,project))
        if project not in PROJECTS or r['data_type'] not in (set(DTYPES)|{'Slide Image'}):
            continue
        assert len(keys)==len(r['associated_entities'])==1 and r['access']=='open' and r['state']=='released'
        ent=r['associated_entities'][0]
        ident=ent['entity_id']
        cid=next(iter(keys))
        assert ent['case_id']==cid
        if r['data_type']=='Slide Image':
            assert ent['entity_type']=='slide' and current[ident][0]==cid and ident not in images
            pid,ref=sources[r['file_id']]
            assert pid==project and all(r[k]==ref[k] for k in ref)
            images[ident]=r
        else:
            x=entities[ident]
            assert cid==x[0]
            by_assay[DTYPES[r['data_type']]].add(x)
    assert len(images)==len(sources)==len({r['md5sum'] for r in images.values()})
    status=annotation(root,files,cases)
    return cases,current,paths,images,by_assay,status


def coverage(cases,current,paths,images,by_assay,status):
    groups=defaultdict(list)
    for slide,r in images.items():
        cid,sample,role,fields=current[slide]
        pr=cases[cid]['project']['project_id']
        k=(pr,r['experimental_strategy'],role)
        groups[k+('project','all')].append(slide)
        if role=='Primary Tumor' and cases[cid]['primary_site'] in SITES:
            groups[k+('colorectal','all')].append(slide)
            if pr!='HCMI-CMDC':
                groups[k+('colorectal',status[cid][0])].append(slide)
    out=[]
    for (pr,strategy,role,scope,msi),slides in sorted(groups.items()):
        case={};samp={};part={}
        for a in ('rna','rppa'):
            applicable=[t for t in by_assay[a] if t[3]==role]
            case[a]={t[0] for t in applicable}
            samp[a]={t[1] for t in applicable}
            part[a]={t[2] for t in applicable}
        saved=defaultdict(set)
        for key in slides:
            cid,sid,_,_=current[key]
            saved['case'].add(cid)
            saved['sample'].add(sid)
            for a in ('rna','rppa'):
                if cid in case[a]:
                    saved[a+'_case'].add(cid)
                if sid in samp[a]:
                    saved[a+'_sample'].add(cid)
                if paths[key]&part[a]:
                    saved[a+'_portion'].add(cid)
                    if len(paths[key])==1:
                        saved[a+'_unique'].add(cid)
            if sid in samp['rna']&samp['rppa']:
                saved['triple'].add(cid)
                if len(paths[key])==1 and paths[key]&part['rna']:
                    saved['triple_unique'].add(cid)
        out.append(dict(project=pr,strategy=strategy,sample_type=role,site_scope=scope,msi_status=msi,
                   images=len(slides),multiple_portions=sum(len(paths[k])>1 for k in slides),
                   samples=len(saved['sample']),cases=len(saved['case']),
                   **{(key.replace('_case','_same') if key.endswith('_case') else key)+'_cases':len(saved[key]) for key in
                      ('rna_case','rna_sample','rna_portion','rna_unique','rppa_case','rppa_sample','rppa_portion','rppa_unique','triple','triple_unique')}))
    return out


def variation(cases,current,paths,images,assays,status):
    # A slide with multiple portion links cannot by itself establish a section pair.
    by_portion=defaultdict(lambda:defaultdict(list))
    for k,r in images.items():
        cid,sid,role,z=current[k]
        if (r['experimental_strategy']!='Tissue Slide' or role!='Primary Tumor' or
                len(paths[k])!=1 or cases[cid]['primary_site'] not in SITES):
            continue
        portion=next(iter(paths[k]))
        by_portion[cid,portion][z['section_location']].append(z)
    rna={v[2] for v in assays['rna'] if v[3]=='Primary Tumor'}
    units=defaultdict(lambda:defaultdict(list))
    for (cid,part),sections in by_portion.items():
        if not (len(sections['TOP'])==len(sections['BOTTOM'])==1):
            continue
        pr=cases[cid]['project']['project_id']
        for metric in FIELDS:
            a=sections['TOP'][0].get(metric)
            b=sections['BOTTOM'][0].get(metric)
            if a is None or b is None:
                continue
            for label in ['all']+(['MSS'] if status[cid][0]=='MSS' else []):
                for sel in ['all']+(['rna_portion'] if part in rna else []):
                    units[pr,label,sel,metric][cid].append((a,b))
    out=[]
    for (project,msi,subset,metric),rows in sorted(units.items()):
        if len(rows)<10:
            continue
        ds=[mean([abs(a-b) for a,b in pairs]) for pairs in rows.values()]
        out.append(dict(project=project,msi_status=msi,subset=subset,field=metric,
                    cases=len(ds),paired_portions=sum(map(len,rows.values())),
                    median_abs_pp=round(median(ds),6),mean_abs_pp=round(mean(ds),6),
                    cases_ge_10pp=sum(d>=10 for d in ds),cases_ge_20pp=sum(d>=20 for d in ds)))
    return out


def main():
    if not __debug__:
        raise ValueError('Enable assertions')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('cache',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--manifest',type=Path,default=MANIFEST)
    ap.add_argument('--fetch',action='store_true')
    args=ap.parse_args()
    sources=meta(args.cache,args.manifest,args.fetch)
    data=link(args.cache)
    out=args.output
    out.mkdir(exist_ok=True,parents=True)
    for name,rows in [('slide-coverage',coverage(*data)),('slide-variation',variation(*data)),
                      ('slide-legacy',legacy(args.cache,sources,data[1],data[2],data[3].keys()))]:
        table(out/(name+'.tsv'),rows)
        print(name,len(rows))


if __name__=='__main__':
    main()
