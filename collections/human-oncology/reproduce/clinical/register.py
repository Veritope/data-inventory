"""Reproduce the two registry text screens. Stop on snapshot changes.

Run on the pinned response cache, or use --fetch to request missing pages.
Output is a list of text matches. Verify diagnosis and eligibility separately.
"""
import csv
import gzip
import io
from collections import defaultdict
from pathlib import Path
import re
import json
import hashlib
import argparse
import unicodedata
from urllib.parse import urlencode
from acquire import download

HERE=Path(__file__).resolve().parent
BASE='https://clinicaltrials.gov/api/v2/studies'


def read(p):
    return json.loads(p.read_bytes())


def retrieve(path,uri,expected,fetch):
    if not path.exists() and fetch:
        b=download(dict(url=uri,bytes=expected['bytes'],sha256=expected['sha256']))
        path.parent.mkdir(exist_ok=True,parents=True)
        with path.open('xb') as f:
            f.write(b)
    b=path.read_bytes()
    if len(b)!=int(expected['bytes']) or hashlib.sha256(b).hexdigest()!=expected['sha256']:
        raise ValueError('Registry source changed at '+str(path))
    return json.loads(b)


def norm(s):
    s=unicodedata.normalize('NFKC',s).casefold()
    s=re.sub('[-‐‑‒–—−_]',' ',s)
    return re.sub(r'\s+',' ',s)
ns=re.compile(r'\b(?:non\s*(?:small\s*cell|sclc|oat\s*cell)|nsclc|nsclca|n\s*sclc|non\s*scc)\b',re.I)
lung=re.compile(r'\b(?:sclc|small\s*cell (?:carcinoma |cancer |neuroendocrine carcinoma )?(?:(?:of |in |of the |in the )?(?:lung|bronchus)|pulmonary)|lung (?:carcinoma[ ,]+|cancer[ ,]+)?small\s*cell|pulmonary small\s*cell|oat cell lung)\b')
crc=re.compile(r'\b(?:m?crc|colorectal|colorectum|rectosigmoid|colon|colonic|rectal|rectum|large bowel|rectosigmoid)\b')


def classify(d):
    p=d['protocolSection']
    h=p['identificationModule']
    s=norm(' '.join(p['conditionsModule'].get('conditions',[])+[h['briefTitle'],h.get('officialTitle','')]))
    s=re.sub(r'\bnon\s*small\s*cell\b|\bnon\s*sclc\b|\bnon\s*smallcell\b|\bnon[ /]+(?:squamous )?small cell\b',' ',s)
    l=bool(lung.search(ns.sub(' ',s)))
    c=bool(crc.search(s))and bool(re.search(r'\b(?:m?crc|cancer|carcinoma|carcinomas|adenocarcinomas?|neoplasm\w*|malignant|metastatic|tumou?rs?|oncology|malignanc\w*)\b',s))
    m=bool(re.search(r'\b(?:pmmr|mss|mmr\s*p|microsatellite\s*stable|microsatellite stability|mismatch repair proficient|proficient mismatch repair|proficient mmr)\b',s))
    ms=bool(re.search(r'\b(?:dmmr|mmr\s*d|msi\s*h|microsatellite instability|mismatch repair deficien\w*|deficient mismatch repair)\b',s))
    if not (l or c):
        return 'outside', ''
    if re.search(r'\b(?:infectious|infection|viral|virus\w*|oncolytic|vaccinia|adenovirus\w*|retrovirus\w*|sars|covid|bacteri\w*|hiv|hepatitis|rotavirus|salmonella|listeri\w*|microbiome|bacillus|clostrid\w*|toxoplasma|mycobacteri\w*)\b',s):
        return 'outside', ''
    group='mixed_mention'if c and l else 'sclc_mention'if l else 'colorectal_mention'
    state='mixed_mmr' if c and m and ms else 'mss_pmmr' if c and m else 'msi_dmmr' if c and ms else 'unspecified'
    return group,state




def screen(folder,manifest,kind,fetch):
    assert manifest['endpoint']==BASE
    seen={}
    queries=defaultdict(set)
    for group in manifest['queries']:
        term=group['key']
        assert term in ('sclc','crc')
        request=group['query'].copy()
        assert request['filter.advanced']=='AREA[StudyType]'+kind
        total=0
        for i,page in enumerate(group['pages']):
            assert page['page']==i and page['status']==200
            uri=BASE+'?'+urlencode(request)
            data=retrieve(folder/term/(f'{i:03}.json'),uri,page,fetch)
            assert page['count']==len(data['studies'])
            assert (i or 'totalCount' in data) and data.get('totalCount',group['unique'])==group['unique']
            total+=page['count']
            for entry in data['studies']:
                p=entry['protocolSection']
                nct=p['identificationModule']['nctId']
                assert re.fullmatch('NCT[0-9]{8}',nct)
                assert p['designModule']['studyType']==kind
                assert term not in queries[nct] and seen.get(nct,entry)==entry
                seen[nct]=entry
                queries[nct].add(term)
            assert bool(data.get('nextPageToken'))==(i<len(group['pages'])-1)
            if data.get('nextPageToken'):
                request['pageToken']=data['nextPageToken']
        assert total==group['unique']
    assert len(seen)==manifest['unique_union']
    selected=[]
    for key,t in sorted(seen.items()):
        scope,mmr=classify(t)
        if scope=='outside':
            continue
        p=t['protocolSection']
        h=p['identificationModule']
        s=p['statusModule']
        m=p['designModule']
        e=m.get('enrollmentInfo',{})
        design=m.get('designInfo',{})
        def when(field):
            return s.get(field+'Struct',{}).get('date')
        row=dict(nct=key,source_queries=','.join(sorted(queries[key])),scope=scope,mmr_mention=mmr,
            brief_title=h['briefTitle'],conditions=' | '.join(p['conditionsModule']['conditions']),
            sponsor=p['sponsorCollaboratorsModule']['leadSponsor']['name'],status=s['overallStatus'],
            phase=','.join(m.get('phases',[])),allocation=design.get('allocation'),
            enrollment=e.get('count'),enrollment_type=e.get('type'),started=when('startDate'),
            primary_completion=when('primaryCompletionDate'),completion=when('completionDate'),
            first_posted=when('studyFirstPostDate'),last_updated=when('lastUpdatePostDate'),
            has_results=int(t['hasResults']),results_first_posted=when('resultsFirstPostDate'),
            why_stopped=s.get('whyStopped'),url='https://clinicaltrials.gov/study/'+key)
        if kind=='OBSERVATIONAL':
            row.update(observational_model=design.get('observationalModel'),
              time_perspective=design.get('timePerspective'),
              patient_registry=int(m['patientRegistry']) if m.get('patientRegistry') is not None else None,
              target_duration=m.get('targetDuration'),retention=m.get('bioSpec',{}).get('retention'),
              sampling_method=p.get('eligibilityModule',{}).get('samplingMethod'))
        selected.append({k:re.sub(r'\s+',' ',v).strip() if isinstance(v,str) else v for k,v in row.items()})
    assert len(selected)==manifest['selected_'+kind.lower()]
    assert sum(r['has_results'] for r in selected)==manifest['selected_'+kind.lower()+'_with_results']
    return selected


def export(path,rows):
    with path.open('xb')as f,gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0,compresslevel=5) as z,io.TextIOWrapper(z,encoding='utf-8',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(path.name,len(rows),hashlib.sha256(path.read_bytes()).hexdigest())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--fetch',action='store_true')
    args=parser.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    matches=set()
    results=set()
    for name,kind,part in [('registry','INTERVENTIONAL','trial'),('observation','OBSERVATIONAL','observation')]:
        manifest=read(HERE/(name+'_queries.json'))
        rows=screen(args.cache/name,manifest,kind,args.fetch)
        assert not matches.intersection(r['nct'] for r in rows)
        matches.update(r['nct'] for r in rows)
        results.update(r['nct']for r in rows if r['has_results'])
        export(args.output/(part+'_register.tsv.gz'),rows)
    assert results=={r['nct'] for r in read(HERE/'manifest.json')['studies']}
    print('Unique studies',len(matches),'with results',len(results))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
