"""Transform cached registry references into study and publication tables.

All counts are tied to the stated registry and bibliographic source snapshots.
Only reading and transforming data in the provided cache. No network requests.
"""
from collections import Counter,defaultdict
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET

NOTICE={'Erratum in':'ErratumIn','Erratum for':'ErratumFor','Retraction in':'RetractionIn',
        'Expression of concern in':'ExpressionOfConcernIn','Update in':'UpdateIn','Update of':'UpdateOf'}
INVERSE={'ErratumIn':'ErratumFor','RetractionIn':'RetractionOf','ExpressionOfConcernIn':'ExpressionOfConcernFor','UpdateIn':'UpdateOf'}
INVERSE.update({b:a for a,b in INVERSE.items()})
NCT=re.compile(r'(?<![A-Za-z0-9])NCT[\s:-]*([0-9]{8})(?![0-9])',re.I)


def read(p):
    return json.loads(p.read_text(encoding='utf-8'))


def norm(text):
    return re.sub(r'\s+',' ',text or '').strip()


def digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def wrote(root,key,data):
    out=root/('registry-'+key+'.tsv')
    assert len({tuple(row.values()) for row in data})==len(data)
    with out.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        for row in data:
            assert row.keys()==data[0].keys()
            assert not any(re.search(r'[\t\n\r]',str(v)) for v in row.values())
            w.writerow(row)


def ids_in(text):
    return {'NCT'+v for v in NCT.findall(text)}


def ncbi(root,origins=None):
    out={}
    for f in sorted((root/'notice').glob('links*.xml'))+[root/'confirm-efetch',root/'update-efetch']:
        for r in ET.parse(f).getroot():
            if r.tag not in {'PubmedArticle','PubmedBookArticle'}:
                raise ValueError('Unexpected PubMed record type in '+f.name)
            pmid=r.findtext('MedlineCitation/PMID') or r.findtext('BookDocument/PMID')
            assert pmid and pmid.isdigit()
            out[pmid]=r
            if origins is not None:
                origins[pmid]=f.relative_to(root).as_posix()
    return out


def fields(r):
    return [(x.get('RefType'),x.findtext('PMID') or '',norm(x.findtext('RefSource')))
            for x in r.findall('.//CommentsCorrections')]


def papers(root,pmids):
    db={}
    origins={}
    extra=ncbi(root,origins)
    for f in sorted((root/'core').glob('med-????')):
        result=read(f)
        recs=result['resultList']['result']
        assert result['hitCount']==len(recs)
        for r in recs:
            k=r['pmid']
            assert k==r['id'] and k not in db and r['source']=='MED'
            db[k]=dict(pmid=k,lookup='Europe PMC',lookup_file='core/'+f.name,
                       doi=norm(r.get('doi')),pmcid=norm(r.get('pmcid')),year=r.get('pubYear',''),
                       oa_flag=r.get('isOpenAccess',''),supplement_flag=r.get('hasSuppl',''),
                       types=r.get('pubTypeList',{}).get('pubType',[]),
                       nct=ids_in(r.get('title','')+' '+r.get('abstractText','')),
                       notices=[(NOTICE[x['type']],x.get('id',''),norm(x.get('reference')))
                         for x in r.get('commentCorrectionList',{}).get('commentCorrection',[])
                         if x['type'] in NOTICE])
    for k in sorted(pmids-db.keys()):
        r=extra[k]
        if r.tag=='PubmedBookArticle':
            ids_path=['BookDocument','PubmedBookData']
            text_path=['BookDocument/Book/BookTitle','BookDocument/ArticleTitle','BookDocument/Abstract']
            year_path='BookDocument/Book/PubDate/Year'
            types_path='BookDocument/PublicationType'
        else:
            ids_path=['PubmedData']
            text_path=['MedlineCitation/Article/ArticleTitle','MedlineCitation/Article/Abstract']
            year_path='MedlineCitation/Article/Journal/JournalIssue/PubDate/Year'
            types_path='MedlineCitation/Article/PublicationTypeList/PublicationType'
        ids={x.get('IdType'):x.text for f in ids_path for x in r.findall(f+'/ArticleIdList/ArticleId')}
        text=' '.join(''.join(x.itertext()) for f in text_path for x in r.findall(f))
        db[k]=dict(pmid=k,lookup='PubMed',lookup_file=origins[k],
                   doi=ids.get('doi',''),pmcid=ids.get('pmc',''),
                   year=r.findtext(year_path) or '',
                   oa_flag='',supplement_flag='',types=[x.text for x in r.findall(types_path)],
                   nct=ids_in(text),notices=[(t,q,s) for t,q,s in fields(r) if t in INVERSE])
    assert db.keys()==pmids
    detail=[]
    for k,row in sorted(db.items(),key=lambda a:int(a[0])):
        for i,(rel,target,cite) in enumerate(row['notices'],1):
            matches=[x for t,q,x in fields(extra[k]) if t==rel and q==target]
            assert matches,(k,rel,target)
            if target:
                assert target in extra and any(t==INVERSE[rel] and q==k for t,q,x in fields(extra[target])),(k,target,rel)
            else:
                assert any(x==cite or x.rstrip('.')==cite.rstrip('.') for x in matches),(k,rel,cite,matches)
            detail.append(dict(pmid=k,notice_index=i,relation=rel,related_pmid=target,
                        check_scope='reciprocal' if target else 'source_citation_only',related_registered=int(target in db),
                        citation=cite,source_url=f'https://pubmed.ncbi.nlm.nih.gov/{k}/',
                        related_url=f'https://pubmed.ncbi.nlm.nih.gov/{target}/' if target else ''))
        flags={a for a,b,c in row['notices']}
        assert ('Retracted Publication' in row['types'])==('RetractionIn' in flags)
        row['retracted']=int('RetractionIn' in flags)
        row['concern']=int('ExpressionOfConcernIn' in flags)
        row['erratum']=int('ErratumIn' in flags)
        row['has_update']=int('UpdateIn' in flags)
    return db,detail


def studies(root):
    data={}
    for p in sorted(root.glob('batch???.json')):
        for entry in read(p)['studies']:
            base=entry['protocolSection']
            nct=base['identificationModule']['nctId']
            assert re.fullmatch(r'NCT[0-9]{8}',nct) and nct not in data
            data[nct]=(p.name,base.get('referencesModule',{}).get('references',[]),
                       base.get('ipdSharingStatementModule',{}),entry.get('documentSection',{}).get('largeDocumentModule',{}).get('largeDocs',[]))
    return data


def summarize(root,out):
    data=studies(root)
    pmids={x['pmid'] for p,refs,plan,docs in data.values() for x in refs if x.get('pmid')}
    books,notices=papers(root,pmids)
    for k in books:
        books[k]['ncts']=set()
    linked=[]
    access=[]
    for nct,(p,refs,plan,docs) in sorted(data.items()):
        for i,x in enumerate(refs,1):
            pmid=x.get('pmid','')
            cited=books.get(pmid)
            if cited:
                cited['ncts'].add(nct)
            flags=[e['pmid'] for e in x.get('retractions',[])]
            if flags:
                assert all(any(t=='RetractionIn' and q==f for t,q,s in cited['notices']) for f in flags)
            linked.append(dict(nct=nct,reference_index=i,reference_type=x['type'],pmid=pmid,
                  citation_sha256=digest(x['citation']),registry_retraction_ids=','.join(flags),
                  nct_in_title_or_abstract=int(nct in cited['nct']) if cited else '',batch_file=p))
        access.append(dict(nct=nct,reference_count=len(refs),pmid_references=sum(bool(x.get('pmid')) for x in refs),
                    listed_documents=len(docs),ipd_plan=plan.get('ipdSharing',''),ipd_types=','.join(plan.get('infoTypes',[])),
                    has_timeframe=int(bool(plan.get('timeFrame'))),has_access_criteria=int(bool(plan.get('accessCriteria'))),
                    plan_url_listed=int(bool(plan.get('url'))),batch_file=p))
    pub=[]
    for k,b in sorted(books.items(),key=lambda t:int(t[0])):
        x={field:b[field] for field in ('pmid','lookup','lookup_file','doi','pmcid','year','oa_flag','supplement_flag',
                                         'retracted','concern','erratum','has_update')}
        x.update(studies=len(b['ncts']),matched_ncts=len(b['ncts'] & b['nct']),nct_mentions=len(b['nct']),
                 preprint=int('Preprint' in b['types']),correction_notice=int('Published Erratum' in b['types']),
                 pubmed_url=f'https://pubmed.ncbi.nlm.nih.gov/{k}/')
        pub.append(x)
    for key,items in [('publications',pub),('references',linked),('notices',notices),('sharing',access)]:
        wrote(out,key,items)
        print(key,len(items))
    print('Distinct studies citing PMIDs',len({e['nct'] for e in linked if e['pmid']}))
    print('Title or abstract matches',Counter((e['reference_type'],e['nct_in_title_or_abstract']) for e in linked))
    print('Notice relations',Counter(e['relation'] for e in notices))
    print('Flag totals',[(f,sum(e[f] for e in pub)) for f in ['erratum','retracted','concern','has_update','preprint']])
    print('Review required',[(e['nct'],e['pmid'],e['reference_type']) for e in linked if e['pmid'] and
                             (books[e['pmid']]['retracted'] or books[e['pmid']]['concern'])])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    summarize(args.cache,args.output)
