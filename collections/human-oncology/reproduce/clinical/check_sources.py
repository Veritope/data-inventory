"""Verify the registry bibliography and documents from the public review.

Existing files are never overwritten. Requests stop on checksum drift. A drift
can reflect a new database snapshot or a changed API response header in JSON.
"""
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import Request,urlopen
from urllib.error import HTTPError
import argparse
import hashlib
import re
import time
import csv

HERE=Path(__file__).resolve().parent
REVIEW=HERE.parents[1] if (HERE.parents[1]/'registry-inputs.tsv').is_file() else HERE.parent/'catalog'/'review'
SERVICES={'ClinicalTrials.gov':('clinicaltrials.gov','/api/v2/studies'),
          'Europe PMC':('www.ebi.ac.uk','/europepmc/webservices/rest/search'),
          'PubMed':('eutils.ncbi.nlm.nih.gov','/entrez/eutils/efetch.fcgi')}


def inputs(review,mode):
    fn='registry-documents.tsv' if mode=='documents' else 'registry-inputs.tsv'
    with (review/fn).open(encoding='utf-8',newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if mode=='documents':
                if r['verification']=='metadata':
                    continue
                filename=r['object_name']
                nct=r['nct']
                if (r['has_icf']!='0' or not re.fullmatch('NCT[0-9]{8}',nct) or
                    not re.fullmatch(r'[A-Za-z0-9_-]+\.pdf',filename)):
                    raise ValueError('Unexpected document')
                url=f'https://cdn.clinicaltrials.gov/large-docs/{nct[-2:]}/{nct}/{filename}'
                if url!=r['document_url']:
                    raise ValueError('Document origin mismatch')
                yield ('documents/'+nct+'/'+filename,url,int(r['checked_bytes']),r['sha256'],r['content_range'])
            else:
                if mode!='bibliography' and mode!=r['provider']:
                    continue
                url=r['url']
                u=urlsplit(url)
                if u.scheme!='https' or (u.netloc,u.path)!=SERVICES[r['provider']] or not u.query:
                    raise ValueError('Unexpected metadata host or endpoint')
                yield (r['object_name'],url,int(r['bytes']),r['sha256'],'')


def fetch(url,cap,content_range):
    for i in range(3):
        time.sleep(1.55*(2**i))
        try:
            headers={'User-Agent':'Veritope-Inventory/1.0 (https://github.com/Veritope/data-inventory)'}
            if content_range:
                headers['Range']='bytes=0-'+str(cap-1)
            with urlopen(Request(url,headers=headers),timeout=180) as response:
                if (response.status!=(206 if content_range else 200)
                    or response.headers.get('Content-Range','')!=content_range):
                    raise ValueError('Unexpected source response')
                return response.read(cap+1)
        except HTTPError as exc:
            if exc.code not in (408,429,500,502,503,504) or i==2:
                raise
            time.sleep(max(10,int(exc.headers.get('Retry-After','10'))))
        except OSError:
            if i==2:
                raise


def verify(cache,review,mode,offline=False):
    count=0
    for name,url,cap,digest,cr in inputs(review,mode):
        path=cache/name
        if not path.resolve().is_relative_to(cache.resolve()) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.\-/]+',name):
            raise ValueError('Invalid cache path')
        if path.is_file() or offline:
            with path.open('rb') as f:
                b=f.read(cap+1)
        else:
            b=fetch(url,cap,cr)
        if len(b)!=cap or hashlib.sha256(b).hexdigest()!=digest:
            raise ValueError('Snapshot has changed for '+name+'. Treat any refresh as a separate release.')
        if not path.exists():
            path.parent.mkdir(parents=True,exist_ok=True)
            with path.open('xb') as f:
                f.write(b)
        count+=1
    if not count:
        raise ValueError('No source records selected')
    print('Verified',count,mode,'responses')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('--review',type=Path,default=REVIEW)
    p.add_argument('--offline',action='store_true')
    p.add_argument('--mode',choices=['bibliography','documents',*SERVICES],default='bibliography')
    a=p.parse_args()
    verify(a.cache,a.review,a.mode,a.offline)
