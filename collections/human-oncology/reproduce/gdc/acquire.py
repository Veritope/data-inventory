"""Fetch the pinned open GDC files and public metadata. Keep this cache private."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import time
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import Request,urlopen
from urllib.error import HTTPError
from cohorts import read_table,BASE

HERE=Path(__file__).resolve().parent
MANIFEST=HERE if (HERE/'gdc-inputs.tsv').is_file() else HERE.parents[1]


def safe(root,name):
    parts=name.split('/')
    if not all(re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9_.-]*',p) for p in parts):
        raise ValueError('Invalid input name')
    f=root.joinpath(*parts)
    if not f.resolve().is_relative_to(root.resolve()):
        raise ValueError('Path outside cache')
    f.parent.mkdir(parents=True,exist_ok=True)
    return f


def request(url,cap):
    u=urlsplit(url)
    if u.scheme!='https' or u.netloc not in {'api.gdc.cancer.gov','www.cbioportal.org'}:
        raise ValueError('Unrecognized service')
    if not (u.path in ('/files','/cases') or re.fullmatch('/data/[a-f0-9-]{36}',u.path) or
            re.fullmatch('/api/(studies|sample-lists)/[a-z0-9_]+/(clinical-data|sample-ids)',u.path)):
        raise ValueError('Unrecognized metadata or data path')
    for attempt in range(4):
        time.sleep(1+attempt*2)
        try:
            req=Request(url,headers={'User-Agent':'Veritope-Inventory/1.0 (https://github.com/Veritope/data-inventory)',
                                     'Accept-Encoding':'identity'})
            with urlopen(req,timeout=150) as response:
                blob=response.read(cap+1)
                if len(blob)>cap or response.status!=200:
                    raise ValueError('Unpinned or incomplete response')
                return blob
        except HTTPError as err:
            if err.code not in (408,429,500,502,503,504) or attempt==3:
                raise
            time.sleep(max(10,int(err.headers.get('Retry-After','10'))))
        except OSError:
            if attempt==3:
                raise


def verify(b,r):
    if len(b)!=int(r['bytes']) or hashlib.sha256(b).hexdigest()!=r['sha256']:
        raise ValueError('Provider bytes differ from the pinned version at '+r['url'])


def metadata(folder,manifest):
    for r in read_table(manifest/'gdc-inputs.tsv'):
        f=safe(folder,r['object_name'])
        if f.is_file():
            verify(f.read_bytes(),r)
        else:
            b=request(r['url'],int(r['bytes']))
            verify(b,r)
            with f.open('xb') as h:
                h.write(b)
    print('Public metadata matches the release',flush=True)


def assay(folder,r):
    fid=r['file_id']
    if not re.fullmatch(r'[a-f0-9-]{36}',fid) or r['url']!=BASE+'data/'+fid:
        raise ValueError('Bad input for GDC')
    f=safe(folder,'checked/'+fid+'.gz')
    if f.is_file():
        with gzip.open(f,'rb') as h:
            b=h.read(int(r['bytes'])+1)
    else:
        b=request(r['url'],int(r['bytes']))
    verify(b,r)
    md5=hashlib.md5(b,usedforsecurity=False).hexdigest()
    if md5!=r['provider_md5']:
        raise ValueError('Provider checksum differs for '+fid)
    if not f.exists():
        with gzip.GzipFile(filename=str(f),mode='xb',compresslevel=3,mtime=0) as h:
            h.write(b)
    info=f.with_suffix('.info')
    if not info.exists():
        check=dict(file_id=fid,url=r['url'],bytes=len(b),sha256=r['sha256'],provider_md5=md5,
                   checked_at=time.strftime('%FT%TZ',time.gmtime()))
        with info.open('x') as h:
            json.dump(check,h)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('--manifest',type=Path,default=MANIFEST)
    p.add_argument('--metadata-only',action='store_true')
    p.add_argument('--project')
    ns=p.parse_args()
    records=read_table(ns.manifest/'gdc-files.tsv')
    if ns.project and not any(r['project']==ns.project for r in records):
        p.error('Unknown project')
    metadata(ns.cache,ns.manifest)
    if ns.metadata_only:
        return
    for i,r in enumerate(records,1):
        if not ns.project or r['project']==ns.project:
            assay(ns.cache,r)
            if i%50==0:
                print(i,len(records),flush=True)


if __name__=='__main__':
    main()
