"""Check the TIFF header and numeric dimensions of public GDC slide files.

Reads only two bounded ranges from each SVS object. Only numeric image fields
and checksums are retained. No image rendering, slide labels or case keys.
Run after retrieving the slide metadata. Use --offline to inspect a receipt cache.
"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from datetime import datetime,timezone
from urllib.request import urlopen,Request
from urllib.error import HTTPError
from threading import Lock
import hashlib
import json
import re
import time
import struct
import csv
import sys

PROJECTS=('TCGA-COAD','TCGA-READ','HCMI-CMDC')
URL='https://api.gdc.cancer.gov/data/'
TAGS={256:'width',257:'height',259:'compression',262:'photometric',277:'samples_per_pixel',
      322:'tile_width',323:'tile_height'}
LOCK=Lock()
NEXT=0.


def records(folder):
    files={}
    for project in PROJECTS:
        obj=json.loads((folder/'slide'/('manifest-'+project+'.json')).read_bytes())
        assert not obj.get('warnings')
        data=obj['data']
        assert len(data['hits'])==data['pagination']['total']
        for item in data['hits']:
            fid=item['file_id']
            assert item['id']==fid and re.fullmatch(r'[a-f0-9-]{36}',fid) and fid not in files
            assert (item['access'],item['state'],item['data_format'],item['data_type'])==('open','released','SVS','Slide Image')
            assert re.fullmatch('[0-9a-f]{32}',item['md5sum']) and item['file_size']>4096
            files[fid]=(project,item)
    assert len(files)==2181
    return files


def postpone(delay):
    global NEXT
    with LOCK:
        NEXT=max(NEXT,time.monotonic()+delay)


def read_range(url,start,stop,total):
    global NEXT
    assert 0<=start<=stop<total and stop-start<4096
    for attempt in range(4):
        with LOCK:
            time.sleep(max(0,NEXT-time.monotonic()))
            NEXT=time.monotonic()+1.02
        try:
            req=Request(url,headers={'Range':f'bytes={start}-{stop}',
                        'Accept-Encoding':'identity','User-Agent':'Veritope-Inventory/1.0 (https://github.com/Veritope/data-inventory)'})
            with urlopen(req,timeout=65) as r:
                cr=r.headers.get('Content-Range','')
                if r.status!=206 or not re.fullmatch(rf'(?:bytes )?{start}-{stop}/{total}',cr):
                    raise ValueError(f'Incorrect range {r.status} {cr[:70]}')
                payload=r.read(stop-start+2)
                if len(payload)!=stop-start+1:
                    raise ValueError('Incorrect length')
                return payload,datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
        except HTTPError as e:
            if e.code not in (408,429,500,502,503,504) or attempt==3:
                raise
            delay=e.headers.get('Retry-After','30')
            postpone(max(15,int(delay)) if delay.isdigit() else 60)
        except (OSError,TimeoutError):
            if attempt==3:
                raise
            time.sleep(2**(attempt+1))


def tiff_header(b):
    order={b'II':'<',b'MM':'>'}[b[:2]]
    magic=struct.unpack_from(order+'H',b,2)[0]
    if magic==42:
        return order,False,struct.unpack_from(order+'I',b,4)[0]
    if magic==43 and struct.unpack_from(order+'HH',b,4)==(8,0):
        return order,True,struct.unpack_from(order+'Q',b,8)[0]
    raise ValueError('Unsupported TIFF version')


def numeric_tags(buf,order,big):
    prefix,entry,offset=(8,20,12) if big else (2,12,8)
    n=struct.unpack_from(order+('Q' if big else 'H'),buf,0)[0]
    if n<2 or n>(len(buf)-prefix)//entry:
        raise ValueError('Directory outside selected range')
    tags={}
    for i in range(n):
        pos=prefix+i*entry
        tag,kind,count=struct.unpack_from(order+('HHQ' if big else 'HHI'),buf,pos)
        if tag not in TAGS:
            continue
        name=TAGS[tag]
        assert count==1 and name not in tags
        assert kind in ((3,4,16) if big else (3,4))
        tags[name]=struct.unpack_from(order+{3:'H',4:'I',16:'Q'}[kind],buf,pos+offset)[0]
    assert tags['width']>0 and tags['height']>0
    return n,{k:tags.get(k,'') for k in TAGS.values()}


def inspect(item):
    project,r=item
    fid=r['file_id']
    total=r['file_size']
    url=URL+fid
    a,started=read_range(url,0,15,total)
    order,big,pos=tiff_header(a)
    assert (16 if big else 8)<=pos<total
    end=min(pos+2047,total-1)
    b,stamp=read_range(url,pos,end,total)
    n,values=numeric_tags(b,order,big)
    return dict(project=project,strategy=r['experimental_strategy'],file_id=fid,url=url,
                bytes=total,provider_md5=r['md5sum'],container='BigTIFF' if big else 'TIFF',
                byte_order='little' if order=='<' else 'big',**values,ifd_entries=n,
                header_sha256=hashlib.sha256(a).hexdigest(),header_utc=started,
                ifd_start=pos,ifd_end=end,ifd_sha256=hashlib.sha256(b).hexdigest(),
                checked_bytes=len(a)+len(b),checked_utc=stamp)


def run(root,dest,offline=False,limit=None,threads=3):
    if not __debug__:
        raise ValueError('Enable assertions')
    files=records(root)
    folder=root/'slide'/'headers'
    folder.mkdir(exist_ok=True)
    def do(fid):
        path=folder/(fid+'.json')
        if path.is_symlink():
            raise ValueError('Unexpected symlink')
        if path.is_file():
            value=json.loads(path.read_bytes())
        else:
            if offline:
                raise FileNotFoundError('Missing header check')
            value=inspect(files[fid])
            stage=path.with_suffix('.part')
            stage.write_text(json.dumps(value)+'\n')
            stage.replace(path)
        pr,r=files[fid]
        assert value['file_id']==fid and value['url']==URL+fid and value['project']==pr
        assert value['bytes']==r['file_size'] and value['provider_md5']==r['md5sum']
        assert value['strategy']==r['experimental_strategy']
        assert value['ifd_end']<value['bytes'] and value['ifd_start']>=8
        assert value['checked_bytes']==17+value['ifd_end']-value['ifd_start']<=2064
        assert all(re.fullmatch('[a-f0-9]{64}',value[k]) for k in ('header_sha256','ifd_sha256'))
        return value
    good={}
    errors=Counter()
    with ThreadPoolExecutor(max_workers=threads) as pool:
        jobs={pool.submit(do,f):f for f in sorted(files)[:limit]}
        for future in as_completed(jobs):
            key=jobs[future]
            try:
                v=future.result()
            except Exception as exc:
                errors[type(exc).__name__]+=1
                print('Incomplete',key,type(exc).__name__,str(exc)[:120],file=sys.stderr,flush=True)
                if sum(errors.values())>=15:
                    for job in jobs:job.cancel()
                    raise
            else:
                good[key]=v
                if len(good)<=5 or len(good)%50==0:
                    print('Checked',len(good),v['container'],v['width'],v['height'],flush=True)
    if errors:
        raise ValueError(dict(errors))
    print(len(good),Counter((v['project'],v['strategy'],v['container'])for v in good.values()))
    if not limit:
        assert good.keys()==files.keys()
        with dest.open('x',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,list(next(iter(good.values()))),delimiter='\t',lineterminator='\n')
            w.writeheader()
            for fid in sorted(good):
                w.writerow(good[fid])


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('cache',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--offline',action='store_true')
    ap.add_argument('--limit',type=int,help='Small preview, no full TSV is written')
    ap.add_argument('--threads',type=int,choices=(1,2,3),default=3)
    a=ap.parse_args()
    run(a.cache,a.output,a.offline,a.limit,a.threads)
