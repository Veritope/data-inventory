"""Verify the downloaded GWAS ZIP volumes against the frozen file manifest.

Examples
    python verify_volumes.py /data/Oncology-GWAS
    python verify_volumes.py /data/Oncology-GWAS --volume SCLC.zip
The second form verifies only the requested volume. Repeat --volume as needed.
"""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import zipfile

ROOT=Path(__file__).resolve().parent


def require(test,msg):
    if not test:
        raise ValueError(msg)


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        while block:=f.read(4<<20):
            h.update(block)
    return h.hexdigest()


class Tap:
    """Hash the provider's original bytes, even for gzip members."""
    def __init__(self,source):
        self.source=source
        self.size=0
        self.md5=hashlib.md5(usedforsecurity=False)
        self.sha=hashlib.sha256()
    def read(self,n=-1):
        data=self.source.read(n)
        self.md5.update(data)
        self.sha.update(data)
        self.size+=len(data)
        return data


def inspect(stream,entry):
    name=entry['member']
    src=Tap(stream)
    raw=gzip.GzipFile(fileobj=src) if name.endswith('.gz') else src
    block=raw.read(1<<18)
    head,sep,tail=block.partition(b'\n')
    require(sep and len(head)<100000,name+' header missing')
    columns=head.decode('utf-8-sig').strip().split('\t')
    require(len(columns)==int(entry['column_count']),name+' header width')
    require(columns==json.loads(entry['columns_json']),name+' header mismatch')
    n=tail.count(b'\n')
    last=tail[-1:]
    while block:=raw.read(4<<20):
        n+=block.count(b'\n')
        last=block[-1:]
    if last and last!=b'\n':
        n+=1
    if raw is not src:
        raw.close()
    require(src.read(1)==b'' and src.size==int(entry['bytes']),name+' size mismatch')
    require(src.md5.hexdigest()==entry['provider_md5'],name+' provider MD5 mismatch')
    require(src.sha.hexdigest()==entry['sha256'],name+' SHA-256 mismatch')
    require(n>0 and n==int(entry['rows_after_header']),name+' data line count')
    return n


def load(path):
    groups=defaultdict(dict)
    accessions=set()
    with path.open(newline='',encoding='utf-8')as f:
        for r in csv.DictReader(f,delimiter='\t'):
            key,name,volume=r['accession'],r['member'],r['volume']
            require(re.fullmatch(r'GCST\d+',key) and key not in accessions,'Invalid accession')
            require(re.fullmatch(r'[A-Za-z0-9-]+\.zip',volume),'Invalid volume')
            require(re.fullmatch(key+r'[\w.-]*\.tsv(\.gz)?',name) and name not in groups[volume],'Invalid filename')
            require(r['license']=='CC0 1.0','Unexpected rights')
            groups[volume][name]=r
            accessions.add(key)
    require(groups,'Empty manifest')
    return groups


def verify(volume,items):
    names=set(items)|{'provenance/'+v['accession']+'.json' for v in items.values()}
    lines=0
    with zipfile.ZipFile(volume)as z:
        require(names==set(z.namelist()) and len(names)==len(z.namelist()),volume.name+' members differ')
        for name,entry in sorted(items.items()):
            key=entry['accession']
            pinfo=z.getinfo('provenance/'+key+'.json')
            require(pinfo.file_size<100000,'Provenance file too large')
            info=json.loads(z.read(pinfo))
            for col,field in [('accession','accession'),('member','member'),('volume','volume'),
                    ('license','license'),('license_url','license_url'),('bytes','bytes'),
                    ('url','url'),('pmid','pmid'),('sha256','sha256'),('assembly','assembly'),
                    ('provider_md5','md5'),('rows_after_header','rows_after_header'),('checked_utc','checked_at')]:
                require(entry[col]==str(info[field]),name+' provenance mismatch in '+col)
            require(json.loads(entry['columns_json'])==info['columns'],name+' column provenance')
            require(z.getinfo(name).file_size==int(entry['bytes']),name+' ZIP size')
            with z.open(name)as source:
                lines+=inspect(source,entry)
    return lines


def run(directory,manifest,volumes=()):
    groups=load(manifest)
    requested=set(volumes or ()) or set(groups)
    require(requested<=set(groups),str(requested-set(groups))+' not in the manifest')
    sizes=0
    rows=0
    files=0
    for name in sorted(requested):
        items=groups[name]
        count=verify(directory/name,items)
        rows+=count
        sizes+=sum(int(r['bytes'])for r in items.values())
        files+=len(items)
        print(name,len(items),'files',count,'data lines',flush=True)
    return dict(volumes=len(requested),files=files,original_bytes=sizes,lines_after_headers=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--manifest',type=Path,default=ROOT/'verified-files.tsv')
    p.add_argument('--volume',action='append')
    a=p.parse_args()
    print(json.dumps(run(a.directory,a.manifest,a.volume),indent=2))
