"""Reacquire only the manifest's public aggregate ClinicalTrials.gov records.

Python 3.10+. This optional verifier stops on a changed response. The frozen
tables/ export is the default offline input and needs no registry access.
Use --check-only to validate an existing split record cache without a network.
"""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
import time
from urllib import error, parse, request

HERE = Path(__file__).resolve().parent
API = '/api/v2/studies'
NCT = re.compile(r'NCT[0-9]{8}\Z')


def check(data, ref):
    if len(data) != int(ref['bytes']) or hashlib.sha256(data).hexdigest() != ref['sha256']:
        raise ValueError('Different bytes for '+ref.get('nct', ref['url'])+
                         '. Use the bundled offline snapshot or review the new registry release.')


def endpoint(ref, nct=None):
    url = parse.urlsplit(ref['url'])
    target = API+'/'+nct if nct else API
    if (url.scheme, url.netloc, url.path, url.fragment) != ('https', 'clinicaltrials.gov', target, ''):
        raise ValueError('Unexpected registry URL')
    if nct:
        return {nct}
    ids = parse.parse_qs(url.query)['filter.ids']
    if len(ids)!=1:
        raise ValueError('Invalid query')
    keys = ids[0].split(',')
    if not 1 <= len(keys) <= 60 or not all(map(NCT.fullmatch, keys)) or len(keys) != len(set(keys)):
        raise ValueError('Invalid registry batch')
    return set(keys)


def download(ref):
    """One request at a time, with backoff and bounded response sizes."""
    limit = int(ref['bytes'])
    if not 0 < limit < 40_000_000:
        raise ValueError('Unexpected size')
    for attempt in range(5):
        time.sleep(1.3)
        try:
            req = request.Request(ref['url'], headers={
                'User-Agent': 'Veritope-data-inventory/1.0 (+https://github.com/Veritope/data-inventory)',
                'Accept': 'application/json', 'Accept-Encoding': 'identity'})
            with request.urlopen(req, timeout=90) as f:
                if f.status != 200 or f.geturl() != ref['url']:
                    raise ValueError('Unexpected response')
                blob = f.read(limit+1)
            check(blob,ref)
            return blob
        except (error.URLError,TimeoutError) as exc:
            code = getattr(exc, 'code', None)
            if attempt == 4 or (code and code not in (429,500,502,503,504)):
                raise
            retry = getattr(exc,'headers',{}).get('Retry-After','')
            time.sleep(max(2**(attempt+1), int(retry) if retry.isdigit() else 0))


def ident(study):
    return study['protocolSection']['identificationModule']['nctId']


def decode_batch(ref, blob):
    check(blob,ref)
    records = json.loads(blob)['studies']
    studies = {ident(study):study for study in records}
    if len(studies) != len(records) or set(studies) != endpoint(ref):
        raise ValueError('Returned trial identifiers differ from the requested batch')
    return studies


def save(file, data, ref):
    check(data,ref)
    if file.exists():
        check(file.read_bytes(),ref)
        return
    file.parent.mkdir(parents=True,exist_ok=True)
    with file.open('xb') as f:
        f.write(data)


def acquire(root,check_only=False):
    m = json.loads((HERE/'manifest.json').read_text(encoding='utf-8'))
    records = {r['nct']:r for r in m['studies']}
    if len(records)!=len(m['studies']) or not all(map(NCT.fullmatch,records)):
        raise ValueError('Invalid registry IDs')
    original = set()
    single = {}
    batches = defaultdict(dict)
    for nct,ref in records.items():
        if ref['hash_scope']=='http_response' and ref['intake']=='focused':
            endpoint(ref,nct)
            single[nct] = ref
            filename = 'data.json'
        elif ref['hash_scope']=='canonical_record' and ref['intake'] in ('registry','observational'):
            batches[ref['batch_sha256']][nct] = ref
            filename = 'registry.json'
        else:
            raise ValueError('Unsupported manifest record')
        if ref.get('cache_name','data.json') != filename:
            raise ValueError('Misnamed study')
        file = root/nct/filename
        if file.exists():
            payload = file.read_bytes()
            check(payload,ref)
            if ident(json.loads(payload))!=nct:
                raise ValueError('Identifier mismatch')
            original.add(nct)
    if set(batches)!={b['sha256'] for b in m['result_batches']}:
        raise ValueError('Batches are incomplete')
    for b in m['result_batches']:
        targets = batches[b['sha256']]
        if set(targets)!=endpoint(b) or any(t['url']!=b['url'] for t in targets.values()):
            raise ValueError('Inconsistent result manifest')
    if check_only:
        if len(original)!=len(records):
            raise ValueError(f'{len(records)-len(original)} missing registry records')
        return len(records)
    if set(single)-original:
        # The focused response omitted WhyStopped. Match the independent status checks.
        seen = {}
        for b in m['study_status_checks']:
            endpoint(b)
            seen.update(decode_batch(b,download(b)))
        for nct,ref in single.items():
            status = seen[nct]['protocolSection']['statusModule']
            if status.get('whyStopped') != ref.get('why_stopped'):
                raise ValueError('Different reason for discontinuation')
            if nct in original:
                continue
            payload = download(ref)
            if ident(json.loads(payload))!=nct:
                raise ValueError('Identifier mismatch')
            save(root/nct/'data.json',payload,ref)
    for b in m['result_batches']:
        targets = batches[b['sha256']]
        if set(targets)<=original:
            continue
        studies = decode_batch(b,download(b))
        for nct, study in studies.items():
            payload = json.dumps(study,sort_keys=True,ensure_ascii=False,separators=(',',':')).encode('utf-8')
            save(root/nct/'registry.json',payload,targets[nct])
    return acquire(root,True)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('--check-only',action='store_true')
    args = parser.parse_args()
    print('Verified records',acquire(args.directory,args.check_only))
