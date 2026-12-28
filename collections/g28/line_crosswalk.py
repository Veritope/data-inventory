"""Check native PRIDE acquisitions against five archived human cell-line SDRFs and Cellosaurus."""
import argparse, csv, hashlib, io, json, re, urllib.request
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDIES = {'PXD000529': 96, 'PXD000533': 96, 'PXD002453': 30, 'PXD032201': 16, 'PXD036643': 162}
ALIAS = {
    'HCCLM3': '6832', 'HCCLM6': '7680', 'MHCC97-H': '4972', 'MHCC97-H cell': '4972',
    'MHCC97H': '4972', 'MHCC97L': '4973', 'Hep 3B2.1-7': '0326', 'Hep3B': '0326',
    'A549': '0023', 'HCT116': '0291', 'HepG2': '0027', 'HepG2.2.15': 'L855',
    'HuH-7': '0336', 'PLC/PRF/5': '0485',
}
LABEL = {x.replace('.', '').replace('/', '').replace('-', '').upper(): x for x in
         ('HCCLM3', 'HCCLM6', 'MHCC97H', 'MHCC97L', 'Hep3B', 'HepG2', 'HepG2.2.15', 'HuH-7', 'PLC/PRF/5')}

def rows(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))

def remote(url):
    with urllib.request.urlopen(url, timeout=90) as resp:
        assert resp.status == 200
        return resp.read()

def sha(data):
    return hashlib.sha256(data).hexdigest()

def compare(sheets, registry, data):
    assert len(data) == len({(r['study'], r['raw_file']) for r in data}) == sum(STUDIES.values())
    assert Counter(r['study'] for r in data) == STUDIES
    assert len({r['pride_file_id'] for r in data}) == len(data)
    known = {r['accession']: r for r in registry}
    assert len(known) == len(registry)
    index = {r['study']: r for r in sheets}
    assert len(index) == len(sheets) == len(STUDIES)
    status = Counter()
    for row in data:
        study = row['study']
        name = row['raw_file']
        assert row['url'].endswith('/'+study+'/'+name)
        assert row['url'].startswith('https://ftp.ebi.ac.uk/pride-archive/')
        assert int(row['bytes']) > 0 and re.fullmatch('[a-f0-9]{64}', row['pride_file_id'])
        assert not row['sha1_source'] or re.fullmatch('[a-f0-9]{40}', row['sha1_source'])
        if study == 'PXD036643':
            hit = re.fullmatch(r'(.+)_R([1-3])_F([1-6])\.raw', name)
            assert LABEL[hit[1].upper()] == row['label']
            if row['sdrf_accession']:
                assert (hit[2], hit[3]) == (row['biological_rep'], row['fraction'])
        expected = 'CVCL_' + ALIAS[row['label']]
        assert row['name_lookup'] == expected and known[expected]['taxon'] == '9606'
        got = row['sdrf_accession']
        assert not got or got in known
        if got:
            code = 'agreement' if got == expected else 'conflict'
            assert row['fraction'] and row['biological_rep'] and row['technical_rep']
        else:
            code = 'no_sheet_row'
            assert study == 'PXD036643' and not any(row[k] for k in ['fraction','biological_rep','technical_rep'])
        assert code == row['status']
        status[study, code] += 1
    for study, n in STUDIES.items():
        s = index[study]
        assert s['sdrf_url'].endswith('/'+study+'/'+study+'_community_annotated.sdrf.tsv')
        assert int(s['raw_count']) == n
        assert int(s['sdrf_rows']) == n - status[study,'no_sheet_row']
        assert int(s['conflicts']) == status[study,'conflict']
        print(study, n, 'acquisitions,', s['sdrf_rows'], 'sample rows,', s['conflicts'], 'conflicts')
    assert sum(status[z,'conflict'] for z in STUDIES) == 40
    assert sum(status[z,'no_sheet_row'] for z in STUDIES) == 63
    assert sum(status[z,'agreement'] for z in STUDIES) == 297

def check_sources(sheets, registry, data, fetch=remote):
    for s in sheets:
        payload = fetch(s['sdrf_url'])
        assert sha(payload) == s['sha256'], s['study']
        sheet = list(csv.DictReader(io.StringIO(payload.decode('utf-8-sig')), delimiter='\t'))
        assert len(sheet) == int(s['sdrf_rows'])
        mapping = {x['comment[data file]']: x for x in sheet}
        assert len(mapping) == len(sheet)
        for r in data:
            if r['study'] != s['study']:
                continue
            if r['status'] == 'no_sheet_row':
                assert r['raw_file'] not in mapping
                continue
            line = mapping.pop(r['raw_file'])
            assert line['characteristics[organism]'] == 'Homo sapiens'
            for field, key in [('characteristics[cell line]', 'label'),
                               ('characteristics[cellosaurus accession]', 'sdrf_accession'),
                               ('characteristics[biological replicate]', 'biological_rep'),
                               ('comment[fraction identifier]', 'fraction'),
                               ('comment[technical replicate]', 'technical_rep')]:
                assert r[key] == line[field], (r['raw_file'], field)
        assert not mapping
    for r in registry:
        record = fetch(r['url']).decode('utf8')
        assert 'AC   '+r['accession']+'\n' in record
        assert 'ID   '+r['registry_name']+'\n' in record
        assert 'OX   NCBI_TaxID='+r['taxon']+';' in record

def check_listing(data):
    for z, expected in STUDIES.items():
        found = {}
        for page in range(6):
            url = 'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/'+z+'/files?pageSize=100&page='+str(page)
            listing = json.loads(remote(url))
            for entry in listing:
                key = entry['fileName']
                if not key.endswith(('.raw','.wiff')):
                    continue
                assert key not in found
                found[key] = entry
            if len(listing) < 100:
                break
        assert len(found) == expected
        for row in data:
            if row['study'] != z:
                continue
            j = found.pop(row['raw_file'])
            assert row['pride_file_id'] == j['accession']
            assert int(row['bytes']) == j['fileSizeBytes']
            assert row['sha1_source'] == (j.get('checksum') or '')
            assert row['url'].replace('https://ftp.ebi.ac.uk/pride-archive/', 'ftp://ftp.pride.ebi.ac.uk/pride/data/archive/') in [v['value'] for v in j['publicFileLocations']]
        assert not found

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--online',action='store_true',help='Recheck the public sample sheets, PRIDE metadata and registry, without raw downloads.')
    args = parser.parse_args()
    tables = [rows(HERE/(key+'.tsv')) for key in ['liver-sheets', 'liver-registry', 'liver-files']]
    compare(*tables)
    if args.online:
        check_sources(*tables)
        check_listing(tables[-1])
