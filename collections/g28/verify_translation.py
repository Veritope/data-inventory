"""Verify the ten translation and RNA studies with accession joins and checksums.
Uses the same public GEO and ENA adapter as verify_promoter_runs. Offline by default.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from pathlib import Path
import re
import tarfile
import zipfile

import verify_promoter_runs as geo
from verify_model_runs import fingerprint, digest, url

ROOT = Path(__file__).resolve().parent
PROJECTS = {
    'GSE125832': 'PRJNA517673', 'GSE171882': 'PRJNA721322',
    'GSE206464': 'PRJNA851027', 'GSE210998': 'PRJNA868576',
    'GSE224263': 'PRJNA930426', 'GSE230060': 'PRJNA957309',
    'GSE279472': 'PRJNA1173087', 'GSE309063': 'PRJNA1333883',
    'GSE317536': 'PRJNA1414427', 'GSE71763': 'PRJNA292020'}
RUNS = dict(zip(PROJECTS, (8, 2, 38, 6, 8, 4, 45, 4, 23, 6)))
SAMPLES = dict(RUNS, GSE279472=24)
TOKEN = 'f0f0a427f1f63e2394e343ebccfa500e02020131d2cf08821756c7e3ec404ea2'


def read(label):
    with (ROOT / ('translation-' + label + '.tsv')).open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def classify(gse, title):
    # Preserve GEO's distinctions even when a platform is recorded only as OTHER.
    if gse == 'GSE206464':
        m = re.fullmatch(r'(SR|LR) UM Case(\d+)', title)
        return ('Illumina' if m[1] == 'SR' else 'PromethION'), m[2]
    if gse == 'GSE317536':
        m = re.fullmatch(r'Patient\s*(\d+) \(([pm]UM)\)', title)
        return m[2], m[1]
    if gse == 'GSE171882':
        return 'long RNA', ''
    if gse == 'GSE125832':
        assert title.endswith(('_RPF', '_totRNA', '_torRNA'))
        return ('RPF' if title.endswith('_RPF') else 'total RNA'), ''
    if gse == 'GSE279472':
        assert ('Ribo-seq' in title) ^ ('RNA-seq' in title)
        return ('RPF' if 'Ribo-seq' in title else 'total RNA'), ''
    return 'RPF', ''


def rebuild(fetch):
    assert not set(PROJECTS) & geo.STUDIES.keys()
    geo.STUDIES.update(PROJECTS)
    rows = []
    try:
        for g in sorted(PROJECTS):
            index = {}
            index_um = []
            for item in geo.derive(g, fetch):
                title = item['title']
                kind, case = classify(g, title)
                # Label pairs only within a series. Never interpret labels as cross-series keys.
                if case:
                    if g == 'GSE206464':
                        assert item['gsm'] == 'GSM' + str(6254942 + int(case) if kind == 'Illumina'
                                                       else 6254961 + int(case) - int(int(case) > 8))
                    if g == 'GSE317536':
                        order = (1, 2, 3, 5, 9, 4, 6, 7, 10, 11, 13, 8, 14, 1, 2, 4, 7, 8, 3, 6, 9, 10, 5)
                        assert order[len(index_um)] == int(case)
                        index_um.append(item['gsm'])
                    block = 'B%02i' % index.setdefault(case, len(index) + 1)
                    title = ''
                else:
                    block = ''
                row = {k: v for k, v in item.items()
                       if k not in ('title', 'run_project') and not k.startswith('ncbi_')}
                warning = 'paired_one_file' if row['layout'] == 'PAIRED' and row['fastq_files'] == '1' else ''
                row.update(assay=kind, model_label=title, within_study=block, audit=warning)
                rows.append(row)
    finally:
        for g in PROJECTS:
            del geo.STUDIES[g]
    return rows


def inspect(path, g, rows):
    parts = []
    with path.open('rb') as h:
        sha = digest(h)
    if path.suffix == '.tar':
        with tarfile.open(path) as arc:
            for s in arc:
                assert s.isfile() and s.name == Path(s.name).name and s.size > 0
                gsm = re.fullmatch(r'(GSM[0-9]+)_.*\.gz', s.name)[1]
                x, = [v for v in rows if v['gsm'] == gsm and v['geo'] == g]
                if g == 'GSE206464':
                    match = re.fullmatch(r'GSM\d+_(SR|LR)_UM_Case\d+\.txt\.gz', s.name)
                    if match[1] == 'SR':
                        assert x['assay'] == 'Illumina'
                    else:
                        assert x['assay'] == 'PromethION'
                else:
                    assert x['model_label'].endswith('replicate 1')
                with arc.extractfile(s) as f:
                    token = digest(f)
                with arc.extractfile(s) as f, gzip.GzipFile(fileobj=f) as h:
                    header = h.readline().strip()
                    if g == 'GSE206464':
                        assert header == (b'ids\tcounts' if x['assay'] == 'PromethION' else b'gene_short_name\tFPKM')
                    elif s.name.endswith('protein_data.tsv.gz'):
                        assert header == b'swissprot_id\trna\tribo\tlength'
                    else:
                        assert s.name.endswith('RP_occupancy.txt.gz') and header.startswith(b'ENST')
                    # Force decompression to EOF and verify each gzip CRC.
                    while h.read(1 << 20):
                        pass
                # Retain only the GSM and kind, without case numbers embedded in file names.
                label = x['assay'] if g == 'GSE206464' else ('occupancy' if 'occupancy' in s.name else 'protein')
                parts.append(dict(geo=g, gsm=gsm, type=label, bytes=str(s.size), sha256=token))
    elif path.suffix == '.xlsx':
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None and 'xl/workbook.xml' in z.namelist()
    else:
        assert path.suffix == '.gz'
        with gzip.open(path, 'rb') as f:
            assert f.read(1)
            while f.read(1 << 20):
                pass
    return dict(geo=g, filename=path.name, https=url(g, path.name), sha256=sha,
                bytes=str(path.stat().st_size), members=str(len(parts))), parts


def map_columns(path, rows):
    # Reconcile both condition and patient labels. No release of the patient labels.
    with gzip.open(path / 'GSE317536_processed_DataUM26.txt.gz', 'rt') as f:
        r = csv.reader(f, delimiter='\t')
        ids, labels, totals = [next(r) for _ in range(3)]
        assert (ids[0], labels[0], totals[0]) == ('ID_REF', 'Patient', 'Total Counts')
        assert len(ids) == len(set(ids)) == len(labels) == len(totals) == 24
    ref = sorted((q for q in rows if q['geo'] == 'GSE317536'), key=lambda q: q['gsm'])
    assert list(map(int, labels[1:])) == [1, 2, 3, 5, 9, 4, 6, 7, 10, 11, 13, 8, 14, 1, 2, 4, 7, 8, 3, 6, 9, 10, 5]
    mapping = {}
    out = []
    for col, num, n, t in zip(ids[1:], labels[1:], totals[1:], ref, strict=True):
        group = re.fullmatch(r'([pm]UM)26-\d+', col)[1]
        assert mapping.setdefault(num, t['within_study']) == t['within_study']
        assert group == t['assay'] and int(n) > 0
        out.append(dict(column=col, gsm=t['gsm'], run=t['run'], within_study=t['within_study'],
                        assay=t['assay'], total_counts=n, ena_spots=t['spots']))
    assert len(mapping) == len(set(mapping.values())) == 13
    return out

def check(rows, files, members, cols):
    assert len(rows) == len({q['run'] for q in rows}) == 144
    assert Counter(q['geo'] for q in rows) == RUNS
    for k in ('gsm', 'biosample', 'experiment'):
        assert {g: len({q[k] for q in rows if q['geo'] == g}) for g in PROJECTS} == SAMPLES
        assert len({q[k] for q in rows}) == 123
    assert [sum(int(q[k]) for q in rows) for k in ('spots', 'bases', 'fastq_bytes')] == [
        4232228827, 512197857432, 279015446099]
    locs = set()
    hashes = set()
    flags = Counter()
    for q in rows:
        assert q['join'] == 'SRX+BioSample' and q['project'] == PROJECTS[q['geo']]
        links = q['fastq_https'].split(';')
        md5 = q['fastq_md5'].split(';')
        n = int(q['fastq_files'])
        assert len(links) == n == len(md5)
        assert all(re.fullmatch(r'[0-9a-f]{32}', v) for v in md5)
        for link in links:
            assert link.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/')
            assert f"/{q['run']}/{q['run']}" in link and link.endswith('.fastq.gz')
        assert q['layout'] in ('SINGLE', 'PAIRED')
        if q['audit']:
            assert (q['audit'], q['layout'], n) == ('paired_one_file', 'PAIRED', 1)
            flags[q['geo']] += 1
        else:
            assert n == (1 if q['layout'] == 'SINGLE' else 2)
        locs.update(links)
        hashes.update(md5)
    assert flags == {'GSE125832': 8, 'GSE317536': 1}
    assert len(locs) == len(hashes) == 164
    for g, n, a, b, sets in [('GSE206464', 18, 'Illumina', 'PromethION', 20),
                              ('GSE317536', 10, 'pUM', 'mUM', 13)]:
        blocks = defaultdict(list)
        for t in rows:
            if t['geo'] == g:
                assert not t['model_label'] and t['within_study']
                blocks[t['within_study']].append(t['assay'])
        assert len(blocks) == sets and sum(sorted(v) == sorted([a, b]) for v in blocks.values()) == n
        assert all(a in v for v in blocks.values())
    assert len(files) == len(set(v['filename'] for v in files)) == 13
    assert {f['geo'] for f in files} == PROJECTS.keys() - {'GSE279472'}
    assert sum(int(f['members']) for f in files) == len(members) == 44
    assert Counter(v['type'] for v in members) == {'Illumina': 20, 'PromethION': 18, 'occupancy': 3, 'protein': 3}
    assert len(cols) == len({v['run'] for v in cols}) == 23
    assert {q['run'] for q in rows if q['geo'] == 'GSE317536'} == {v['run'] for v in cols}
    assert fingerprint(rows, files, members, cols) == TOKEN
    print('10 studies, 123 GEO samples, 144 runs and 164 linked FASTQ files checked.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--live', action='store_true')
    parser.add_argument('--files', type=Path)
    args = parser.parse_args()
    current, supplements, parts, cols = map(read, ['runs', 'files', 'members', 'columns'])
    check(current, supplements, parts, cols)
    if args.live:
        if current != rebuild(geo.fetch):
            raise SystemExit('GEO or ENA metadata have changed.')
    if args.files:
        linked = []
        for f in supplements:
            verified, table = inspect(args.files / f['filename'], f['geo'], current)
            if verified != f:
                raise SystemExit('Supplement differs from snapshot ' + f['filename'])
            linked.extend(table)
        assert linked == parts and cols == map_columns(args.files, current)
