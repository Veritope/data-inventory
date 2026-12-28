"""Validate the FANTOM5 neural CAGE selection with the Python standard library."""
import argparse
from collections import Counter
import csv
import io
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen


HERE = Path(__file__).resolve().parent
SELECTION = HERE / 'fantom5-neuron-runs.tsv'
TRACKS = 'https://api.genome.ucsc.edu/list/tracks?genome=hg38'


def read(url):
    if not url.startswith(('https://www.ebi.ac.uk/', 'https://api.genome.ucsc.edu/')):
        raise ValueError('Unexpected reporting host')
    with urlopen(Request(url, headers={'User-Agent': 'Veritope G28 metadata verification'}), timeout=120) as f:
        assert f.status == 200
        return f.read().decode('utf-8')


def offline(rows):
    assert len(rows) == 48
    for key in ('cage_id', 'ontology', 'experiment', 'run'):
        assert len({r[key] for r in rows}) == 48
    expected = {(g, str(d), str(k)) for g in 'ABCD' for d in (0, 6, 12, 18) for k in (1, 2, 3)}
    assert {(r['line'], r['day'], r['rep']) for r in rows} == expected
    assert Counter(r['series'] for r in rows) == {'DRA000991': 3, 'DRA002747': 45}
    for r in rows:
        assert r['series'] != 'DRA000991' or r['day'] == '0'
        assert re.fullmatch(r'CNhs\d+', r['cage_id'])
        assert re.fullmatch(r'DRR\d+', r['run'])
        assert re.fullmatch(r'DRX\d+', r['experiment'])
        assert re.fullmatch(r'[0-9a-f]{32}', r['fastq_md5'])
        assert r['fastq_https'].startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/')
        assert r['fastq_https'].endswith('/' + r['run'] + '.fastq.gz')
    for field, total in [('reads', 1128682629), ('bases', 33689647417), ('fastq_bytes', 19174009166)]:
        assert sum(int(r[field]) for r in rows) == total
    print('Verified 48 unique libraries, 4 lines, 4 stages, 3 replicates and archive totals.')


def live(rows):
    data = json.loads((HERE.parents[1] / 'index.json').read_text(encoding='utf-8'))
    d, = [x for x in data if x['id'] == 'fantom5-neuron-induction-raw-48']
    tracks = json.loads(read(TRACKS))['hg38']['TSS_activity_read_counts']
    ids = {re.search(r'CNhs\d+', k)[0]: v for k, v in tracks.items()
           if k.startswith('IPSDifferentiationToNeuron') and k.endswith('_ctss_rev')}
    assert set(ids) == {r['cage_id'] for r in rows}
    members = {}
    for url in (d['download_url'], d['api']):
        for t in csv.DictReader(io.StringIO(read(url)), delimiter='\t'):
            if t['scientific_name'] != 'Homo sapiens':
                continue
            m = re.search(r'([^ .:]+)[._](CNhs\d+)$', t['experiment_title'])
            if m and m[2] in ids:
                assert m[2] not in members
                members[m[2]] = (t, m[1])
    assert set(members) == set(ids)
    groups = {}
    for r in rows:
        t, code = members[r['cage_id']]
        track = ids[r['cage_id']]
        assert code == r['ontology'] == re.search(r'ontology_id=(\S+)', track['metadata'])[1]
        a = re.search(r'^(.+), day(\d+), rep(\d+)_', track['longLabel'])
        assert groups.setdefault(r['line'], a[1]) == a[1]
        assert int(a[2]) == int(r['day']) and a[3] == r['rep']
        assert t['library_layout'] == 'SINGLE' and t['instrument_model'] == 'Helicos HeliScope'
        assert t['study_accession'] == 'PRJDB1099' and t['secondary_study_accession'] == 'DRP001031'
        assert 'https://' + t['fastq_ftp'] == r['fastq_https']
        for k, v in [('series', 'submission_accession'), ('run', 'run_accession'),
                     ('experiment', 'experiment_accession'), ('reads', 'read_count'),
                     ('bases', 'base_count'), ('fastq_bytes', 'fastq_bytes'), ('fastq_md5', 'fastq_md5')]:
            assert r[k] == t[v], (r['run'], k)
    assert len(set(groups.values())) == 4
    print('Verified both ENA reports against all 48 UCSC library records.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run this verifier without Python optimization.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--live', action='store_true', help='Compare to ENA and UCSC metadata')
    args = parser.parse_args()
    with SELECTION.open(encoding='utf-8', newline='') as f:
        records = list(csv.DictReader(f, delimiter='\t'))
    offline(records)
    if args.live:
        live(records)
