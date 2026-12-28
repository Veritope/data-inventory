"""Verify the FANTOM5 tissue and cell atlas selection. Python 3 and the standard library suffice."""
import argparse
from collections import Counter
import csv
import io
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen


HERE = Path(__file__).resolve().parent
SELECTION = HERE / 'fantom5-atlas-runs.tsv'
TRACKS = 'https://api.genome.ucsc.edu/list/tracks?genome=hg38'
SUBMISSIONS = {'DRA000991': 944, 'DRA001026': 4, 'DRA001027': 4, 'DRA002747': 68}
CATEGORIES = {'tissue': 188, 'primaryCell': 563, 'cellLine': 269}
REPORT = ('https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields='
          'run_accession,experiment_accession,study_accession,secondary_study_accession,'
          'submission_accession,sample_accession,scientific_name,library_strategy,library_source,'
          'library_layout,experiment_title,sample_title,instrument_model,read_count,base_count,'
          'fastq_md5,fastq_bytes,fastq_ftp,sra_bytes,sra_md5&format=tsv')


def request(url):
    if not url.startswith(('https://www.ebi.ac.uk/ena/', 'https://api.genome.ucsc.edu/')):
        raise ValueError('Unexpected source')
    req = Request(url, headers={'User-Agent': 'Veritope G28 FANTOM5 metadata verification'})
    with urlopen(req, timeout=150) as f:
        assert f.status == 200
        return f.read().decode('utf-8')


def derive(read):
    """Select by UCSC sample class, then require an exact two-field join to the raw archive."""
    tracks = json.loads(read(TRACKS))['hg38']['TSS_activity_read_counts']
    ids = {}
    for k, track in tracks.items():
        if not isinstance(track, dict) or not k.endswith('_ctss_rev'):
            continue
        group = re.search(r'category=(\S+)', track['subGroups'])[1]
        if group not in CATEGORIES:
            continue
        technology = re.search(r'sequenceTech=(\S+)', track['subGroups'])[1]
        code = re.search(r'ontology_id=(\S+)', track['metadata'])[1]
        cid = re.search(r'CNhs\d+', k)[0]
        assert cid not in ids
        ids[cid] = dict(cage_id=cid, ontology=code, category=group, technology=technology)
    found = {}
    for accession in SUBMISSIONS:
        for t in csv.DictReader(io.StringIO(read(REPORT.format(accession))), delimiter='\t'):
            if t['scientific_name'] != 'Homo sapiens':
                continue
            m = re.search(r'([^ .:]+)[._](CNhs\d+)$', t['experiment_title'])
            if not m or m[2] not in ids:
                continue
            cid = m[2]
            assert cid not in found and ids[cid]['ontology'] == m[1], cid
            assert t['instrument_model'] == 'Helicos HeliScope' and t['library_layout'] == 'SINGLE'
            assert t['study_accession'] == 'PRJDB1099' and t['secondary_study_accession'] == 'DRP001031'
            assert t['submission_accession'] == accession and t['library_source'] == 'TRANSCRIPTOMIC'
            assert t['library_strategy'] == 'OTHER'
            found[cid] = dict(**ids[cid], series=accession, experiment=t['experiment_accession'],
                              run=t['run_accession'], reads=t['read_count'], bases=t['base_count'],
                              fastq_bytes=t['fastq_bytes'], fastq_md5=t['fastq_md5'],
                              fastq_https='https://' + t['fastq_ftp'])
    assert set(found) == set(ids)
    return [found[k] for k in sorted(found)]


def check(rows):
    assert len(rows) == 1020
    for key in ('cage_id', 'experiment', 'run', 'fastq_md5'):
        assert len({t[key] for t in rows}) == 1020
    assert Counter(t['category'] for t in rows) == CATEGORIES
    assert Counter(t['series'] for t in rows) == SUBMISSIONS
    assert Counter(t['technology'] for t in rows) == {'hCAGE': 963, 'LQhCAGE': 57}
    codes = Counter(t['ontology'] for t in rows)
    assert Counter(codes.values()) == {1: 1004, 2: 8}
    for t in rows:
        assert re.fullmatch(r'CNhs\d+', t['cage_id'])
        assert re.fullmatch(r'DRX\d+', t['experiment'])
        assert re.fullmatch(r'DRR\d+', t['run'])
        assert re.fullmatch(r'[0-9a-f]{32}', t['fastq_md5'])
        assert t['fastq_https'].startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/')
        assert t['fastq_https'].endswith('/' + t['run'] + '.fastq.gz')
        assert all(int(t[k]) > 0 for k in ('reads', 'bases', 'fastq_bytes'))
    for k, count in [('reads', 33266361517), ('bases', 903608799358), ('fastq_bytes', 552031618759)]:
        assert sum(int(t[k]) for t in rows) == count
    print('Verified 1,020 libraries and 1,012 ontology codes across three atlas classes.')


def compare(rows, read=request):
    targets = derive(read)
    assert rows == targets
    print('All 1,020 rows match the four ENA reports and UCSC metadata.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run this verifier without Python optimization.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--live', action='store_true', help='Compare to ENA and UCSC metadata')
    parser.add_argument('--file', type=Path, default=SELECTION, help='Alternative path to the run TSV')
    args = parser.parse_args()
    with args.file.open(encoding='utf-8', newline='') as handle:
        records = list(csv.DictReader(handle, delimiter='\t'))
    check(records)
    if args.live:
        compare(records)
