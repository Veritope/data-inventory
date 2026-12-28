"""Check selected FANTOM5 non-neuronal human differentiation libraries using standard Python."""
import argparse
from collections import Counter, defaultdict
import csv
import io
import json
import re
from pathlib import Path

from verify_atlas import TRACKS, REPORT, request


HERE = Path(__file__).resolve().parent
SELECTION = HERE / 'fantom5-lineage-runs.tsv'
CATEGORIES = {
    'MSC_to_adipocyte_human': 38,
    'Preadipocyte_to_adipocyte': 12,
    'ES_to_cardiomyocyte': 38,
    'Embryoid_body_to_melanocyte': 44,
}
SUBMISSIONS = {'DRA000991': 6, 'DRA002747': 126}


def derive(read=request):
    tracks = json.loads(read(TRACKS))['hg38']['TSS_activity_read_counts']
    selected = {}
    for k, t in tracks.items():
        if not isinstance(t, dict) or not k.endswith('_ctss_rev'):
            continue
        cat = re.search(r'category=(\S+)', t['subGroups'])[1]
        if cat not in CATEGORIES:
            continue
        key = re.search(r'CNhs\d+', k)[0]
        code = re.search(r'ontology_id=(\S+)', t['metadata'])[1]
        label = t['longLabel'].split('_CNhs')[0]
        pos = re.search(r'(day(\d+)|(\d+)hr(\d+)min)', label)
        minutes = int(pos[2]) * 1440 if pos[2] else int(pos[3]) * 60 + int(pos[4])
        rep = re.search(r'(donor|biol_rep)(\d+)', label)
        assert key not in selected and 'sequenceTech=hCAGE ' in t['subGroups']
        selected[key] = dict(cage_id=key, ontology=code, category=cat, time_label=pos[0],
                             minutes=str(minutes), rep_type=rep[1], rep=rep[2])
    out = {}
    for sub in SUBMISSIONS:
        for t in csv.DictReader(io.StringIO(read(REPORT.format(sub))), delimiter='\t'):
            if t['scientific_name'] != 'Homo sapiens':
                continue
            m = re.search(r'([^ .:]+)[._](CNhs\d+)$', t['experiment_title'])
            if not m or m[2] not in selected:
                continue
            cid = m[2]
            assert cid not in out and selected[cid]['ontology'] == m[1]
            assert t['study_accession'] == 'PRJDB1099' and t['secondary_study_accession'] == 'DRP001031'
            assert t['instrument_model'] == 'Helicos HeliScope' and t['library_layout'] == 'SINGLE'
            assert t['submission_accession'] == sub and t['library_source'] == 'TRANSCRIPTOMIC'
            out[cid] = dict(**selected[cid], series=sub, experiment=t['experiment_accession'],
                            run=t['run_accession'], reads=t['read_count'], bases=t['base_count'],
                            fastq_bytes=t['fastq_bytes'], fastq_md5=t['fastq_md5'],
                            fastq_https='https://' + t['fastq_ftp'])
    assert set(out) == set(selected)
    return sorted(out.values(), key=lambda r: (r['category'], int(r['minutes']), r['rep'], r['cage_id']))


def check(rows):
    assert len(rows) == 132
    for key in ('cage_id', 'experiment', 'run', 'fastq_md5'):
        assert len({r[key] for r in rows}) == 132
    assert Counter(t['category'] for t in rows) == CATEGORIES
    assert Counter(t['series'] for t in rows) == SUBMISSIONS
    links = defaultdict(list)
    for t in rows:
        assert re.fullmatch(r'CNhs\d+', t['cage_id'])
        assert re.fullmatch(r'DRX\d+', t['experiment'])
        assert re.fullmatch(r'DRR\d+', t['run'])
        assert re.fullmatch(r'[a-f0-9]{32}', t['fastq_md5'])
        assert t['fastq_https'].startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/')
        assert t['fastq_https'].endswith('/' + t['run'] + '.fastq.gz')
        assert all(int(t[k]) > 0 for k in ('reads', 'bases', 'fastq_bytes'))
        links[t['ontology']].append((t['category'], t['time_label'], t['rep']))
    assert len(links) == 130 and all(len(set(q)) == 1 for q in links.values())
    assert sorted(q[0] for q in links.values() if len(q) > 1) == [
        ('Embryoid_body_to_melanocyte', 'day12', '1'),
        ('Embryoid_body_to_melanocyte', 'day12', '3'),
    ]
    for cat, start, end, n in [
        ('MSC_to_adipocyte_human', 0, 14, 15), ('Preadipocyte_to_adipocyte', 4, 12, 3),
        ('ES_to_cardiomyocyte', 0, 12, 13), ('Embryoid_body_to_melanocyte', 0, 41, 14),
    ]:
        times = {int(t['minutes']) for t in rows if t['category'] == cat}
        assert (min(times), max(times), len(times)) == (1440 * start, 1440 * end, n)
    for k, n in [('reads', 3005572148), ('bases', 88963834731), ('fastq_bytes', 51423020089)]:
        assert sum(int(r[k]) for r in rows) == n
    print('Verified 132 libraries, 130 sample codes and 45 series-specific times.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run the verifier without Python optimization.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--live', action='store_true', help='Join the public metadata again')
    parser.add_argument('--file', type=Path, default=SELECTION)
    args = parser.parse_args()
    with args.file.open(encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    check(rows)
    if args.live:
        assert derive() == rows
        print('The ENA reports and UCSC metadata agree with every row.')
