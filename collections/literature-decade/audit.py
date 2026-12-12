"""Offline release checks for the bibliographic snapshot and collaboration links."""
import collections
import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def validate(root):
    summary = json.loads((root / 'coverage.json').read_bytes())
    data = gzip.decompress((root / 'papers.jsonl.gz').read_bytes())
    if hashlib.sha256(data).hexdigest() != summary['sha256']:
        raise ValueError('Snapshot checksum mismatch')
    records = [json.loads(line) for line in data.splitlines()]
    by_id = {r['id']: r for r in records}
    if len(records) != len(by_id) or len(records) != summary['records']:
        raise ValueError('Count or duplicate error')
    count = collections.Counter()
    ids = set()
    for row in records:
        if not summary['period'][0] <= row['date'] <= summary['period'][1]:
            raise ValueError('Publication date out of range')
        if not row['url'].startswith(('https://doi.org/', 'https://europepmc.org/article/')):
            raise ValueError('Unknown link provider')
        if ids.intersection(row['records']):
            raise ValueError('Duplicate source identifier')
        ids.update(row['records'])
        count.update(row['topics'])
        if set(row['terms']) - {'title','abstract','methods','reference_titles','availability'}:
            raise ValueError('Unknown section')
        if set(row['terms']) - {'title','abstract'} and not row.get('xml_sha256'):
            raise ValueError('Section attribution requires XML provenance')
    if len(ids) != summary['source_ids'] or set(count) != set(summary['queries']):
        raise ValueError('Incomplete metadata')
    for doi, team, focus, finding, followup in json.loads((root / 'collaborations.json').read_bytes()):
        if doi not in by_id or not all([team, focus, finding, followup]):
            raise ValueError('Unlinked team record ' + doi)
    print(len(by_id), 'bibliographic records,', len(ids), 'provider identifiers')


if __name__ == '__main__':
    validate(HERE)
