"""Build a self-contained, offline HTML publication directory from the metadata snapshot."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def build(output):
    content = gzip.decompress((ROOT / 'papers.jsonl.gz').read_bytes())
    summary = json.loads((ROOT / 'coverage.json').read_bytes())
    if hashlib.sha256(content).hexdigest() != summary['sha256']:
        raise ValueError('Snapshot checksum mismatch')
    papers = [json.loads(line) for line in content.splitlines()]
    leads = json.loads((ROOT / 'collaborations.json').read_bytes())
    data = json.dumps([papers, leads, summary], ensure_ascii=False, separators=(',', ':')).replace('<', r'\u003c')
    page = Path(__file__).with_name('directory.html').read_text()
    output.write_text(page.replace('/*DATA*/', data), encoding='utf-8')


if __name__ == '__main__':
    build(Path(sys.argv[1]))
