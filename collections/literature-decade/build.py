"""Build a deterministic bibliographic index. Run in the collection directory."""
import collections
import gzip
import hashlib
import html
import json
import re
from pathlib import Path
from collect import START, END
from literature import mentions


def plain(text):
    text = re.sub(r'<[^>]+>', '', html.unescape(text or ''))
    return ' '.join(text.split())


def institution(aff):
    # Retain only organizational fragments. No emails, phone numbers or street addresses.
    for part in re.split('[,;]', plain(aff)):
        if re.search(r'\b(univers\w+|hospital|institute|institut|centre|center|college|academy|instituto|foundation|laborator(?:y|ies)|clinic|università|school)\b', part, re.I):
            if not re.search(r'@|https?:|\d{3}|\bstreet\b|\bavenue\b|\broad\b', part, re.I) and len(part) < 140:
                return part.strip(' .')
    return ''


def authors(x):
    names, orgs = [], set()
    for person in x.get('authorList', {}).get('author', []):
        name = plain(person.get('fullName') or person.get('collectiveName'))
        if name and '@' not in name:
            names.append(name)
        for affiliation in person.get('authorAffiliationDetailsList', {}).get('authorAffiliation', []):
            # Prefer a university or major institution to a departmental fragment.
            chunks = [institution(a) for a in re.split('[,;]', affiliation.get('affiliation', ''))]
            org = next((s for s in chunks if 'univers' in s.lower()), next(filter(bool, chunks), ''))
            if org:
                orgs.add(org)
    return names, sorted(orgs)


def record(x):
    title = plain(x['title'])
    doi = x.get('doi', '').strip().lower()
    code = x['source'] + ':' + x['id']
    names, orgs = authors(x)
    types = x.get('pubTypeList', {}).get('pubType', [])
    package = ' '.join(types + [title]).lower()
    kind = ('notice' if re.search(r'retract|withdrawn|published erratum|^correction:|^corrigendum:', package)
            or re.match('correction:|corrigendum:|erratum:',title,re.I)
            else 'preprint' if x['source'] == 'PPR' else 'review' if 'review' in package
            else 'indexed')
    terms = {'title': mentions(title), 'abstract': mentions(plain(x.get('abstractText')))}
    pmc = x.get('pmcid')
    source = 'https://doi.org/' + doi if doi else 'https://europepmc.org/article/' + code.replace(':', '/')
    entry = dict(id=doi or code, doi=doi, title=title, url=source,
                 date=x['firstPublicationDate'], journal=plain(x.get('journalInfo', {}).get('journal', {}).get('title')),
                 authors=names, affiliations=orgs, topics=[], status=kind, records=[code],
                 abstract=bool(x.get('abstractText')), terms=terms)
    if pmc and x.get('license') in ('cc by','cc0'):
        entry['xml_eligible'] = True
    if pmc:
        entry['pmcid'] = pmc
        path = Path('screen', pmc + '.json')
        if entry.get("xml_eligible") and path.exists():
            signal = json.loads(path.read_bytes())
            entry['xml_sha256'] = signal['sha256']
            terms.update(signal['sections'])
    if not START <= entry['date'] <= END:
        raise ValueError(code)
    return entry


def build():
    queries = json.loads(Path('queries.json').read_bytes())
    stats = {'queries': {}, 'period': [START, END]}
    identifiers = {}
    for name, query in queries.items():
        seen = set()
        pages = sorted(Path().glob(name + '-[0-9]*.json'), key=lambda p:int(p.stem.split('-')[-1]))
        cursor = '*'
        for path in pages:
            d = json.loads(path.read_bytes())
            req = d['request']
            assert req['queryString'] == f'({query}) AND FIRST_PDATE:[{START} TO {END}]'
            assert req['cursorMark'] == cursor
            cursor = d.get('nextCursorMark')
            for x in d['resultList']['result']:
                key = x['source'] + ':' + x['id']
                seen.add(key)
                if key not in identifiers:
                    identifiers[key] = record(x)
                if name not in identifiers[key]['topics']:
                    identifiers[key]['topics'].append(name)
        assert pages and len(seen) == d['hitCount'], name
        stats['queries'][name] = dict(hits=len(seen), pages=len(pages))
    stats['source_ids'] = len(identifiers)
    unique = {}
    for row in sorted(identifiers.values(), key=lambda r: ('xml_sha256' not in r, not r['abstract'], r['records'][0])):
        k = row['id']
        if k in unique:
            unique[k]['topics'] = sorted(set(unique[k]['topics'] + row['topics']))
            unique[k]['records'] += row['records']
        else:
            unique[k] = row
    # Preprints, corrections and similar titles with different DOIs remain distinct.
    rows = sorted(unique.values(), key=lambda r:(r['date'],r['id']), reverse=True)
    reviewed = json.loads(Path('../comparative-oncology/collection.json').read_bytes())['records']
    mapping = {r['id']: r['team'] for r in reviewed if r['kind']!='Institution'}
    stats['reviewed_matches'] = 0
    for row in rows:
        if row['id'] in mapping:
            row['reviewed_team'] = mapping[row['id']]
            stats['reviewed_matches'] += 1
    stats['records'] = len(rows)
    stats['query_hits'] = sum(r['hits'] for r in stats['queries'].values())
    stats['retrieved'] = '2026-12-12'
    stats['years'] = dict(collections.Counter(r['date'][:4] for r in rows))
    stats['types'] = dict(collections.Counter(r['status'] for r in rows))
    for field in ('authors', 'abstract', 'doi', 'affiliations', 'xml_eligible', 'xml_sha256'):
        stats[field] = sum(bool(r.get(field)) for r in rows)
    for section in ('title','abstract','methods','availability','reference_titles'):
        stats[section + '_coverage'] = {k: sum(bool(r['terms'].get(section,{}).get(k)) for r in rows)
                                       for k in ('methods','software','resources','accessions')}
        stats[section + '_coverage']['sections'] = sum(section in r['terms'] and
            (section != 'abstract' or r['abstract']) for r in rows)
    raw = ''.join(json.dumps(r,ensure_ascii=False,sort_keys=True,separators=(',',':'))+'\n' for r in rows).encode()
    assert b'@' not in raw, 'Review contact-like strings before publication'
    stats['sha256'] = hashlib.sha256(raw).hexdigest()
    Path('papers.jsonl.gz').write_bytes(gzip.compress(raw,mtime=0))
    Path('coverage.json').write_text(json.dumps(stats,indent=2,sort_keys=True)+'\n')


if __name__ == '__main__':
    build()
