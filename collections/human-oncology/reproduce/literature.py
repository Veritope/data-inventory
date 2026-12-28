"""Replay the 2023–2026 publication screen, version links, notices and accession mentions."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
import hashlib
import html
import json
from pathlib import Path
import re
import time
from urllib.parse import urlsplit
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

# Manual exclusions plus a conservative title screen. Keep bibliographic keys for deduplication.
IDENTIFIERS_ONLY = set("""
37574481 37894412 38740147 39047732 39285481 39309908 39894814 40780216 40790024
40909950 40975712 41784525 42243284 42370297 42421950 42423801 42780413 43172368
IND608683078 PPR1106218 PPR1257590 PPR1311998 PPR844222 PPR918373 PPR988683
""".split())
AGENT = 'Veritope-inventory/1.0 (+https://github.com/Veritope/data-inventory)'
HOSTS = {'www.ebi.ac.uk', 'eutils.ncbi.nlm.nih.gov', 'pmc-oa-opendata.s3.amazonaws.com'}
ACCESSION = re.compile(
    r'\b(?:(?:GSE|PRJNA|PRJEB|PRJDB|PXD|EGAS|GCST|SRP|ERP|phs|MSV|E-MTAB-)\s*\d{4,14}'
    r'|10\.5281/zenodo\.\d+|NCT[\s:.-]*\d{8})\b', re.I)
RELATIONS = {'ErratumIn', 'ErratumFor', 'RetractionOf', 'RetractionIn', 'UpdateOf',
             'UpdateIn', 'ExpressionOfConcernIn', 'ExpressionOfConcernFor'}
PREPRINT = {'CrossRef Pre-print loader': 'crossref',
            'Link created based on a title-first author match': 'title_author'}


def rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def save(path, data):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, list(data[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        for r in data:
            if r.keys() != data[0].keys():
                raise ValueError('Missing fields')
            w.writerow(r)
    print(path.name, len(data))


def read(cache, r, online):
    key, url = r['file_key'], r['url']
    p = cache/key
    if not p.resolve().is_relative_to(cache.resolve()) or not url.startswith('https://') or urlsplit(url).netloc not in HOSTS:
        raise ValueError('Invalid input location')
    fresh = not p.is_file()
    if fresh and online:
        time.sleep(.7)
        with urlopen(Request(url, headers={'User-Agent': AGENT}), timeout=90) as response:
            b = response.read(int(r['bytes']) + 1)
    else:
        b = p.read_bytes()
    if len(b) != int(r['bytes']) or hashlib.sha256(b).hexdigest() != r['sha256']:
        raise ValueError(f'Changed input {key}. Preserve the old version and review the change.')
    if fresh:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b)
    return b


def parse_sources(cache, manifest, online):
    articles, med, ppr, pages, xml = {}, {}, {}, {}, {}
    hits, where = defaultdict(set), {}
    for r in manifest:
        b = read(cache, r, online)
        key, kind = r['file_key'], r['kind']
        if kind == 'search':
            p = json.loads(b)
            tag = Path(key).stem.rsplit('-', 1)[0]
            records = p['resultList']['result']
            if len(records) != p['hitCount'] or tag in pages:
                raise ValueError(f'Incomplete search {key}')
            pages[tag] = dict(search=tag, query=p['request']['queryString'], hits=len(records), file_key=key)
            for record in records:
                idx = record['id']
                if idx in articles and any(articles[idx].get(k) != record.get(k)
                                            for k in ('source', 'doi', 'pmcid', 'firstPublicationDate')):
                    raise ValueError(f'Inconsistent search records for {idx}')
                articles[idx] = record
                hits[idx].add(tag)
        elif kind == 'pubmed':
            for a in ET.fromstring(b):
                idx = a.findtext('MedlineCitation/PMID')
                if not idx or idx in med:
                    raise ValueError('Missing or duplicate PMID')
                med[idx], where[idx] = a, key
        elif kind == 'preprint':
            p = json.loads(b)
            for a in p['resultList']['result']:
                idx = a['id']
                if a['source'] != 'PPR' or idx in ppr:
                    raise ValueError('Invalid preprint record')
                ppr[idx], where[idx] = a, key
        elif kind == 'fulltext':
            xml[key.split('/')[1]] = r
        else:
            raise ValueError(f'Unknown input kind {kind}')
    if not IDENTIFIERS_ONLY <= set(articles):
        raise ValueError('Inconsistent exclusion set')
    for source, ids in [('MED', med), ('PPR', ppr)]:
        missing = {i for i, a in articles.items() if a['source'] == source} - set(ids)
        if missing:
            raise ValueError(f'Missing details for {len(missing)} {source} records')
    return articles, med, ppr, pages, hits, where, xml


def strings(node, pattern):
    return [''.join(t.itertext()) for t in node.findall(pattern)]


def plain(value):
    return re.sub(r'\s+', ' ', re.sub('<[^>]*>', '', html.unescape(value or ''))).strip()


def doi(m):
    return next((a.text.strip().lower() for a in m.findall('PubmedData/ArticleIdList/ArticleId')
                 if a.get('IdType') == 'doi' and a.text), '')


def find_mentions(evidence, idx, field, parts):
    for part in parts:
        for obj in ACCESSION.findall(part):
            item = re.sub(r'\s+', '', obj.upper())
            if item.startswith('NCT'):
                item = 'NCT' + item[-8:]
            if item.startswith('PHS'):
                item = 'phs' + item[3:]
            if item.startswith('10.'):
                item = item.lower()
            evidence[idx, item].add(field)


def fulltext(cache, r, record, evidence):
    doc = ET.fromstring(read(cache, r, False))
    ids = {a.get('pub-id-type'): (a.text or '').strip() for a in doc.findall('front/article-meta/article-id')}
    lic = ' '.join(strings(doc, './/permissions/license'))
    match = re.search(r'creativecommons.org/licenses/(by)/([0-9.]+)/?', lic, re.I)
    if not match or (match[1].lower() + '-' + match[2].rstrip('.')) != r['article_terms']:
        raise ValueError('Recheck article license')
    if record['pmcid'] not in (ids.get('pmcid'), 'PMC' + ids.get('pmc', '')):
        raise ValueError('PMCID mismatch')
    if record.get('doi') and ids.get('doi','').lower() != record['doi'].lower():
        raise ValueError('Article DOI mismatch')
    idx = record['id']
    find_mentions(evidence, idx, 'article_xml', doc.itertext())
    find_mentions(evidence, idx, 'references', strings(doc, './/ref-list'))
    for s in doc.findall('.//sec'):
        title = ' '.join(strings(s,'title')).lower()
        if s.get('sec-type') == 'data-availability' or re.search(r'data.{0,22}availabil|availability of data', title):
            find_mentions(evidence, idx, 'availability_section', s.itertext())
    for s in doc.findall('.//custom-meta'):
        if 'data availab' in ' '.join(strings(s,'meta-name')).lower():
            find_mentions(evidence, idx, 'availability_section', s.itertext())


def related(idx, med, ppr):
    if idx in med:
        for v in med[idx].findall('MedlineCitation/CommentsCorrectionsList/CommentsCorrections'):
            kind = v.get('RefType')
            if kind not in RELATIONS:
                continue
            other = v.findtext('PMID')
            if other:
                yield kind, 'pubmed', other, doi(med[other])
            else:
                label = v.findtext('RefSource', '')
                if not re.fullmatch(r'doi:\s*10\.\S+', label, flags=re.I):
                    raise ValueError('Unresolved PubMed link without a PMID')
                yield kind, 'pubmed', '', label.split(':', 1)[1].strip().lower()
    if idx in ppr:
        for v in ppr[idx].get('commentCorrectionList',{}).get('commentCorrection',[]):
            if v.get('type') == 'Preprint of' and v['source'] == 'MED':
                other = v['id']
                yield 'PreprintOf', PREPRINT[v['note']], other, doi(med[other])
        versions = ppr[idx].get('versionList', {}).get('version',[])
        levels = {v['id']: v['versionNumber'] for v in versions}
        for other, level in levels.items():
            if level < levels[idx]:
                yield 'LaterVersionOf', 'version_list', other, ppr.get(other, {}).get('doi', '').lower()


def provider(idx):
    if idx.startswith('PPR'):
        return 'PPR'
    return 'AGR' if idx.startswith('IND') else 'MED'


def citation(idx):
    return provider(idx) + '-' + idx


def article_url(idx):
    return 'https://europepmc.org/article/' + provider(idx) + '/' + idx


def pubmed_types(m):
    return strings(m, 'MedlineCitation/Article/PublicationTypeList/PublicationType')


def run(cache, root, out, fetch):
    out.mkdir(parents=True, exist_ok=True)
    manifest = rows(root/'literature-inputs.tsv')
    articles, med, ppr, pages, hits, where, xml = parse_sources(cache, manifest, fetch)
    screen, edges, evidence = [], [], defaultdict(set)
    used = set()
    for idx, r in sorted(articles.items()):
        if provider(idx) != r['source']:
            raise ValueError(f'Unexpected source {idx}')
        sk = citation(idx)
        flags = set()
        record_types = []
        abstract, title, bank = [], [], []
        link_key = ''
        if idx in med:
            m = med[idx]
            record_types = pubmed_types(m)
            abstract = strings(m, 'MedlineCitation/Article/Abstract/AbstractText')
            title = strings(m, 'MedlineCitation/Article/ArticleTitle')
            bank = strings(m, 'MedlineCitation/Article/DataBankList/DataBank/AccessionNumberList/AccessionNumber')
            for pub_type, key in [('Retraction Notice', 'retraction_notice'), ('Published Erratum', 'correction_notice'),
                                  ('Retracted Publication','retracted'), ('Expression of Concern','concern_notice')]:
                if pub_type in record_types:
                    flags.add(key)
        if idx in ppr:
            record_types = ['Preprint']
            title = [plain(ppr[idx].get('title'))]
            abstract = [plain(ppr[idx]['abstractText'])] if ppr[idx].get('abstractText') else []
        for rel, method, other, other_doi in related(idx, med, ppr):
            if rel in ('ErratumIn', 'RetractionIn', 'ExpressionOfConcernIn'):
                flags.add({'ErratumIn': 'has_correction', 'RetractionIn': 'retracted',
                           'ExpressionOfConcernIn': 'has_concern'}[rel])
            if rel == 'PreprintOf':
                link_key = method
            edges.append(dict(publication=sk, relation=rel, linkage=method, related_key=citation(other) if other else '',
                              related_doi=other_doi, in_search=int(other in articles), related_file=where.get(other, ''),
                              related_types=' | '.join(pubmed_types(med[other])) if other in med else
                              'Preprint' if other in ppr else '',
                              related_url=article_url(other) if other else 'https://doi.org/' + other_doi))
        keep = idx not in IDENTIFIERS_ONLY
        xml_source = xml.get(r.get('pmcid')) if keep else None
        if keep:
            find_mentions(evidence, idx, 'title_abstract', title + abstract)
            find_mentions(evidence, idx, 'databank', bank)
            if xml_source:
                fulltext(cache, xml_source, r, evidence)
                used.add(r['pmcid'])
        screen.append(dict(publication=sk, source=r['source'], source_id=idx,
                           doi=r.get('doi', '').lower(), pmcid=r.get('pmcid',''),
                           first_publication=r['firstPublicationDate'], issue_year=r['pubYear'],
                           searches=' | '.join(sorted(hits[idx])), screen='discovery' if keep else 'identifier_only',
                           publication_types=' | '.join(record_types), notice_flags=' | '.join(sorted(flags)),
                           preprint_link=link_key, abstract_checked=int(keep and bool(abstract)),
                           lookup_file=where.get(idx,''), xml_file=xml_source['file_key'] if xml_source else '',
                           source_url=article_url(idx)))
    if used != xml.keys():
        raise ValueError('Unlinked full text')
    refs = defaultdict(set)
    for r in rows(root/'registry-references.tsv'):
        if r['pmid'] in articles and r['pmid'] not in IDENTIFIERS_ONLY:
            refs[r['pmid'],r['nct']].add(r['reference_type'])
    trials, archives = [], []
    for idx, code in sorted(evidence.keys() | refs.keys()):
        fields = evidence[idx, code]
        common = dict(publication=citation(idx), title_abstract=int('title_abstract' in fields),
                      databank=int('databank' in fields), article_xml=int('article_xml' in fields),
                      availability_section=int('availability_section' in fields),
                      in_bibliography=int('references' in fields))
        if code.startswith('NCT'):
            types = ' | '.join(sorted(refs[idx, code]))
            trials.append(dict(**common, nct=code, registry_roles=types, direction='both' if fields and types
                               else 'registry_only' if types else 'publication_only'))
        else:
            archives.append(dict(**common, archive_id=code))
    save(out/'literature-searches.tsv', [pages[k] for k in sorted(pages)])
    save(out/'literature-screen.tsv', screen)
    save(out/'literature-relationships.tsv', sorted(edges, key=lambda v: tuple(v.values())))
    save(out/'literature-archives.tsv', archives)
    save(out/'literature-registrations.tsv', trials)
    print('Notice flags', Counter(r['notice_flags'] for r in screen))
    print('Relationships', Counter((r['relation'], r['linkage']) for r in edges))
    print('Registrations', Counter(r['direction'] for r in trials))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--sources', type=Path, required=True,
                        help='Directory with literature-inputs.tsv and registry-references.tsv')
    parser.add_argument('--fetch', action='store_true', help='Try to retrieve missing originals, requiring exact checksums')
    args = parser.parse_args()
    run(args.cache, args.sources, args.out, args.fetch)
