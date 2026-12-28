"""Validate the PXD069736 and Zenodo 16897791 V47 crosswalk. Python 3.10+, offline.

Use --zip PATH --pride DIR to recompute all precursor matches from the public
files after downloading them separately. Add --mzid for the sequence check.
No raw spectra or individual peptide assignments are written to disk.
"""
import argparse
import csv
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path
from xml.parsers import expat
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ZIPSHA = '5c1e504fa93292a5567ffe34ad36fb164cd748e56c4e7078cd65080313308801'
MEMBER = 'V47/orfanage/hybrid_percolator.tsv'
PRIDE = 'https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/07/PXD069736/'
MASS = dict(zip('ARNDCEQGHILKMFPSTWYV', [
    71.037113805, 156.101111050, 114.042927470, 115.026943065, 103.009184505,
    129.042593135, 128.058577540, 57.021463735, 137.058911875, 113.084063975,
    113.084063975, 128.094963015, 131.040484645, 147.068413945, 97.052763875,
    87.032028435, 101.047678505, 186.079312980, 163.063328575, 99.068413945]))
MASS['C'] += 57.021464
MASS['K'] += 229.162932
PROTON = 1.007276466621
GROUPS = set(range(1, 13))


def check(cond, note):
    if not cond:
        raise ValueError(note)


def digest(file):
    h = hashlib.sha256()
    with file.open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def table(name):
    with (HERE / name).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def controls(path):
    check(digest(path) == ZIPSHA, 'Expected original V47.zip')
    scans = defaultdict(lambda: defaultdict(set))
    with ZipFile(path) as archive, archive.open(MEMBER) as f:
        check(next(f).startswith(b'PSMId\tscore\tq-value\t'), MEMBER)
        for line in f:
            item, _, q, _, peptide, _ = line.decode().rstrip().split('\t', 5)
            group, scan, z, _ = item.split('_')
            seq = peptide[2:-2]
            if float(q) <= .01 and 7 <= len(seq) <= 45 and all(a in MASS for a in seq):
                scans[int(group.removeprefix('file'))][int(scan)].add((int(z), seq))
    check(set(scans) == GROUPS, 'Unexpected group count')
    return {g: {i: (z, s, 18.010564684 + 229.162932 + sum(MASS[a] for a in s))
                for i, entries in v.items() if len(entries) == 1 for z, s in entries}
            for g, v in scans.items()}


def read_xml(path, mzid=False):
    # Discard profile data. mzXML nested scans require a stack.
    parser = expat.ParserCreate()
    stack, parents, parts = [], [], []
    spectra, hits = {}, defaultdict(set)
    scan = None
    precursor = False
    charge = None

    def start(name, attrs):
        nonlocal scan, precursor, charge
        if mzid:
            if name == 'SpectrumIdentificationResult':
                scan = int(attrs['spectrumID'])
            if name == 'SpectrumIdentificationItem':
                item = attrs['peptide_ref']
                if item.endswith(';') and all(x in MASS for x in item[:-1]):
                    hits[scan, int(attrs['chargeState'])].add(item[:-1])
        elif name == 'parentFile':
            parents.append(attrs['fileName'].split('/')[-1])
        elif name == 'scan':
            stack.append((int(attrs['num']), int(attrs['msLevel'])))
        elif name == 'precursorMz' and stack[-1][1] == 2:
            parts.clear()
            precursor = True
            charge = int(attrs.get('precursorCharge', 0))

    def data(s):
        if precursor:
            parts.append(s)

    def end(name):
        nonlocal precursor
        if name == 'precursorMz' and precursor:
            sid = stack[-1][0]
            check(sid not in spectra, sid)
            spectra[sid] = (charge, float(''.join(parts)))
            precursor = False
        if name == 'scan' and not mzid:
            stack.pop()

    parser.StartElementHandler = start
    parser.CharacterDataHandler = data
    parser.EndElementHandler = end
    with path.open('rb') as f:
        parser.ParseFile(f)
    if mzid:
        return hits
    check(len(parents) == 1 and spectra and not stack, path.name)
    return parents[0], spectra


def compare(spectra, candidates, sequences=None):
    counts = {}
    for g, psms in candidates.items():
        c = Counter()
        for scan, (z, seq, mass) in psms.items():
            label = 'odd' if scan % 2 else 'even'
            c[label + '_n'] += 1
            if sequences is not None and seq in sequences.get((scan, z), ()):
                c['comet'] += 1
            for off, key in [(0, label), (-1, 'minus_one'), (1, 'plus_one')]:
                observed, mz = spectra.get(scan + off, (-1, 0))
                if observed != z:
                    continue
                if not off:
                    c['charge'] += 1
                ppm = min(abs((((mz - PROTON) * z - i * 1.0033548378) / mass - 1)
                              * 1e6) for i in (0, 1, 2))
                c[key] += ppm <= 25
        c['pass'] = c['even'] + c['odd']
        counts[g] = c
    return counts


def audit(row, candidates, parent, spectra, sequences=None):
    k, g = int(row['pride']), int(row['zenodo'])
    check(parent == row['parent'] and len(spectra) == int(row['ms2']), k)
    scores = compare(spectra, candidates, sequences)
    for field, expected in scores[g].items():
        check(expected == int(row[field]), (k, field, expected))
    for field in ['even', 'odd'] + (['comet'] if sequences is not None else []):
        check(max(scores[h][field] for h in GROUPS - {g}) == int(row['other_' + field])
              < scores[g][field], (k, field))
    check(max(scores[h]['pass'] for h in GROUPS - {g}) == int(row['other_best']), k)
    check(scores[k]['pass'] == int(row['same_number']), k)
    if sequences is not None:
        check(scores[k]['comet'] == int(row['same_comet']), k)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zip', type=Path)
    parser.add_argument('--pride', type=Path)
    parser.add_argument('--mzid', action='store_true')
    args = parser.parse_args()
    if bool(args.zip) != bool(args.pride) or (args.mzid and not args.zip):
        parser.error('Use --zip with --pride for local data validation')
    mapping = table('neuron-fractions.tsv')
    sources = table('neuron-files.tsv')
    check(len(mapping) == len({r['parent'] for r in mapping}) == 12, 'Bad fraction labels')
    check(len(sources) == len({r['file'] for r in sources}) == 24, 'Bad file count')
    for field in ['pride', 'zenodo']:
        check(set(int(r[field]) for r in mapping) == GROUPS, field)
    files = {r['file']: r for r in sources}
    for r in sources:
        check(r['url'] == PRIDE + r['file'] and int(r['bytes']) > 0, r['file'])
        check(len(bytes.fromhex(r['sha256'])) == 32, r['file'])
    total = Counter()
    candidates = controls(args.zip) if args.zip else None
    for row in mapping:
        k = int(row['pride'])
        c = {key: int(x) for key, x in row.items() if key != 'parent'}
        for kind in ['mzXML', 'mzid']:
            file = f'file{k}.{kind}'
            rec = files[file]
            check(rec['kind'] == kind and int(rec['pride']) == k, file)
            if args.pride and (kind == 'mzXML' or args.mzid):
                path = args.pride / file
                check(path.stat().st_size == int(rec['bytes']) and
                      digest(path) == rec['sha256'], file)
        for p in ['even', 'odd']:
            check(c[p + '_n'] >= c[p] >= max(200, 20 * c['other_' + p]), k)
        check(c['pass'] == c['even'] + c['odd'] <= c['charge'] ==
              c['even_n'] + c['odd_n'] <= c['ms2'], k)
        check(c['other_best'] >= c['same_number'] and
              c['charge'] >= c['comet'] > c['other_comet'] >= c['same_comet'], k)
        if candidates is not None:
            parent, spectra = read_xml(args.pride / f'file{k}.mzXML')
            sequences = read_xml(args.pride / f'file{k}.mzid', True) if args.mzid else None
            audit(row, candidates, parent, spectra, sequences)
        total.update(c)
    check((total['ms2'], total['pass'], total['charge'], total['same_number']) ==
          (568777, 61122, 61123, 16), 'Unexpected totals')
    mode = 'tables' if not args.zip else 'tables and local spectra'
    print(f"Verified {mode} for 12 fractions. {total['pass']:,} precursor matches, "
          f"{total['comet']:,} exact search matches in the crosswalk.")


if __name__ == '__main__':
    main()
