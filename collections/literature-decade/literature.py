"""Optional open article metadata pass. Retain only term occurrences and provenance."""
import concurrent.futures as cf
import hashlib
import html
import json
import re
import time
import threading
from urllib.error import HTTPError
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.request import urlopen

SOFTWARE = 'FlowJo|GraphPad Prism|Prism|ROSALIND|nSolver|ImageJ|QuPath|ImageScope|Fiji|Cell Ranger|Seurat|Scanpy|Harmony|DESeq2|edgeR|limma|ggplot2|RStudio|SAS|SPSS|Stata|MATLAB|scikit-learn|PyTorch|TensorFlow|Bioconductor|pandas|NumPy|SciPy|survival package|survminer|REDCap|Cytoscape|STRING database|GSEA|fgsea|Monocle|SingleR|STAR aligner|Salmon|Kallisto|MaxQuant|FragPipe|Skyline|Spectronaut|DIA-NN|PEAKS Studio|Proteome Discoverer|OpenMS|MHCquant|MSFragger|MSstats|MHCflurry|NetMHCpan|pVACtools|MixMHCpred|arcasHLA|AlphaFold|CIBERSORT|CIBERSORTx|GeoMx|FACSDiva|IncuCyte|VOSviewer|GPT-4o|Claude 3.7|Gemini 2.5 Pro|GitHub'
METHODS = 'flow cytometry|mass cytometry|RNA-seq|RNA sequencing|single-cell RNA sequencing|scRNA-seq|single-nucleus RNA sequencing|spatial transcriptomics|immunohistochemistry|immunofluorescence|mass spectrometry|immunopeptidomics|whole-exome sequencing|whole-genome sequencing|proteogenomics|meta-analysis|systematic review|prospective cohort|retrospective cohort|randomized trial|Kaplan-Meier|Cox regression|external validation|cross-validation|machine learning|deep learning|logistic regression|digital pathology|single-cell transcriptomics|NanoString|reporting guidelines'
RESOURCES = 'TCGA|The Cancer Genome Atlas|GTEx|Human Protein Atlas|CPTAC|Immune Epitope Database|IEDB|TESLA consortium|Human Cell Atlas|HLA Ligand Atlas|ICDC|Canine Comparative Oncology and Genomics Consortium|COSMIC database|GDC portal|cBioPortal|SysteMHC Atlas'
ACCESSIONS = re.compile(r'\b(?:GSE\d{3,9}|PXD\d{6}|PRJ[NDE][AB]\d+|E-MTAB-\d+|NCT\d{8}|VCT\d{8})\b')
compiled = {}
for field, terms in [('software', SOFTWARE), ('methods', METHODS), ('resources', RESOURCES)]:
    names = {s.casefold(): s for s in terms.split('|')}
    compiled[field] = (names, re.compile(r'(?<!\w)(?:' + '|'.join(re.escape(s) for s in names) + r')(?!\w)', re.I))


def mentions(text):
    result = {'accessions': sorted(set(ACCESSIONS.findall(text)))}
    for field, (names, pattern) in compiled.items():
        result[field] = sorted({names[m.casefold()] for m in pattern.findall(text)})
    return {k: v for k, v in result.items() if v}


def extract(root):
    result = {}
    for sec in root.findall('.//body//sec') + root.findall('.//back//sec') + root.findall('.//floats-group//sec'):
        heading = ''.join(sec.findtext('title', '')).strip().lower()
        method = sec.get('sec-type') == 'methods' or re.search(r'\b(methods|materials and methods|statistical analysis|statistical analyses|data analysis|bioinformatics analysis)\b', heading)
        data = re.search(r'availability|data sharing|data access|deposition|code sharing', heading)
        if data or method:
            key = 'availability' if data else 'methods'
            result.setdefault(key, []).extend(' '.join(p.itertext()) for p in sec.iter('p'))
    # Reference titles are isolated from the article body and are not evidence of use.
    result['reference_titles'] = [' '.join(n.itertext()) for n in root.findall('.//ref-list//article-title')]
    return {k: mentions(' '.join(v)) for k, v in result.items() if v}


pause = threading.Event()


def fetch(pmc):
    path = Path('screen', pmc + '.json')
    if path.exists():
        return
    url = f'https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml'
    try:
        with urlopen(url, timeout=25) as r:
            raw = r.read(12000000)
        root = ET.fromstring(raw)
        ids = [n.text for n in root.findall('front/article-meta/article-id')]
        if pmc not in ids and pmc[3:] not in ids:
            raise ValueError('id mismatch')
        signal = dict(xml=url, sha256=hashlib.sha256(raw).hexdigest(), sections=extract(root))
        path.write_text(json.dumps(signal))
    except (OSError, ValueError, ET.ParseError) as exc:
        print(pmc, str(exc)[:70], flush=True)
        if isinstance(exc, HTTPError) and exc.code in (429, 503):
            pause.set()


if __name__ == '__main__':
    Path('screen').mkdir(exist_ok=True)
    ids = {}
    for path in sorted(Path().glob('*-[0-9]*.json')):
        for x in json.loads(path.read_bytes())['resultList']['result']:
            if x.get('pmcid') and x.get('license') in ('cc by', 'cc0'):
                ids[x['pmcid']] = x['firstPublicationDate']
    with cf.ThreadPoolExecutor(5) as pool:
        for pmc in sorted(ids, key=ids.get, reverse=True):
            if not Path('screen', pmc + '.json').exists():
                if pause.is_set():
                    time.sleep(60)
                    pause.clear()
                pool.submit(fetch, pmc)
                time.sleep(.34)
