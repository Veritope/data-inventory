import unittest
import xml.etree.ElementTree as ET
from literature import extract, mentions
from build import institution, record


class Extraction(unittest.TestCase):
    def test_reference_does_not_imply_use(self):
        article = ET.fromstring('<article><body><sec sec-type="methods"><p>With <i>Seurat</i>.</p></sec>'
                                '<sec><title>Data availability</title><p>GSE238110</p></sec></body>'
                                '<back><ref-list><ref><article-title>Scanpy</article-title></ref></ref-list></back></article>')
        terms = extract(article)
        self.assertEqual(terms['methods']['software'], ['Seurat'])
        self.assertEqual(terms['availability']['accessions'], ['GSE238110'])
        self.assertEqual(terms['reference_titles']['software'], ['Scanpy'])

    def test_minimal_citation(self):
        row = record(dict(source='MED', id='1', title='Study in dogs', firstPublicationDate='2021-01-01'))
        self.assertEqual(row['authors'], [])
        self.assertFalse(row['abstract'])
        self.assertEqual(row['id'], 'MED:1')

    def test_affiliation_fragment(self):
        self.assertEqual(institution('Example University, Author@example.edu'), 'Example University')
        self.assertFalse(institution('Example University contact@example.edu'))

    def test_exact_terms(self):
        self.assertNotIn('software', mentions('prismatic'))
        self.assertEqual(mentions('FlowJo and flowjo')['software'], ['FlowJo'])
