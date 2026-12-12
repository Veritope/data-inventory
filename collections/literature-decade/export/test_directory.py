import json
import tempfile
import unittest
from pathlib import Path

from directory import build


class DirectoryTests(unittest.TestCase):
    def test_embedded_metadata(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / 'directory.html'
            build(output)
            data = output.read_text(encoding='utf-8').split('id="data">', 1)[1].split('</script>', 1)[0]
            self.assertNotIn('<', data)
            papers, leads, coverage = json.loads(data)
            ids = {r['id'] for r in papers}
            self.assertEqual(len(ids), sum(coverage['years'].values()))
            self.assertTrue(leads)
            self.assertTrue(all(row[0] in ids for row in leads))
