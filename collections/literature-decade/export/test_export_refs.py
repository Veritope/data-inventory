import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from export_refs import export


class ExportTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.base = Path(folder.name)
        self.source = self.base / "test.jsonl.gz"
        self.row = dict(id="test:1", date="2024-02-29", title='École "A", east',
                        authors=["García, A", "Example Group"], topics=["Archive", "East"],
                        journal="Synthetic", url="https://example.org/", status="candidate")

    def save(self, *rows):
        with gzip.open(self.source, "wt", encoding="utf-8") as out:
            for row in rows:
                print(json.dumps(row), file=out)

    def test_csv_and_terms(self):
        self.save(self.row, dict(self.row, id="test:2", title="West"))
        out = self.base / "refs.csv"
        self.assertEqual(export(self.source, out, ["ÉCOLE", "garcía"]), 1)
        with out.open(encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(rows[0]["title"], self.row["title"])
        self.assertEqual(rows[0]["doi"], "")
        self.assertEqual(export(self.source, out, ["status"]), 0)

    def test_formula_text(self):
        self.save(*(dict(self.row, title="\t\ufeff" + sign + "1") for sign in "=+-@＝"))
        out = self.base / "refs.csv"
        self.assertEqual(export(self.source, out), 5)
        with out.open(encoding="utf-8", newline="") as f:
            self.assertTrue(all(r["title"].startswith("'") for r in csv.DictReader(f)))

    def test_ris_tags(self):
        self.save(dict(self.row, title="A\r\nER  - \u2028TY  - BAD\0", doi="10.1234/example"))
        out = self.base / "refs.ris"
        self.assertEqual(export(self.source, out), 1)
        lines = out.read_text(encoding="utf-8").splitlines()
        self.assertEqual([s[:2] for s in lines if s],
                         "TY ID TI AU AU T2 PY DA DO UR KW KW N1 ER".split())
        self.assertIn("DA  - 2024/02/29", lines)
        self.assertIn("AU  - García, A", lines)
        self.assertNotIn("\0", "".join(lines))

    def test_bad_record_keeps_previous_export(self):
        out = self.base / "refs.ris"
        out.write_text("prior")
        self.save(self.row, dict(self.row, authors="not a list"))
        with self.assertRaisesRegex(ValueError, "line 2"):
            export(self.source, out)
        self.assertEqual(out.read_text(), "prior")
        self.assertEqual(len(list(self.base.iterdir())), 2)
