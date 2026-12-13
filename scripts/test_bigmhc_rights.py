"""Offline check of the BigMHC entry and generated rights metadata."""
import csv
import json
from pathlib import Path
import unittest

import yaml


ROOT = Path(__file__).resolve().parents[1]
KEY = "bigmhc-training-data"


def entry(rows):
    item, = [row for row in rows if row["id"] == KEY]
    return item


class BigMhcRights(unittest.TestCase):
    def test_dataset_and_software_are_scoped_separately(self):
        item = entry(yaml.safe_load((ROOT / "catalog/mhc-binding.yaml").read_text()))
        self.assertEqual(item["license"], "CC BY 4.0 (Mendeley dataset v4 only)")
        self.assertEqual(item["access"], "open")
        self.assertIn("10.17632/dvmz6pkzvb.4", item["provenance"]["key_refs"])
        self.assertIn("10.5281/zenodo.8023523", item["provenance"]["key_refs"])
        for text in ("BigMHC Academic License", "personal nonprofit use",
                     "Commercial use requires a separate license",
                     "9d84a3b4da77c9253ac90ff8cb629274003b90fd/LICENSE"):
            self.assertIn(text, item["caveats"])
        self.assertNotIn("MIT", json.dumps(item))

    def test_generated_views_preserve_open_dataset(self):
        original = entry(yaml.safe_load((ROOT / "catalog/mhc-binding.yaml").read_text()))
        item = entry(json.loads((ROOT / "index.json").read_text()))
        for field in ("license", "license_url", "caveats", "agent_access"):
            self.assertEqual(item[field], original[field])
        self.assertIs(item["open_access"], True)
        self.assertIs(item["commercial_use"], True)
        with (ROOT / "index.csv").open(newline="") as stream:
            row = entry(csv.DictReader(stream))
        self.assertEqual(row["license"], original["license"])
        self.assertEqual(row["commercial_use"], "True")
        for filename in ("by-category.md", "by-program.md"):
            lines = [line for line in (ROOT / filename).read_text().splitlines()
                     if original["landing_url"] in line]
            self.assertTrue(lines)
            self.assertTrue(all(original["license"] in line for line in lines))


if __name__ == "__main__":
    unittest.main()
