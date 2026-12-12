import datetime as dt
import json
import unittest
from unittest.mock import patch

from scripts import review_references as ref


class References(unittest.TestCase):
    def setUp(self):
        self.doc = json.loads(ref.COLLECTION.read_text())
        self.day = max(dt.date.fromisoformat(r["checked"]) for r in self.doc["records"])
        self.catalog = {r["id"]: r["landing_url"] for r in json.loads((ref.ROOT / "index.json").read_text())}

    def test_review_and_overlap(self):
        result = ref.check(self.doc, self.catalog, self.day + dt.timedelta(days=30))
        self.assertEqual(len(result["review_due"]), len(self.doc["records"]))
        self.assertEqual(len(result["possible_overlap"]["cohort:tesla"]), 2)

    def test_bad_link_and_duplicate(self):
        with self.assertRaises(ValueError):
            ref.check(self.doc, {}, self.day)
        self.doc["records"].append(self.doc["records"][0])
        with self.assertRaises(ValueError):
            ref.check(self.doc, self.catalog, self.day)

    @patch.object(ref, "fetch", side_effect=TimeoutError("timeout"))
    def test_fetch_failure_is_visible(self, fetch):
        result = ref.watch(self.doc["records"], self.day)
        self.assertIn("publications", result["errors"])
        self.assertGreater(len(result["errors"]), 1)


class DecadeRelease(unittest.TestCase):
    def test_snapshot_and_interfaces(self):
        import subprocess
        import sys
        path = ref.ROOT / "collections/literature-decade"
        subprocess.run([sys.executable, "-B", "audit.py"], cwd=path, check=True)
        for folder in (".", "access", "export"):
            subprocess.run([sys.executable, "-B", "-m", "unittest", "discover", "-s", folder],
                           cwd=path, check=True)
