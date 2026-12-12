import json
import unittest
from unittest.mock import patch

import verify


class Metadata(unittest.TestCase):
    def test_report_corresponds_to_catalog(self):
        assets = json.loads((verify.HERE / "checked.json").read_text())["assets"]
        expected = [(paper["id"], asset["url"]) for paper in json.loads(verify.SOURCE.read_text())["records"]
                    for asset in paper["assets"] if asset["kind"] in ("software", "dataset")]
        self.assertEqual([(x["study"], x["url"]) for x in assets], expected)

    @patch.object(verify, "urlopen")
    def test_mismatched_repository(self, fetch):
        asset = dict(name="public/example", kind="software", url="https://github.com/public/example",
                     license="unknown")
        fetch.return_value.__enter__.return_value.read.return_value = json.dumps(
            dict(full_name="public/wrong", private=False, archived=False, pushed_at=None))
        self.assertFalse(verify.review(asset)["metadata_verified"])
        asset["url"] = "https://other.com/test"
        self.assertFalse(verify.review(asset)["metadata_verified"])
        self.assertEqual(fetch.call_count, 1)

    def test_unknown_rights(self):
        _, fields = verify.inspect("github", "owner/project", json.dumps(dict(
            full_name="owner/project", private=False, archived=False, pushed_at=None,
            license={"spdx_id": "NOASSERTION"})))
        self.assertIsNone(fields["license_id"])

    def test_geo_uses_provider_taxon(self):
        _, fields = verify.inspect("geo", "GSE1", json.dumps({"result": {"uids": ["1"], "1": {
            "accession": "GSE1", "title": "Human study", "taxon": "Mus musculus"}}}))
        self.assertEqual(fields["taxon"], "Mus musculus")
