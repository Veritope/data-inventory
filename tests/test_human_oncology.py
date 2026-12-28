"""Check the reviewed human-oncology collection against the live local index."""
import csv
from collections import Counter, defaultdict
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import unittest
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
COLLECTION = ROOT / "collections" / "human-oncology"
INDEX = {r["id"]: r for r in json.loads((ROOT / "index.json").read_text(encoding="utf-8"))}
CANONICAL = ("landing_url", "download_url", "api", "license_url")


def rows(name):
    with (COLLECTION / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class HumanOncology(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.added = {r["catalog_id"] for r in rows("datasets")}

    def test_catalog_links_and_unique_rows(self):
        self.assertEqual(len(self.added), len(rows("datasets")))
        for path in COLLECTION.glob("*.tsv"):
            data = rows(path.stem)
            self.assertTrue(data, path.name)
            self.assertEqual(len(data), len({tuple(r.values()) for r in data}), path.name)
            for r in data:
                self.assertNotIn(None, r)
                self.assertNotIn(None, r.values())
                for k in ("catalog_id", "left_id", "right_id"):
                    if r.get(k):
                        self.assertIn(r[k], INDEX, path.name)
                for name, val in r.items():
                    if name.endswith("sha256") and val:
                        self.assertRegex(val, r"^[a-f0-9]{64}$")
                    if name.endswith("url") and val:
                        link = urlsplit(val)
                        self.assertEqual(link.scheme, "https")
                        self.assertTrue(link.hostname and not link.username)
        for r in rows("datasets"):
            source = INDEX[r["catalog_id"]]
            self.assertEqual(r["category"], source["category"])
            self.assertIn(r["commercial_flag"], ["permissive", "restricted", "review"])
            self.assertEqual(r["commercial_flag"] == "permissive",
                             r["source_license"] in {"CC0 1.0", "CC BY 4.0"})

    def test_endpoint_receipts(self):
        endpoints = rows("endpoint-checks")
        keys = [(r["catalog_id"], r["field"]) for r in endpoints]
        self.assertEqual(len(keys), len(set(keys)))
        self.assertEqual(set(keys), {(i, f) for i in self.added for f in CANONICAL if INDEX[i].get(f)})
        for r in endpoints + rows("supporting-checks"):
            self.assertIn(r["catalog_id"], self.added)
            if r["field"] != "supporting":
                url = INDEX[r["catalog_id"]][r["field"]]
                self.assertEqual(r["url_sha256"], hashlib.sha256(url.encode()).hexdigest(),
                                 (r["catalog_id"], r["field"]))
            datetime.strptime(r["checked_utc"], "%Y-%m-%dT%H:%M:%SZ")
            self.assertGreater(int(r["checked_bytes"]), 0)
            if r["http_status"] == "206":
                match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", r["content_range"])
                self.assertIsNotNone(match)
                start, stop, total = map(int, match.groups())
                self.assertLess(stop, total)
                self.assertEqual(stop - start + 1, int(r["checked_bytes"]))
            else:
                self.assertEqual(r["http_status"], "200")
                self.assertFalse(r["content_range"])

    def test_gtex_release_files(self):
        items = rows("gtex-files")
        self.assertEqual(len(items), 36)
        self.assertEqual(len({v["url"] for v in items}), len(items))
        self.assertEqual(sum(int(v["bytes"]) for v in items), 99662669770)
        grouped = defaultdict(list)
        for r in items:
            grouped[r["catalog_id"]].append(r)
            self.assertIn(r["object_name"], INDEX[r["catalog_id"]]["accessions"])
            self.assertRegex(r["provider_crc32c"], "^[0-9a-f]{8}$")
            if r["provider_md5"]:
                self.assertRegex(r["provider_md5"], "^[0-9a-f]{32}$")
            self.assertEqual(r["gencode"], {"v10": "v39", "v11": "v47"}[r["release"]])
            if r["verification"] == "full":
                self.assertEqual(r["checked_bytes"], r["bytes"])
                self.assertEqual(r["declared_rows"], r["checked_data_rows"])
                expected = (174, 172) if "laser-capture" in r["catalog_id"] else (68, 68)
                self.assertEqual((int(r["declared_columns"]), int(r["parsed_columns"])), expected)
            else:
                self.assertEqual(r["verification"], "prefix")
                self.assertLess(int(r["checked_bytes"]), int(r["bytes"]))
        self.assertEqual(len(grouped), 22)
        self.assertEqual(sum(r["verification"] == "full" for r in items), 5)
        for key, files in grouped.items():
            self.assertIn(key, self.added)
            self.assertIsNone(INDEX[key]["commercial_use"])
            self.assertEqual(INDEX[key]["size_bytes"], sum(int(r["bytes"]) for r in files))
            self.assertEqual([r["url"] for r in files if r["role"] == "primary"],
                             [INDEX[key]["download_url"]])

    def test_gtex_gene_coverage(self):
        rows_by_feature = rows("gtex-annotations")
        sources = {r["url"] for r in rows("gtex-api-checks")}
        self.assertEqual(len(rows_by_feature), 24)
        self.assertEqual(sum(int(r["gene_medians_matched"] or 0) for r in rows_by_feature), 324)
        x_junctions = {}
        for r in rows_by_feature:
            self.assertIn(r["url"], sources)
            count = int(r["unique_pairs"])
            self.assertEqual(count, int(r["tissue_groups"]) * int(r["distinct_features"]))
            self.assertEqual(count + int(r["duplicate_rows"]), int(r["raw_rows"]))
            self.assertLessEqual(int(r["positive_medians"]), count)
            if r["level"] == "junction" and r["chromosome"] == "chrX":
                x_junctions[r["gene_id"]] = int(r["distinct_features"])
            if r["level"] == "gene":
                self.assertEqual(int(r["gene_medians_matched"]), 54)
        self.assertEqual(x_junctions, {"ENSG00000289007.1": 11, "ENSG00000289007.3": 34})

    def test_conjecture_links(self):
        pages = rows("conjectures")
        self.assertEqual(len(pages), len({p["conjecture_id"] for p in pages}))
        self.assertEqual(len(pages), 270)
        cites = defaultdict(set)
        pairs = set()
        for r in rows("conjecture-sources"):
            i, k = r["conjecture_id"], r["catalog_id"]
            self.assertNotIn((i, k), pairs)
            pairs.add((i, k))
            kind = r["relationship"]
            self.assertIn(kind, {"cited_accession", "cited_reference", "independent_context",
                                 "same_study_companion", "model_context"})
            self.assertEqual(kind.startswith("cited_"), bool(r["citation_key"]))
            if kind == "cited_accession":
                self.assertIn(r["citation_key"], INDEX[k]["accessions"])
                cites[i].add(k)
        linked = {p["conjecture_id"] for p in pages if p["review_scope"] == "source_linked"}
        self.assertEqual(set(cites), linked)
        self.assertEqual({v for v, _ in pairs}, linked)
        self.assertTrue(all(p["topic"] for p in pages if p["conjecture_id"] in linked))

    def test_duplicates_and_source_coverage(self):
        for r in rows("geo-review"):
            self.assertEqual(r["metadata_columns"], r["sample_records"])
            self.assertIn(r["accession"], INDEX[r["catalog_id"]]["accessions"])
        for r in rows("matrix-checks"):
            self.assertEqual(r["header_aligned"], "yes")
            self.assertEqual(int(r["matrix_entries"]), int(r["sample_columns"]) * int(r["feature_rows"]))
        refs = Counter()
        for r in rows("shared-publications"):
            refs[r["pmid"]] += 1
            known = INDEX[r["catalog_id"]]["provenance"]["key_refs"]
            self.assertIn("pmid:" + r["pmid"], [s.lower().replace(" ", "") for s in known])
        self.assertGreaterEqual(min(refs.values()), 2)
        for r in rows("study-links"):
            self.assertNotEqual(r["left_id"], r["right_id"])
            self.assertEqual(bool(r["matched"]), bool(r["unit"]))
        versions = set()
        for r in rows("single-cell-files"):
            self.assertNotIn(r["version"], versions)
            versions.add(r["version"])
            self.assertTrue(r["url"].endswith("/" + r["version"] + ".h5ad"))
            self.assertLessEqual(int(r["primary_observations"]), int(r["observations"]))
            self.assertLess(int(r["checked_prefix_bytes"]), int(r["asset_bytes"]))
        for r in rows("supplement-files"):
            self.assertEqual(urlsplit(r["url"]).hostname, "pmc-oa-opendata.s3.amazonaws.com")
            self.assertTrue(r["url"].endswith("/" + r["object_name"]))
            self.assertGreater(int(r["bytes"]), 0)

    def test_ena_manifests(self):
        projects = set()
        for r in rows("ena-manifests"):
            self.assertNotIn(r["project"], projects)
            projects.add(r["project"])
            self.assertTrue({r["project"], r["study"]} & set(INDEX[r["catalog_id"]]["accessions"]))
            self.assertEqual(urlsplit(r["manifest_url"]).hostname, "www.ebi.ac.uk")
            self.assertTrue(0 < int(r["runs_with_fastq"]) <= int(r["runs"]))
            self.assertLessEqual(int(r["runs_with_fastq"]), int(r["fastq_objects"]))
            self.assertTrue(0 < int(r["sampled_bytes"]) < int(r["listed_bytes"]))
        self.assertEqual(len(projects), 126)

    def test_full_screen_receipts(self):
        first = {t["conjecture_id"]: t for t in rows("conjectures")}
        second = rows("conjecture-screen")
        self.assertEqual(len(first), len(second))
        self.assertEqual(set(first), {r["conjecture_id"] for r in second})
        for r in second:
            number = r["conjecture_id"]
            self.assertEqual(r["html_sha256"], first[number]["html_sha256"])
            self.assertEqual(r["url"], "https://conjectures.claude.com/genome-gazing/" + number)
            expected = sum(int(r[k]) for k in ("run_ids", "study_ids", "project_ids",
                           "geo_series_ids", "proteomics_ids", "gwas_ids", "dbgap_ids"))
            self.assertEqual(int(r["candidate_ids"]), expected)
        self.assertEqual(sum(int(r["candidate_ids"]) for r in second), 8706)
        self.assertEqual(sum(int(r["candidate_ids"]) > 0 for r in second), 236)

    def test_expression_supplements(self):
        checks = rows("geo-table-checks")
        self.assertEqual(len(checks), 10)
        self.assertEqual(sum(int(t["measurement_positions"]) for t in checks), 9951614)
        receipts = {(r["catalog_id"], r["url_sha256"], r["response_sha256"])
                    for r in rows("endpoint-checks") + rows("supporting-checks") if r["http_status"] == "200"}
        for r in checks:
            self.assertIn(r["accession"], INDEX[r["catalog_id"]]["accessions"])
            self.assertIn((r["catalog_id"], hashlib.sha256(r["url"].encode()).hexdigest(), r["sha256"]), receipts)
            self.assertEqual(int(r["feature_rows"]), int(r["distinct_first_field"]) + int(r["repeated_first_field"]))
            width = int(r["last_measurement"]) - int(r["first_measurement"]) + 1
            self.assertEqual(width, int(r["sample_columns"]))
            self.assertEqual(width * int(r["feature_rows"]), int(r["measurement_positions"]))
            self.assertLessEqual(int(r["last_measurement"]), int(r["column_count"]))
            self.assertTrue(0 <= int(r["noninteger_values"]) <= int(r["measurement_positions"]))
        crc = next(t for t in checks if t["accession"] == "GSE283029")
        self.assertEqual(crc["noninteger_values"], "126369")

    def test_atlas_controlled_study(self):
        study = INDEX["dbgap-braf-crc-phase-two"]
        self.assertEqual(study["access"], "controlled-access")
        self.assertFalse(study["agent_automatable"])
        self.assertFalse(study["open_access"])
        self.assertIsNone(study["commercial_use"])
        self.assertTrue({"phs003178.v1.p1", "PRJNA923099", "PRJNA923100",
                         "SRP477277", "NCT03668431"} <= set(study["accessions"]))
        self.assertNotIn("PRJNA923100", {r["project"] for r in rows("ena-manifests")})

    def test_clinical_counts(self):
        broad = rows("registry-coverage")
        focused = rows("trial-screen")
        reviewed = rows("trial-review")
        self.assertEqual(sum(int(t["studies"]) for t in broad), 8417)
        self.assertEqual(sum(int(t["has_results"]) for t in broad), 1164)
        self.assertEqual(sum(int(t["reviewed"]) for t in broad), len(reviewed))
        ncts = {t["nct"]: t for t in focused}
        self.assertEqual(len(ncts), len(focused))
        self.assertEqual({t["nct"] for t in reviewed}, {t["nct"] for t in focused if t["catalog_id"]})
        for t in focused:
            self.assertEqual(int(t["outcomes"]), sum(int(t[k]) for k in ["posted", "not_posted", "unmarked"]))
        for t in reviewed:
            self.assertIn(t["nct"], INDEX[t["catalog_id"]]["accessions"])
            for k in ("posted", "not_posted", "status", "enrollment_type", "catalog_id"):
                self.assertEqual(t[k], ncts[t["nct"]][k])
            self.assertEqual(t["enrollment_count"], ncts[t["nct"]]["enrolled"])

    def test_gwas_terms(self):
        seen = set()
        for r in rows("gwas-review"):
            k = r["accession"]
            self.assertNotIn(k, seen)
            seen.add(k)
            self.assertTrue(r["study_url"].endswith("/studies/" + k))
            if r["catalog_id"]:
                self.assertIn(k, INDEX[r["catalog_id"]]["accessions"])
            if r["terms"] == "cc0":
                self.assertEqual(r["terms_url"], "https://creativecommons.org/publicdomain/zero/1.0/")
                self.assertRegex(r["provider_md5"], r"^[a-f0-9]{32}$")
                self.assertEqual(urlsplit(r["original_url"]).hostname, "ftp.ebi.ac.uk")
                self.assertIn("/" + k + "/", r["original_url"])
                self.assertEqual(INDEX[r["catalog_id"]]["commercial_use"], True)
                self.assertTrue(r["assembly"])
            else:
                self.assertFalse(r["original_url"] or r["original_bytes"] or r["provider_md5"])
                self.assertIn(r["terms"], {"review_ebi_terms", "review_study_terms", "excluded_for_profit"})


if __name__ == "__main__":
    unittest.main()
