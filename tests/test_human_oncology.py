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

    def test_jiang_manifest_and_label_permutation(self):
        import runpy
        program = runpy.run_path(str(COLLECTION / "reproduce/gse60052.py"))
        files = {v["object_name"]: v for v in rows("jiang-files")}
        self.assertEqual(len(files), 4)
        item = INDEX[program["RECORD"]]
        self.assertIsNone(item["commercial_use"])
        self.assertEqual(item["download_url"], files[program["MATRIX"]]["url"])
        self.assertEqual(item["size_bytes"], int(files[program["MATRIX"]]["bytes"]))
        for name, digest in program["SHA"].items():
            self.assertEqual(files[name]["sha256"], digest)
        cols = rows("jiang-columns")
        self.assertEqual(len(cols), 86)
        for key in ("series_column", "matrix_column"):
            self.assertEqual({int(row[key]) for row in cols}, set(range(2, 88)))
        ordered = {r["series_column"]: r["tissue"] for r in cols}
        for r in cols:
            self.assertEqual(r["positional_tissue"], ordered[r["matrix_column"]])
            self.assertEqual(r["normal_suffix"] == "1", r["tissue"] == "normal")
            self.assertEqual(r["position_matches"] == "1", r["series_column"] == r["matrix_column"])
            self.assertEqual(r["tissue_matches_by_position"] == "1", r["tissue"] == r["positional_tissue"])
        self.assertEqual(Counter((r["tissue"], r["positional_tissue"]) for r in cols),
                         {("tumor", "tumor"): 72, ("normal", "tumor"): 7, ("tumor", "normal"): 7})
        self.assertEqual(sum(int(r["position_matches"]) for r in cols), 5)
        self.assertEqual(sum(int(r["trimmed"]) for r in cols), 85)
        link = program["link"]
        good = link([" b.normal", "a"], ["a", "b"], ["tumor", "normal"])
        self.assertEqual([r["series_column"] for r in good], [3, 2])
        for bad in [["b.normal", "b "], ["a", "b"], ["a", "z.normal"]]:
            with self.assertRaises(ValueError):
                link(bad, ["a", "b"], ["tumor", "normal"])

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

    def test_conjecture_reading_index(self):
        first = {r["conjecture_id"]: r for r in rows("conjectures")}
        topics = rows("conjecture-topics")
        self.assertEqual(len(topics), 270)
        self.assertEqual({r["conjecture_id"] for r in topics}, set(first))
        self.assertEqual(len({r["title_sha256"] for r in topics}), 270)
        self.assertEqual(sum(bool(r["reading_topic"]) for r in topics), 26)
        self.assertEqual({int(r["conjecture_id"]) for r in topics if r["publisher_prefix"]}, {31,32,33,34})
        for r in topics:
            item = first[r["conjecture_id"]]
            self.assertTrue(r["title_systems"] or r["title_themes"] or r["reading_topic"])
            self.assertEqual(bool(r["reading_topic"]), item["review_scope"] != "outside_program_scope")
            self.assertEqual(r["publisher_prefix"] == "Experimentally supported", item["title_check"] == "page_prefix")
            if item["topic"]:
                self.assertEqual(r["reading_topic"], item["topic"])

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

    def test_observational_denominators(self):
        examples = rows("observational-denominators")
        obs = {r["nct"]: r for r in rows("observational-studies")}
        outcomes = {(r["nct"], r["outcome_index"]): r for r in rows("outcome-checks")}
        receipts = {(r["catalog_id"], r["field"]): r for r in rows("endpoint-checks")}
        keys = set()
        for r in examples:
            k, n, i = r["catalog_id"], r["nct"], r["outcome_index"]
            self.assertIn(n, INDEX[k]["accessions"])
            self.assertEqual(obs[n]["status"], r["status"])
            self.assertEqual(obs[n]["last_updated"], r["last_updated"])
            self.assertEqual(r["url"], INDEX[k]["landing_url"])
            self.assertEqual(r["api_sha256"], receipts[k, "api"]["response_sha256"])
            result = outcomes[n, i]
            self.assertEqual((result["study_type"], result["outcome_type"], result["reporting_status"]),
                             ("OBSERVATIONAL", "PRIMARY", "POSTED"))
            self.assertLessEqual(int(result["min_participants"]), int(r["participants"]))
            self.assertLessEqual(int(r["participants"]), int(result["max_participants"]))
            self.assertNotIn((n, i, r["group_id"]), keys)
            keys.add((n, i, r["group_id"]))
        self.assertEqual((len({n for n, i, g in keys}), len({(n, i) for n, i, g in keys}), len(keys)),
                         (8, 20, 28))
        files = rows("registry-instruments")
        self.assertEqual({x["respondents"] for x in files}, {"patient", "pharmacist"})
        self.assertEqual(len(files), 2)
        for r in files:
            k = r["catalog_id"]
            self.assertEqual((r["scope"], r["nct"]), ("questionnaire", "NCT06656936"))
            self.assertEqual(r["url"], INDEX[k]["download_url"])
            self.assertEqual(r["sha256"], receipts[k, "download_url"]["response_sha256"])
            self.assertIn(r["doi"], INDEX[k]["accessions"])
            self.assertEqual(int(r["bytes"]), INDEX[k]["size_bytes"])
            self.assertRegex(r["provider_md5"], r"^[a-f0-9]{32}$")

    def test_massive_context(self):
        files = rows("massive-listings")
        sizes = Counter()
        totals = Counter()
        flags = Counter()
        cited = {r["catalog_id"]: r for r in rows("conjecture-sources")}
        listings = {(r["catalog_id"], r["response_sha256"]) for r in rows("supporting-checks")}
        for r in files:
            k = r["catalog_id"]
            self.assertEqual(cited[k]["citation_key"], r["accession"])
            self.assertIn((k, r["listing_sha256"]), listings)
            self.assertEqual(urlsplit(r["listing_url"]).netloc, "massive.ucsd.edu")
            self.assertNotIn("human", INDEX[k]["species"])
            self.assertLessEqual(int(r["repeated_entries"]), int(r["listed_files"]))
            sizes[k] += int(r["listed_bytes"])
            totals[r["accession"]] += int(r["listed_files"])
            flags[r["accession"]] += int(r["repeated_entries"])
        self.assertEqual(totals, {"MSV000080000": 165, "MSV000088211": 28, "MSV000094992": 121})
        self.assertEqual(flags["MSV000080000"], 84)
        self.assertEqual(sum(flags.values()), 84)
        self.assertTrue(all(sizes[k] == INDEX[k]["size_bytes"] for k in sizes))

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
        self.assertEqual(len(projects), 147)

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

    def test_atlas_evidence(self):
        studies = {r["study_id"]: r for r in rows("atlas-inputs")}
        self.assertEqual(len(studies), 45)
        self.assertEqual(sum(bool(r["source_pmid"]) for r in studies.values()), 44)
        self.assertEqual(sum(int(r["all_cells"]) for r in studies.values()), 3790266)
        self.assertEqual(sum(int(r["primary_cells"]) for r in studies.values()), 2945593)
        self.assertEqual(sum(int(r["profiled_cells"]) for r in studies.values()), 2857465)
        for r in studies.values():
            self.assertEqual(int(r["primary_cells"]), int(r["eligible_cells"]) + int(r["primary_log_cells"]))
            self.assertLessEqual(int(r["profiled_cells"]), int(r["eligible_cells"]))
        geo = rows("atlas-geo")
        self.assertEqual(len(geo), len({r["accession"] for r in geo}))
        self.assertEqual(sum(int(r["atlas_geo_keys"]) for r in geo), 813)
        self.assertEqual(sum(int(r["all_cells"]) for r in geo), 2405392)
        self.assertEqual(sum(int(r["primary_cells"]) for r in geo), 1994095)
        for r in geo:
            self.assertIn(r["study_id"], studies)
            self.assertIn(r["accession"], INDEX[r["right_id"]]["accessions"])
            self.assertLessEqual(int(r["atlas_geo_keys"]),int(r["series_geo_keys"]))
        projects = {r["project"] for r in rows("atlas-reports")}
        self.assertEqual(len(projects),24)
        records = rows("atlas-archive")
        for r in records:
            self.assertIn(r["study_id"], studies)
            if r["checked_projects"]:
                self.assertTrue(set(r["checked_projects"].split(",")) <= projects)
            else:
                self.assertEqual(r["distinct_ids"], r["sample_xml_only"])
                self.assertFalse(r["matched_projects"])
            self.assertEqual(int(r["distinct_ids"]), sum(int(r[k]) for k in
                             ["matched_in_reports","sample_xml_only","unresolved"]))
        self.assertEqual(sum(int(r["distinct_ids"]) for r in records),1151)
        self.assertEqual(sum(int(r["unresolved"]) for r in records),3)
        checks = rows("atlas-cell-checks")
        for r in checks:
            self.assertEqual(int(r["compared_cells"]),sum(int(r[k]) for k in ["equal","lower","higher"]))
        self.assertEqual({r["atlas_measurement"] for r in checks if r["compared_cells"] == r["equal"]},
                         {"total_counts", "n_genes_by_counts"})
        self.assertTrue(all(int(r["explicit_msi_mmr_fields"])==0 for r in rows("atlas-label-checks")))
        self.assertEqual(INDEX["scp259-smillie-colon-uc"]["access"], "registration")
        self.assertFalse(INDEX["scp259-smillie-colon-uc"]["agent_automatable"])

    def test_pair_coverage(self):
        inputs = {r["study_id"]:r for r in rows("atlas-inputs")}
        for key, arms in [("mss",("normal","tumor")),("liver",("primary","liver"))]:
            groups = rows("atlas-paired-"+key)
            stats = json.loads((COLLECTION/"reproduce"/("paired_"+key+".json")).read_text(encoding="utf-8"))
            self.assertEqual([int(r["paired_row"]) for r in groups],list(range(stats["groups"])))
            self.assertEqual(sum(int(r["matched_donor_labels"]) for r in groups), stats["donor_group_pairs"])
            self.assertEqual(len({r["study_id"] for r in groups}),stats["studies"])
            for arm in arms:
                self.assertEqual(sum(int(r[arm+"_cells"]) for r in groups),stats["matched_"+arm+"_cells"])
            for r in groups:
                self.assertEqual(inputs[r["study_id"]]["version"],r["version"])
                self.assertIn(r["mismatch_repair_deficiency_status"],{"unassigned","pMMR"})
                self.assertIn(r["treatment_status_before_resection"],{"naive","treated"})
                n = int(r["matched_donor_labels"])
                self.assertGreaterEqual(n,stats["minimum_pairs"])
                for arm in arms:
                    self.assertGreaterEqual(int(r[arm+"_cells"]),n*stats["minimum_cells_per_arm"])
                    self.assertGreaterEqual(int(r[arm+"_sample_labels"]),n)
                if key=="mss":
                    self.assertNotEqual(r["cell_type_coarse_crc_atlas"],"Cancer cell")

    def test_expression_files_and_gene_ids(self):
        original = {r["version"]:r for r in rows("single-cell-files")}
        full = {r["version"]:r for r in rows("expression-checks")}
        materials = COLLECTION/"reproduce"/"expression"
        src = {}
        for d in (materials, materials/"reference"):
            for s in json.loads((d/"sources.json").read_text(encoding="utf-8")):
                self.assertNotIn(s["version"],src)
                src[s["version"]] = s
        self.assertEqual(set(src),set(full))
        self.assertEqual(len(full),149)
        self.assertEqual(set(full) & set(original),
                         {v for v,r in original.items() if int(r["primary_observations"])>0})
        self.assertEqual(sum(int(r["asset_bytes"]) for r in full.values()),126607638165)
        self.assertEqual(sum(int(r["groups"])*int(r["features"]) for r in full.values()),350995560)
        self.assertEqual(sum(int(r["supported_groups"]) for r in full.values()),2978)
        for v,r in full.items():
            self.assertEqual(r["license"],"CC BY 4.0")
            self.assertEqual(r["url"],src[v]["source_url"])
            self.assertEqual(r["sha256"],src[v]["sha256"])
            self.assertEqual(int(r["asset_bytes"]),src[v]["bytes"])
            self.assertEqual(int(r["profiled_rows"]),sum(int(r[k]) for k in ("cell","nucleus","spot")))
            self.assertEqual(int(r["eligible_rows"]),int(r["profiled_rows"])+int(r["below_minimum_rows"]))
            self.assertLessEqual(int(r["eligible_rows"]),int(r["primary_rows"]))
            self.assertLessEqual(int(r["supported_observations"]),int(r["profiled_rows"]))
            if v in original:
                for k in ("url","asset_bytes","dataset_id","catalog_id"):
                    self.assertEqual(original[v][k],r[k])
        coverage = rows("conjecture-features")
        self.assertEqual(len(coverage),3*len(full))
        seen = set()
        counts = Counter()
        for r in coverage:
            k = (r["version"],r["requested_id"])
            self.assertNotIn(k,seen)
            seen.add(k)
            self.assertEqual(r["profiled_rows"],full[r["version"]]["profiled_rows"])
            if r["status"] == "not_in_matrix":
                self.assertFalse(r["detected_rows"] or r["sum_counts"] or r["groups_with_counts"])
            else:
                self.assertLessEqual(int(r["detected_rows"]),int(r["profiled_rows"]))
                counts[r["requested_id"]] += 1
        self.assertEqual(counts,{"ENSG00000158411":149,"ENSG00000292360":1})
        self.assertEqual({r["requested_id"] for r in coverage},
                         {"ENSG00000158411","ENSG00000292360","ENSG00000289007"})

    def test_replay_inputs(self):
        area = COLLECTION / "reproduce"
        for folder, file, parent in [
            ("models", "files.tsv", "model-files.tsv"),
            ("atlas", "source_files.tsv", "hpa-files.tsv"),
        ]:
            self.assertEqual((area / folder / file).read_bytes(), (COLLECTION / parent).read_bytes())
        with (area / "gwas/verified-files.tsv").open(newline="", encoding="utf-8") as f:
            data = list(csv.DictReader(f, delimiter="\t"))
        checked = {r["accession"]: r for r in rows("gwas-checks")}
        self.assertEqual(len(data), len(checked))
        self.assertEqual(len({r["volume"] for r in data}), 13)
        for r in data:
            self.assertEqual(r["license"], "CC0 1.0")
            for k in ("sha256", "provider_md5", "bytes", "catalog_id", "assembly", "rows_after_header"):
                self.assertEqual(r[k], checked[r["accession"]][k])
        counts = Counter()
        with (area / "gwas/chromosome_coverage.tsv").open(newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                self.assertEqual(r["assembly"], checked[r["accession"]]["assembly"])
                self.assertTrue(0 < int(r["min_start"]) <= int(r["max_end"]))
                counts[r["accession"]] += int(r["coordinate_rows"])
        self.assertEqual(counts, {k: int(t["rows_after_header"]) for k, t in checked.items()})
        clinical = json.loads((area / "clinical/manifest.json").read_text(encoding="utf-8"))
        studies = {s["nct"]: s for s in clinical["studies"]}
        self.assertEqual(len(studies), len(clinical["studies"]))
        self.assertEqual(len(studies), 1210)
        self.assertEqual({n for n, r in studies.items() if r["hash_scope"] == "http_response"},
                         {r["nct"] for r in rows("trial-screen")})
        self.assertEqual({n: r["reviewed_id"] for n, r in studies.items() if r.get("reviewed_id")},
                         {r["nct"]: r["catalog_id"] for r in rows("trial-review")})
        self.assertEqual({r["batch_sha256"] for r in studies.values() if r.get("batch_sha256")},
                         {r["sha256"] for r in clinical["result_batches"]})
        for row in list(studies.values()) + clinical["result_batches"] + clinical["study_status_checks"]:
            self.assertRegex(row["sha256"], "^[a-f0-9]{64}$")
            url = urlsplit(row["url"])
            self.assertEqual((url.scheme, url.netloc), ("https", "clinicaltrials.gov"))
            self.assertTrue(url.path.startswith("/api/v2/studies"))

    def test_prism_source_identity_and_counts(self):
        files = rows("prism-files")
        self.assertEqual(len(files), 33)
        self.assertEqual(len({r["file_id"] for r in files}), 33)
        self.assertEqual(sum(int(r["bytes"]) for r in files), 2195696241)
        self.assertEqual((COLLECTION / "prism-files.tsv").read_bytes(),
                         (COLLECTION / "reproduce/response/files.tsv").read_bytes())
        source = {r["file_id"]: r for r in files}
        for r in files:
            self.assertIn(r["doi"], INDEX[r["catalog_id"]]["accessions"])
            self.assertEqual(r["license"], "CC BY 4.0")
            self.assertEqual(r["url"], "https://ndownloader.figshare.com/files/" + r["file_id"])
            self.assertEqual(r["rights_url"], "https://api.datacite.org/dois/" + r["doi"])
        matrices = rows("prism-matrices")
        self.assertEqual(len(matrices), 12)
        self.assertEqual(sum(int(r["numeric_positions"]) for r in matrices), 134758378)
        self.assertEqual(sum(int(r["nonfinite_positions"]) for r in matrices), 2)
        for r in matrices:
            origin = source[r["file_id"]]
            self.assertEqual(r["matrix"], origin["data_kind"])
            for key in ("release", "screen", "catalog_id"):
                self.assertEqual(r[key], origin[key])
            size = int(r["matrix_rows"]) * int(r["matrix_columns"])
            self.assertEqual(size, int(r["total_positions"]))
            self.assertEqual(size, sum(int(r[k]) for k in
                             ("numeric_positions", "missing_positions", "nonfinite_positions")))
            self.assertEqual(int(r["matrix_rows"]), sum(int(r[k]) for k in
                ("missing_row_keys", "ambiguous_rows", "failed_str_rows", "unconfirmed_rows",
                 "control_rows", "accepted_rows")))
            self.assertEqual(int(r["matrix_columns"]) + int(r["unused_column_keys"]),
                             int(r["column_metadata_keys"]))
        panel = rows("prism-panel")
        models = {r["model_id"]: r for r in rows("model-labels")}
        self.assertEqual(len(panel), 188)
        self.assertEqual(len({r["model_id"] for r in panel}), 66)
        self.assertEqual(sum(int(r["numeric_positions"]) for r in panel), 1286648)
        for r in panel:
            self.assertEqual(r["link_status"], "accepted")
            for q in ["24q2", "24q4"]:
                self.assertEqual(r["group_" + q], models[r["model_id"]]["cohort_" + q])
        overlap = [r for r in rows("prism-releases") if r["group_24q4"] == "all"]
        self.assertEqual(sum(int(r["both_numeric"]) for r in overlap), 7809862)
        for r in overlap:
            self.assertEqual(r["both_numeric"], r["exact_positions"])
            self.assertEqual(int(r["both_numeric"]) + int(r["both_missing"]),
                             int(r["matched_models"]) * int(r["matched_columns"]))
        curves = rows("prism-curve-checks")
        self.assertEqual(sum(int(r["panel_curves"]) for r in curves), 101141)
        for r in curves:
            self.assertEqual(int(r["curve_rows"]), sum(int(r[k]) for k in
                ("missing_matrix_key", "excluded_str", "excluded_identity", "accepted_curves")))

    def test_nci_panel_identity(self):
        models = rows("nci-labels")
        panel = {r["nci_label"]: r for r in models}
        self.assertEqual((len(models), len(panel), len({r["cellosaurus"] for r in models})), (73, 73, 73))
        lookups = rows("nci-cellosaurus")
        self.assertEqual({r["nci_label"] for r in lookups}, set(panel))
        self.assertEqual(len({r["url"] for r in lookups}), 73)
        self.assertTrue(all(r["cellosaurus_version"] == "57.0" for r in lookups))
        assayed = {n for n, r in panel.items() if r["has_response"] == "1"}
        sclc = {n for n in assayed if panel[n]["panel"] == "Small Cell Lung Cancer"}
        match = {n for n in sclc if panel[n]["ncit_disease"] == "Lung small cell carcinoma"}
        self.assertEqual((len(assayed), len(sclc), len(match)), (70, 67, 59))
        self.assertEqual({r["nci_label"] for r in rows("nci-response")}, assayed)
        self.assertEqual([n for n, r in panel.items() if r["previous_panel"] != r["panel"]], ["LXFS 650L"])
        self.assertEqual(panel["NCI-H1876"]["shared_origin_in_panel"], panel["NCI-H1882"]["cellosaurus"])
        self.assertEqual(panel["NCI-H1882"]["shared_origin_in_panel"], panel["NCI-H1876"]["cellosaurus"])
        self.assertEqual(sum(r["parent_in_panel"] == panel["NCI-H69"]["cellosaurus"] for r in models), 4)
        links = rows("nci-depmap")
        self.assertEqual(Counter(r["release"] for r in links), {"24Q2": 53, "24Q4": 54})
        self.assertEqual(len({(r["release"], r["model_id"]) for r in links}), len(links))
        for r in links:
            self.assertEqual(r["cellosaurus"], panel[r["nci_label"]]["cellosaurus"])
            self.assertIn(r["nci_label"], assayed)
        agreed = {r["nci_label"] for r in links if r["nci_label"] in match
                  and r["release"] == "24Q4" and r["model_cohort"] == "SCLC"}
        self.assertEqual(len(agreed), 42)
        self.assertEqual({n for n in agreed if panel[n]["epic_column"] == "0"}, {"COR L88"})

    def test_nci_files_and_curves(self):
        files = rows("nci-files")
        self.assertEqual((len(files), len({r["sha256"] for r in files})), (17, 17))
        self.assertEqual(sum(int(r["bytes"]) for r in files), 663194851)
        self.assertTrue(all(urlsplit(r["url"]).hostname in {"sclccelllines.cancer.gov", "ftp.ncbi.nlm.nih.gov"}
                            for r in files))
        ep = {(r["catalog_id"], r["response_sha256"]) for r in rows("endpoint-checks")}
        for k in {r["catalog_id"] for r in rows("datasets") if r["review_group"] == "NCI SCLC molecular panel"}:
            current = [r for r in files if r["catalog_id"] == k and not r["source_role"].startswith("obsolete")]
            self.assertEqual(sum(int(r["bytes"]) for r in current), INDEX[k]["size_bytes"])
            self.assertEqual(INDEX[k]["download_url"], current[0]["url"])
            self.assertIn((k, current[0]["sha256"]), ep)
        profile = rows("nci-epic")
        self.assertEqual((len(profile), len({r["nci_column"] for r in profile}),
                          len({r["geo_column"] for r in profile})), (66, 66, 66))
        self.assertEqual(sum(int(r["both_missing"]) for r in profile), 567)
        self.assertEqual(sum(int(r["normalized_name_match"]) for r in profile), 62)
        for r in profile:
            self.assertEqual(int(r["matched_numeric"]) + int(r["both_missing"]), 866091)
            self.assertEqual(int(r["shared_probes"]) + int(r["larger_only"]), 866091)
        curves = rows("nci-response")
        for r in curves:
            n = int(r["experiments"])
            self.assertEqual(n, sum(int(r[k]) for k in ("upper_bounds", "exact_calls", "lower_bounds")))
            self.assertEqual(9*n, sum(int(r["replicate_" + k]) for k in ("zero", "one", "two", "three")))
            self.assertLessEqual(int(r["changed_labels"]), int(r["unique_fits"]))
        for field, count in (("experiments", 43304), ("assayed_pairs", 36789), ("multiple_experiments", 1932),
                             ("unique_fits", 43056), ("changed_labels", 1114), ("exact_calls", 18732),
                             ("lower_bounds", 24061), ("upper_bounds", 511), ("replicate_zero", 226),
                             ("legacy_log_matches", 35912), ("legacy_linear_matches", 36485)):
            self.assertEqual(sum(int(r[field]) for r in curves), count)
        self.assertEqual(len(rows("nci-mirna")), 75)
        for r in rows("nci-matrices"):
            self.assertEqual(int(r["feature_count"]) * int(r["profile_count"]), int(r["matrix_entries"]))

    def test_model_releases(self):
        files = rows("model-files")
        metadata = {r["file_id"]: r for r in files}
        self.assertEqual(len(files), len(metadata))
        self.assertEqual(len(files), 23)
        self.assertEqual(sum(int(r["bytes"]) for r in files), 3313919722)
        sizes = Counter()
        for r in files:
            record = INDEX[r["catalog_id"]]
            self.assertEqual(r["license"], "CC BY 4.0")
            self.assertEqual(record["license"], r["license"])
            self.assertIn(r["doi"], record["provenance"]["key_refs"])
            self.assertIn("Figshare file:" + r["file_id"], record["accessions"])
            self.assertRegex(r["provider_md5"], r"^[a-f0-9]{32}$")
            self.assertEqual(r["url"], "https://ndownloader.figshare.com/files/" + r["file_id"])
            sizes[r["catalog_id"]] += int(r["bytes"])
        self.assertEqual(sizes, {k: INDEX[k]["size_bytes"] for k in sizes})
        coverage = {(r["release"], r["cohort"]): r for r in rows("model-coverage")}
        self.assertEqual(len(coverage), 6)
        matrices = rows("model-matrices")
        self.assertEqual(len(matrices), 6)
        self.assertEqual(sum(int(r["total_positions"]) for r in matrices), 329222216)
        for r in matrices:
            src = metadata[r["file_id"]]
            for field in ("catalog_id", "object_name", "release"):
                self.assertEqual(src[field], r[field])
            self.assertEqual(int(r["total_positions"]), int(r["matrix_rows"]) * int(r["features"]))
            self.assertEqual(r["missing_positions"], "0")
            metric = "absolute_cn_models" if r["matrix"] == "absolute_cn" else "rna_models"
            for co in ("SCLC", "CRC"):
                self.assertEqual(coverage[r["release"], co][metric], r[co.lower() + "_models"])
        labels = rows("model-labels")
        self.assertEqual(len(labels), 182)
        self.assertEqual(len({r["model_id"] for r in labels}), len(labels))
        for q in ("24Q2", "24Q4"):
            for co in ("SCLC", "CRC"):
                n = sum(r["cohort_" + q.lower()] == co for r in labels)
                self.assertEqual(n, int(coverage[q, co]["model_count"]))
        for r in rows("model-releases") + rows("model-coding"):
            n = int(r["shared_rows"]) * int(r["matched_columns"])
            self.assertEqual(n, int(r["compared_positions"]))
            self.assertLessEqual(int(r["positions_above_tolerance"]), n - int(r["exact_positions"]))
        releases = {r["matrix"]: r for r in rows("model-releases")}
        self.assertEqual(int(releases["absolute_cn"]["positions_above_tolerance"]), 995653)
        self.assertEqual(int(releases["absolute_cn"]["rows_above_tolerance"]), 448)
        for name in ("all_rna", "coding_rna"):
            self.assertLess(float(releases[name]["max_absolute_difference"]), 1e-10)
        for r in rows("model-coding"):
            flags = [f for f in rows("model-coding-flags") if f["release"] == r["release"]]
            self.assertEqual(Counter(f["issue"] for f in flags),
                             {"nonunique_entrez": 34, "no_unique_match": 35, "values_differ": 6})
            self.assertEqual(sum(int(f["positions_above_tolerance"] or 0) for f in flags),
                             int(r["positions_above_tolerance"]))
            self.assertEqual(int(r["coding_columns"]), int(r["matched_columns"]) + 69)

    def test_hpa_tables_and_models(self):
        files = rows("hpa-files")
        primary = [r for r in files if r["file_scope"] == "HPA primary table"]
        self.assertEqual(len(files), 27)
        self.assertEqual(len({r["object_name"] for r in files}), len(files))
        self.assertEqual(len(primary), 17)
        for data, size, n in [(files, 30393313, 4266622), (primary, 18879681, 2870638)]:
            self.assertEqual(sum(int(r["bytes"]) for r in data), size)
            self.assertEqual(sum(int(r["rows_after_header"]) for r in data), n)
        for r in files:
            self.assertEqual(r["width_errors"], "0")
            self.assertEqual(r["release"], "26.0")
            self.assertEqual(r["url"], "https://www.proteinatlas.org/download/tsv/" + r["object_name"])
            info = INDEX[r["catalog_id"]]
            if r["role"] == "primary":
                if r["catalog_id"] == "hpa-v26-tissue-rna":
                    self.assertIn(r["url"], info["agent_access"])
                else:
                    self.assertEqual(info["download_url"], r["url"])
            if r not in primary:
                self.assertIsNone(info["commercial_use"])
        labels = {r["model_id"]: r for r in rows("model-labels")}
        cross = rows("hpa-model-links")
        keys = {(r["cellosaurus_id"], r["release"]) for r in cross}
        self.assertEqual(len(keys), len(cross))
        self.assertEqual(len(keys), 240)
        self.assertEqual({k for k, q in keys if q == "24Q2"}, {k for k, q in keys if q == "24Q4"})
        changed = set()
        for r in cross:
            if r["status"] == "no_id_match":
                self.assertFalse(r["model_id"] or r["depmap_cohort"] or r["has_rna"])
                continue
            self.assertEqual(r["depmap_cohort"], labels[r["model_id"]]["cohort_" + r["release"].lower()])
            self.assertEqual(r["status"] == "same_cohort", r["depmap_cohort"] == r["hpa_cohort"])
            if r["status"] == "different_label":
                self.assertEqual(r["release"], "24Q4")
                changed.add(r["model_id"])
        self.assertEqual(changed, {i for i, r in labels.items() if r["status"] == "changed_cohort"})
        self.assertEqual(len(changed), 5)

    def test_gwas_coordinate_ranges(self):
        src = {r["accession"]: r for r in rows("gwas-checks")}
        scans = rows("gwas-coordinates")
        self.assertEqual(len(scans), len(src))
        self.assertEqual(set(src), {r["accession"] for r in scans})
        self.assertEqual(sum(int(r["start_decreases"]) > 0 for r in scans), 10)
        self.assertEqual(sum(int(r["start_decreases"]) for r in scans), 3686828)
        self.assertEqual(sum(r["statistic"] == "neg_log_10_p_value" for r in scans), 2)
        for r in scans:
            source = src[r["accession"]]
            for field in ("catalog_id", "assembly", "rows_after_header"):
                self.assertEqual(r[field], source[field])
            self.assertEqual(r["coordinate_rows"], r["rows_after_header"])
            self.assertLessEqual(int(r["chromosome_labels"]), int(r["contiguous_blocks"]))
            for field in ("width_errors", "unparsed_coordinates", "reversed_intervals",
                          "nonpositive_start", "missing_statistic", "unparsed_or_out_of_bounds"):
                self.assertEqual(r[field], "0")

    def test_gwas_complete_files(self):
        source = {r["accession"]:r for r in rows("gwas-review") if r["terms"]=="cc0"}
        receipts = rows("gwas-checks")
        self.assertEqual(len(receipts),len(source))
        self.assertEqual({r["accession"] for r in receipts},set(source))
        self.assertEqual(sum(int(r["bytes"]) for r in receipts),13221743756)
        self.assertEqual(sum(int(r["rows_after_header"]) for r in receipts),483422852)
        for r in receipts:
            study = source[r["accession"]]
            self.assertEqual(study["original_bytes"], r["bytes"])
            for k in ("catalog_id","assembly","provider_md5"):
                self.assertEqual(study[k],r[k])
            self.assertIn(r["coordinate_fields"],{"point","start_end"})
            if r["p_value_only"] == "yes":
                self.assertEqual(r["column_count"],"3")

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

    def test_registry_bibliography(self):
        citations = rows("registry-references")
        papers = {r["pmid"]: r for r in rows("registry-publications")}
        plans = {r["nct"]: r for r in rows("registry-sharing")}
        sources = {r["object_name"]: r for r in rows("registry-inputs")}
        self.assertEqual((len(plans), len(citations), len(papers)), (10718, 16500, 13000))
        self.assertEqual(len({(r["nct"], r["reference_index"]) for r in citations}), len(citations))
        self.assertEqual({r["pmid"] for r in citations if r["pmid"]}, set(papers))
        self.assertEqual(sum(not r["pmid"] for r in citations), 636)
        self.assertEqual(Counter(r["provider"] for r in sources.values()),
                         {"Europe PMC": 259, "PubMed": 48, "ClinicalTrials.gov": 186})
        by_study = Counter()
        by_paper = defaultdict(set)
        for r in citations:
            self.assertIn(r["nct"], plans)
            self.assertEqual(plans[r["nct"]]["batch_file"], r["batch_file"])
            by_study[r["nct"]] += 1
            if r["pmid"]:
                by_paper[r["pmid"]].add(r["nct"])
            self.assertEqual(bool(r["pmid"]), bool(r["nct_in_title_or_abstract"]))
        for n, plan in plans.items():
            self.assertIn(plan["batch_file"], sources)
            self.assertEqual(int(plan["reference_count"]), by_study[n])
        for k, paper in papers.items():
            self.assertIn(paper["lookup_file"], sources)
            self.assertEqual(len(by_paper[k]), int(paper["studies"]))
        self.assertEqual(sum(len(n) > 1 for n in by_paper.values()), 1591)
        self.assertEqual(sum(r["ipd_plan"] == "YES" for r in plans.values()), 970)
        self.assertEqual(sum(r["has_access_criteria"] == r["plan_url_listed"] == "1" for r in plans.values()), 190)

    def test_observation_register(self):
        data = rows("observational-studies")
        obs = {r["nct"]: r for r in data}
        self.assertEqual((len(obs), len(data)), (2301, 2301))
        self.assertEqual(Counter(e["scope"] for e in data),
                         {"sclc_mention": 136, "colorectal_mention": 2155, "mixed_mention": 10})
        plans = {v["nct"]: v for v in rows("registry-sharing")}
        self.assertTrue(set(obs) <= set(plans))
        self.assertEqual(len(set(plans) - set(obs)), 8417)
        self.assertEqual(sum(e["has_results"] == "1" for e in data), 46)
        self.assertEqual(sum(e["patient_registry"] == "1" for e in data), 332)
        self.assertEqual(sum(e["nct"] in obs for e in rows("trial-screen")), 3)
        retained = [e["nct"] for e in data if e["retention"] in {"SAMPLES_WITH_DNA", "SAMPLES_WITHOUT_DNA"}]
        self.assertEqual(len(retained), 712)
        shared = [plans[n] for n in retained if plans[n]["ipd_plan"] == "YES"]
        self.assertEqual(len(shared), 61)
        self.assertEqual(sum(r["has_access_criteria"] == r["plan_url_listed"] == "1" for r in shared), 4)
        for k, r in obs.items():
            self.assertEqual(r["url"], "https://clinicaltrials.gov/study/" + k)
            self.assertIn(r["patient_registry"], ("0", "1", ""))
        area = COLLECTION / "reproduce" / "clinical"
        for name, total in [("registry", 8417), ("observation", 2301)]:
            manifest = json.loads((area / (name + "_queries.json")).read_text(encoding="utf-8"))
            for q in manifest["queries"]:
                self.assertEqual(sum(int(p["count"]) for p in q["pages"]), q["unique"])
                self.assertTrue(all(p["status"] == 200 and len(p["sha256"]) == 64 for p in q["pages"]))
            self.assertGreaterEqual(manifest["unique_union"], total)

    def test_outcome_checks(self):
        data = rows("outcome-checks")
        obs = {r["nct"] for r in rows("observational-studies") if r["has_results"] == "1"}
        path = COLLECTION / "reproduce" / "clinical" / "manifest.json"
        all_ids = {r["nct"] for r in json.loads(path.read_text())["studies"]}
        self.assertEqual({r["nct"] for r in data}, all_ids)
        self.assertEqual({r["nct"] for r in data if r["study_type"] == "OBSERVATIONAL"}, obs)
        self.assertEqual({r["nct"] for r in data if r["outcome_type"] == "PRIMARY"}, all_ids)
        self.assertEqual(len({(r["nct"], r["outcome_index"]) for r in data}), 9420)
        self.assertEqual(Counter(r["reporting_status"] for r in data),
                         {"POSTED": 8898, "NOT_POSTED": 502, "": 20})
        for col, expected in [("denominator_rows", 42920), ("result_groups", 24210),
                              ("measurement_rows", 63206), ("comparison_rows", 2496),
                              ("zero_denominators", 5822), ("nonparticipant_denominators", 251)]:
            self.assertEqual(sum(int(r[col]) for r in data), expected)
        blank = [r for r in data if r["reporting_status"] == "POSTED" and r["measurement_rows"] == "0"]
        self.assertEqual((len(blank), len({r["nct"] for r in blank})), (751, 216))
        self.assertTrue(all(r["denominator_rows"] == r["zero_denominators"] for r in blank))
        self.assertEqual(sum(int(r["denominator_rows"]) for r in blank), 1542)
        for r in data:
            self.assertLessEqual(int(r["groups_with_measurements"]), int(r["result_groups"]))
            self.assertLessEqual(int(r["groups_with_measurements"]), int(r["measurement_rows"]))
            self.assertEqual(bool(r["min_participants"]), bool(r["max_participants"]))
            if r["min_participants"]:
                self.assertLessEqual(int(r["min_participants"]), int(r["max_participants"]))

    def test_registry_notices(self):
        publications = {r["pmid"]: r for r in rows("registry-publications")}
        notices = rows("registry-notices")
        self.assertEqual(Counter(r["check_scope"] for r in notices),
                         {"reciprocal": 403, "source_citation_only": 163})
        links = defaultdict(set)
        for n in notices:
            self.assertIn(n["pmid"], publications)
            self.assertEqual(n["check_scope"] == "reciprocal", bool(n["related_pmid"]))
            self.assertEqual(n["related_registered"] == "1", n["related_pmid"] in publications)
            links[n["relation"]].add(n["pmid"])
        for field, kind in [("retracted", "RetractionIn"), ("concern", "ExpressionOfConcernIn"),
                            ("has_update", "UpdateIn"), ("erratum", "ErratumIn")]:
            self.assertEqual({k for k, r in publications.items() if r[field] == "1"}, links[kind])
        self.assertEqual(links["RetractionIn"], {"39734708", "29669162"})
        self.assertEqual(links["ExpressionOfConcernIn"], {"18279948", "23950211", "31894106"})
        self.assertEqual(len(links["ErratumIn"]), 457)

    def test_registry_file_checks(self):
        docs = rows("registry-documents")
        reviewed = {r["nct"] for r in rows("trial-review")}
        self.assertEqual(len({r["document_url"] for r in docs}), len(docs))
        self.assertEqual(Counter(r["verification"] for r in docs),
                         {"full": 88, "prefix": 978, "metadata": 274})
        self.assertEqual(Counter(r["nct"] for r in docs),
                         {r["nct"]: int(r["listed_documents"]) for r in rows("registry-sharing")
                          if int(r["listed_documents"]) > 0})
        self.assertEqual(sum(int(r["pages"] or 0) for r in docs), 9572)
        for r in docs:
            self.assertEqual(r["reviewed"] == "1", r["nct"] in reviewed)
            self.assertEqual(urlsplit(r["document_url"]).hostname, "cdn.clinicaltrials.gov")
            if r["has_icf"] == "1":
                self.assertEqual(r["verification"], "metadata")
                self.assertFalse(r["checked_bytes"] or r["sha256"] or r["pages"])
            elif r["nct"] in reviewed:
                self.assertEqual(r["verification"], "full")
                self.assertEqual(r["listed_bytes"], r["checked_bytes"])
                self.assertGreater(int(r["pages"]), 0)
            else:
                self.assertEqual(r["verification"], "prefix")
                self.assertEqual(r["checked_bytes"], "2048")
                self.assertEqual(r["content_range"], "bytes 0-2047/" + r["listed_bytes"])

    def test_gdc_expression_inputs(self):
        files = rows("gdc-files")
        self.assertEqual(len({r["file_id"] for r in files}), 1726)
        self.assertEqual(len({r["sha256"] for r in files}), len(files))
        self.assertEqual(sum(int(r["bytes"]) for r in files), 5185756542)
        self.assertEqual(len(rows("gdc-inputs")), 54)
        self.assertEqual(len({r["agid"] for r in rows("gdc-antibodies")}), 487)
        for r in files:
            self.assertEqual(r["url"], "https://api.gdc.cancer.gov/data/" + r["file_id"])
            self.assertRegex(r["provider_md5"], r"^[a-f0-9]{32}$")
            self.assertEqual(int(r["assay_rows"]), int(r["missing_values"]) + int(r["observed_values"]))
            if r["assay"] == "rna":
                self.assertEqual(int(r["assay_rows"]), 60660)
                self.assertAlmostEqual(float(r["sum_tpm"]), 1e6, delta=0.03)
            else:
                self.assertEqual(r["assay"], "rppa")
                self.assertIn(int(r["assay_rows"]), {247, 487})
        self.assertEqual(Counter(r["annotation"] for r in files), {"v36": 1159, "vv36": 67, "": 500})
        self.assertEqual(sum(int(r["missing_values"]) for r in files), 12734)
        counts = Counter((r["screen"], r["project"], r["assay"]) for r in files)
        types = Counter()
        for t in rows("gdc-types"):
            types[t["screen"], t["project"]] += int(t["files"])
        for r in rows("gdc-projects"):
            key = (r["screen"], r["project"])
            self.assertEqual(types[key], int(r["open_files"]))
            for a in ("rna", "rppa"):
                self.assertEqual(counts[key + (a,)], int(r[a + "_files"]))
                self.assertGreaterEqual(int(r[a + "_samples"]), int(r["shared_samples"]))

    def test_gdc_case_coverage(self):
        labels = rows("gdc-msi")
        for r in labels:
            self.assertEqual(sum(int(v) for k, v in r.items() if k.startswith("bcr_")), int(r["cases"]))
            self.assertLessEqual(int(r["same_primary_sample_cases"]), int(r["primary_rppa_cases"]))
            self.assertLessEqual(int(r["same_primary_sample_cases"]), int(r["primary_rna_cases"]))
        mss = [r for r in labels if r["site_scope"] == "colorectal" and r["msi_status"] == "MSS"]
        self.assertEqual(sum(int(r["primary_rna_cases"]) for r in mss), 270)
        self.assertEqual(sum(int(r["same_primary_sample_cases"]) for r in mss), 128)
        self.assertEqual(sum(int(r["primary_normal_cases"]) for r in mss), 13)
        groups = rows("gdc-groups")
        self.assertEqual(Counter(r["assay"] for r in groups), {"rna": 27, "rppa": 12})
        self.assertEqual(sum(int(r["reported_features"]) for r in groups), 1643364)
        self.assertEqual(len({(r["assay"], r["row"]) for r in groups}), len(groups))
        for r in groups:
            self.assertGreaterEqual(int(r["cases"]), int(r["minimum_contributors"]))
            self.assertEqual(bool(r["reference_role"]), r["summary"] == "paired_difference")
            self.assertGreaterEqual(int(r["target_samples"]), int(r["cases"]))
            self.assertGreaterEqual(int(r["target_files"]), int(r["target_samples"]))

    def test_registry_articles_and_access(self):
        pubs = {r["pmid"]: r for r in rows("registry-publications")}
        articles = rows("registry-articles")
        self.assertEqual(len({r["pmcid"] for r in articles}), 661)
        self.assertEqual(sum(int(r["supplement_scan"]) for r in articles), 360)
        self.assertEqual(sum(int(r["candidate_files"] or 0) for r in articles), 94)
        for r in articles:
            self.assertEqual(r["pmcid"], pubs[r["pmid"]]["pmcid"])
            self.assertEqual(pubs[r["pmid"]]["oa_flag"], "Y")
            self.assertEqual(bool(r["candidate_files"]), r["supplement_scan"] == "1")
            self.assertTrue(r["source_url"].endswith(r["pmcid"] + ".1.xml"))
        self.assertEqual(Counter(r["decision"] for r in rows("plasma-access")),
                         {"exclude_noncommercial": 6, "controlled_review": 2})
        files = rows("supplement-files")
        self.assertEqual((len(files), len({r["pmid"] for r in files})), (157, 51))
        self.assertEqual(sum(int(r["bytes"]) for r in files), 474394864)
        by_study = {(r["catalog_id"], r["sha256"]) for r in files}
        for r in rows("correction-checks"):
            if r["source_role"] == "Publisher workbook":
                self.assertIn((r["catalog_id"], r["sha256"]), by_study)

    def test_workbook_cases_and_denominators(self):
        self.assertEqual(len(rows("workbook-inputs")), 7)
        checks = rows("workbook-checks")
        self.assertEqual(len(checks), 43)
        values = {}
        for r in checks:
            key = (r["catalog_id"].split("-")[1], r["unit"], r["subset"], r["measure"])
            self.assertNotIn(key, values)
            a, b = int(r["matched"]), int(r["denominator"])
            self.assertTrue(0 <= a <= b)
            values[key] = (a, b)
        self.assertEqual(values["13626826", "patient label", "combined", "both partitions"], (23, 139))
        self.assertEqual(values["13626826", "validation sample", "SCLC", "patient also in training"], (33, 76))
        self.assertEqual(values["10196928", "patient label", "paired progression", "arm agrees"], (23, 24))
        self.assertEqual(values["11405281", "patient label", "all", "RNA inclusion marked Yes"], (40, 101))
        self.assertEqual(sum(v[0] for k, v in values.items() if k[1] == "mutation row"), 331423)
        self.assertEqual(sum(v[0] for k, v in values.items() if k[3] == "text with inequality"), 11361)


    def test_image_headers_and_sizes(self):
        data = rows("slide-images")
        self.assertEqual(len(data), 2181)
        self.assertEqual(len({r["file_id"] for r in data}), len(data))
        self.assertEqual(sum(int(r["bytes"]) for r in data), 655714753718)
        self.assertEqual(sum(int(r["checked_bytes"]) for r in data), 4501584)
        self.assertEqual(sum(r["container"] == "BigTIFF" for r in data), 73)
        self.assertEqual(sum(r["compression"] in ("33003", "33005") for r in data), 1001)
        self.assertEqual(sum(r["tile_width"] == "240" for r in data), 550)
        expected = Counter()
        for r in rows("slide-coverage"):
            if r["site_scope"] == "project":
                expected[r["project"], r["strategy"]] += int(r["images"])
        self.assertEqual(Counter((v["project"], v["strategy"]) for v in data), expected)
        for r in data:
            self.assertEqual(r["url"], "https://api.gdc.cancer.gov/data/" + r["file_id"])
            self.assertRegex(r["provider_md5"], r"^[a-f0-9]{32}$")
            self.assertEqual(r["byte_order"], "little")
            self.assertIn(r["container"], {"TIFF", "BigTIFF"})
            self.assertIn(r["compression"], {"7", "33003", "33005"})
            self.assertIn(r["tile_width"], {"240", "256"})
            self.assertEqual(r["tile_width"], r["tile_height"])
            self.assertGreater(min(int(r["width"]), int(r["height"])), 0)
            a, b = int(r["ifd_start"]), int(r["ifd_end"])
            self.assertLess(b, int(r["bytes"]))
            self.assertTrue(8 <= a < b)
            self.assertEqual(17+b-a, int(r["checked_bytes"]))
            self.assertLessEqual(17+b-a, 2064)
            self.assertLessEqual(r["header_utc"], r["checked_utc"])

    def test_tiff_directory_reader(self):
        import runpy
        import struct
        code = runpy.run_path(str(COLLECTION / "reproduce/gdc/image_headers.py"))
        for order, endian in ((b"II", "<"), (b"MM", ">")):
            for big in (True, False):
                prefix = struct.pack(endian+"HHHQ", 43, 8, 0, 9000) if big else struct.pack(endian+"HI", 42, 9000)
                self.assertEqual(code["tiff_header"](order+prefix), (endian, big, 9000))
                directory = struct.pack(endian+("Q" if big else "H"), 2)
                directory += b"".join(struct.pack(endian+("HHQQ" if big else "HHII"),
                        tag, 16 if big else 4, 1, val) for tag, val in [(256, 80000), (257, 72000)])
                n, v = code["numeric_tags"](directory,endian,big)
                self.assertEqual((n, v["width"], v["height"]), (2, 80000, 72000))
                with self.assertRaises(ValueError):
                    code["numeric_tags"](directory[:-1],endian,big)

    def test_tissue_section_linkage(self):
        sources = rows("slide-inputs")
        self.assertEqual((len(sources),sum(int(r["bytes"]) for r in sources)), (10,2227481))
        for r in sources:
            self.assertEqual(urlsplit(r["url"]).hostname, "api.gdc.cancer.gov")
        coverage = rows("slide-coverage")
        self.assertEqual(len(coverage),39)
        full = [r for r in coverage if r["site_scope"]=="project"]
        self.assertEqual(sum(int(r["images"]) for r in full),2181)
        self.assertEqual(sum(int(r["multiple_portions"]) for r in full),35)
        totals = Counter()
        for r in full:
            totals[r["project"]] += int(r["images"])
        self.assertEqual(totals,{"TCGA-COAD":1442,"TCGA-READ":530,"HCMI-CMDC":209})
        for r in coverage:
            for assay in ("rna","rppa"):
                values = [int(r[assay+"_"+t+"_cases"]) for t in ("same","sample","portion","unique")]
                self.assertGreaterEqual(int(r["cases"]),values[0])
                self.assertEqual(values,sorted(values,reverse=True))
            self.assertEqual(r["rppa_portion_cases"],"0")
            self.assertLessEqual(int(r["triple_unique_cases"]),int(r["triple_cases"]))
        for strategy,expected in (("Tissue Slide",(189,189,189,128)),("Diagnostic Slide",(189,0,0,0))):
            sub = [r for r in coverage if r["msi_status"]=="MSS" and r["strategy"]==strategy]
            self.assertEqual(len(sub),2)
            self.assertEqual(tuple(sum(int(r[k]) for r in sub) for k in
                      ("rna_same_cases","rna_sample_cases","rna_unique_cases","triple_cases")),expected)
        legacy = rows("slide-legacy")
        self.assertEqual(tuple(sum(int(r[k]) for r in legacy) for k in
                   ("matched_slides","multiple_portions","discordant_section_labels","checked_field_values","numeric_field_values")),
                   (1346,35,6,8076,6593))
        pairs = rows("slide-variation")
        self.assertEqual(len(pairs),60)
        for t in pairs:
            n = int(t["cases"])
            self.assertTrue(10<=n<=int(t["paired_portions"]))
            self.assertTrue(0<=int(t["cases_ge_20pp"])<=int(t["cases_ge_10pp"])<=n)
            self.assertTrue(0<=float(t["mean_abs_pp"])<=100 and 0<=float(t["median_abs_pp"])<=100)
        rna = [r for r in pairs if r["field"]=="percent_tumor_nuclei"
               and r["msi_status"]=="MSS" and r["subset"]=="rna_portion"]
        self.assertEqual(tuple(sum(int(r[k]) for r in rna) for k in
                   ("cases","paired_portions","cases_ge_10pp","cases_ge_20pp")),(168,171,63,16))

    def test_literature_scope(self):
        sources = {r["file_key"]: r for r in rows("literature-inputs")}
        self.assertEqual(Counter(r["kind"] for r in sources.values()),
                         {"fulltext":314, "pubmed":14, "search":7, "preprint":5})
        self.assertEqual(sum(int(r["bytes"]) for r in sources.values()), 64651461)
        terms = [r["article_terms"] for r in sources.values() if r["kind"] == "fulltext"]
        self.assertEqual(Counter(terms), {"by-4.0":312, "by-3.0":2})
        hits = Counter()
        reports = rows("literature-screen")
        self.assertEqual(len({r["publication"] for r in reports}), 1013)
        self.assertEqual(Counter(r["source"] for r in reports), {"MED":855, "PPR":156, "AGR":2})
        self.assertEqual(Counter(v["notice_flags"] for v in reports),
                         {"":997, "correction_notice":2, "retraction_notice":1, "has_correction":13})
        self.assertEqual(sum(r["screen"] == "identifier_only" for r in reports),25)
        self.assertEqual(sum(int(r["abstract_checked"]) for r in reports),979)
        for r in reports:
            self.assertEqual(r["publication"], r["source"]+"-"+r["source_id"])
            self.assertTrue("2023-01-01" <= r["first_publication"] <= "2026-12-28")
            hits.update(r["searches"].split(" | "))
            if r["source"] != "AGR":
                self.assertEqual(sources[r["lookup_file"]]["kind"],
                                 "pubmed" if r["source"]=="MED" else "preprint")
            if r["xml_file"]:
                self.assertEqual(sources[r["xml_file"]]["kind"],"fulltext")
                self.assertIn("/"+r["pmcid"]+"/",r["xml_file"])
                self.assertEqual(r["screen"], "discovery")
        self.assertEqual(hits, {r["search"]:int(r["hits"]) for r in rows("literature-searches")})
        self.assertEqual(sum(hits.values()),1034)

    def test_literature_versions_and_mentions(self):
        papers = {r["publication"]:r for r in rows("literature-screen")}
        edges = rows("literature-relationships")
        self.assertEqual(Counter(r["relation"] for r in edges),
                         dict(ErratumIn=14, ErratumFor=2, RetractionOf=1, UpdateOf=19, PreprintOf=49, LaterVersionOf=2))
        self.assertEqual(Counter(r["linkage"] for r in edges if r["relation"]=="PreprintOf"),
                         {"crossref":35,"title_author":14})
        for r in edges:
            self.assertIn(r["publication"],papers)
            self.assertTrue(r["related_doi"].startswith("10."))
            self.assertEqual(r["in_search"]=="1",r["related_key"] in papers)
            if r["in_search"]=="1":
                self.assertEqual(papers[r["related_key"]]["doi"],r["related_doi"])
            if r["relation"]=="RetractionOf":
                self.assertEqual((r["publication"],r["related_key"]),("MED-37416284","MED-35586668"))
                self.assertIn("Retracted Publication", r["related_types"])
        for name, field, expected in (("archives","archive_id",(302,219)), ("registrations","nct",(257,202))):
            records = rows("literature-"+name)
            self.assertEqual((len(records),len({r[field] for r in records})),expected)
            self.assertEqual(len({(r["publication"],r[field]) for r in records}),len(records))
            for r in records:
                self.assertEqual(papers[r["publication"]]["screen"], "discovery")
                if r["in_bibliography"]=="1" or r["availability_section"]=="1":
                    self.assertEqual(r["article_xml"],"1")
                if r["article_xml"]=="1":
                    self.assertTrue(papers[r["publication"]]["xml_file"])
        self.assertEqual(Counter(v["direction"] for v in records),
                         {"publication_only":163, "registry_only":26, "both":68})
        registry = {("MED-"+v["pmid"],v["nct"],v["reference_type"]) for v in rows("registry-references")
                    if papers.get("MED-"+v["pmid"],{}).get("screen")=="discovery"}
        self.assertEqual(registry,{(v["publication"],v["nct"],v["registry_roles"]) for v in records if v["registry_roles"]})

    def test_colorectal_array_archives(self):
        inputs = {r["object_name"]:r for r in rows("array-inputs")}
        self.assertEqual((len(inputs),sum(int(r["bytes"]) for r in inputs.values())),(21,518226787))
        cov = rows("array-coverage")
        self.assertEqual({r["object_name"] for r in cov}, set(inputs))
        self.assertEqual(sum(int(r["numeric_values"]) for r in cov),104096123)
        self.assertEqual(sum(int(r["zero_values"]) for r in cov),72271)
        for r in cov:
            self.assertEqual(int(r["sample_columns"])*int(r["feature_rows"]),int(r["matrix_entries"]))
            self.assertEqual(r["matrix_entries"],r["numeric_values"])
            self.assertEqual(r["header_aligned"],"yes")
        archives = rows("array-archives")
        self.assertEqual(tuple(sum(int(r[f]) for r in archives) for f in ("bytes","cel_files","cel_bytes")),
                         (9534453760,686,31164815392))
        counts = {r["gse"]:r["cel_files"] for r in archives}
        self.assertEqual(len(counts),5)
        for r in cov:
            if r["gse"] in counts:
                self.assertEqual(r["sample_columns"],counts[r["gse"]])
        direct,external = [],{}
        for t in rows("array-comparisons"):
            self.assertEqual(int(t["linked_columns"])*int(t["shared_features"]),int(t["compared_values"]))
            if t["match_rule"]=="same GSM":
                direct.append(t)
                self.assertEqual(t["equal_values"],t["compared_values"])
                self.assertEqual(t["equal_profiles"],t["linked_columns"])
            else:
                external[t["left_matrix"],t["right_matrix"]]=t["linked_columns"]
                self.assertEqual(t["equal_values"],"0")
        self.assertEqual(sum(int(t["equal_values"]) for t in direct),14649846)
        for t in rows("array-duplicates"):
            self.assertEqual(t["linked_columns"],external.pop((t["left_gse"],t["right_gse"])))
            self.assertEqual(t["equal_gzip"],"0")
            self.assertEqual(t["equal_cel"],t["linked_columns"])
            self.assertEqual(t["equal_cel_size"],t["equal_cel"])
        self.assertFalse(external)
        reuse=rows("array-reuse")
        self.assertEqual(sum(int(t["records"]) for t in reuse),270)
        self.assertEqual(sum(int(t["records"])*int(t["other_platform_label"]) for t in reuse),24)
        b=[t for t in reuse if t["gse"]=="GSE75316"]
        self.assertTrue(all("1" in (t["in_gse13067"],t["in_gse14333"]) for t in b))
        self.assertEqual(sum(int(t["records"]) for t in b if t["in_gse13067"]==t["in_gse14333"]=="1"),43)

    def test_geo_join_checks(self):
        inputs = rows("geo-join-inputs")
        self.assertEqual(len(inputs),27)
        self.assertEqual(len({r["catalog_id"] for r in inputs}),9)
        self.assertEqual(sum(int(r["checked_bytes"]) for r in inputs),729689930)
        files = {r["object_name"]:r for r in inputs}
        self.assertEqual(len(files),len(inputs))
        for name,r in files.items():
            self.assertIn(r["catalog_id"], self.added)
            self.assertIn(r["gse"], INDEX[r["catalog_id"]]["accessions"])
            self.assertEqual(r["source_url"].split("/")[-1],name)
            self.assertTrue(r["source_url"].startswith("https://ftp.ncbi.nlm.nih.gov/geo/series/"))
            if name=="GSE131907_Lung_Cancer_normalized_log2TPM_matrix.txt.gz":
                self.assertEqual((r["verification"],r["checked_bytes"]),("header prefix","2097152"))
            else:
                self.assertEqual(r["verification"],"full")
                self.assertEqual(r["object_bytes"],r["checked_bytes"])
        matrices = rows("geo-join-matrices")
        self.assertEqual(len(matrices),16)
        for r in matrices:
            self.assertEqual(files[r["object_name"]]["catalog_id"],r["catalog_id"])
            n=int(r["matrix_entries"])
            self.assertEqual(n,int(r["feature_rows"])*int(r["sample_columns"]))
            self.assertGreaterEqual(n,sum(int(r[k]) for k in ("missing_values","zero_values","noninteger_values")))
        self.assertEqual(sum(int(r["matrix_entries"]) for r in matrices),6178866804+46311041)
        raw=[r for r in matrices if r["quantity"]=="raw label"]
        self.assertEqual(sum(int(r["sample_columns"]) for r in raw),65)
        self.assertEqual(sum(int(r["noninteger_values"]) for r in raw),692307)
        self.assertEqual(sum(int(r["missing_values"]) for r in matrices),45)
        self.assertEqual(sum(int(r["date_like_labels"] or 0) for r in matrices),169)
        self.assertEqual(sum(int(r["zero_values"]) for r in matrices),5847006538+5413141)
        values=rows("geo-join-comparisons")
        for r in values:
            self.assertEqual(r["equal_values"],r["compared_values"])
            self.assertEqual(int(r["linked_columns"])*int(r["shared_features"]),int(r["compared_values"]))
            self.assertEqual(files[r["first_file"]]["gse"],files[r["second_file"]]["gse"])
        self.assertEqual(sum(int(r["equal_values"]) for r in values),19405915)
        checks={(r["gse"],r["measure"]):r for r in rows("geo-join-checks")}
        self.assertEqual(len(checks),len(rows("geo-join-checks")))
        for code,measure,total in (("GSE261004","accession-linked count files",39),
                                   ("GSE261004","accession-linked combined columns",38),
                                   ("GSE131907","composite keys linked",208506),
                                   ("GSE131907","sample errors by position",204654),
                                   ("GSE131907","tissue origin errors by position",174396),
                                   ("GSE131907","rows sharing a barcode",50879),
                                   ("GSE131907","cell keys aligned by position",1),
                                   ("GSE131907","UMI total",1395051237),
                                   ("GSE131907","largest UMI entry",34777),
                                   ("GSE146009","DS raw label pairs",15),
                                   ("GSE146009","SB raw label pairs",17)):
            self.assertEqual(int(checks[code,measure]["matched"]),total)

    def test_pride_protein_files(self):
        projects={r["pxd"]:r for r in rows("protein-projects")}
        self.assertEqual(len(projects),17)
        evidence=rows("protein-inputs")
        self.assertEqual(len({(r["pxd"],r["local_file"]) for r in evidence}),69)
        self.assertEqual(sum(int(r["bytes"]) for r in evidence),2007272310)
        self.assertEqual(Counter(r["verification"] for r in evidence),{"full":57,"member":12})
        self.assertEqual(len({r["api_file_id"] for r in evidence if r["member"]}),5)
        self.assertEqual(sum(bool(r["provider_sha1"]) and not r["member"] for r in evidence),16)
        raw=rows("protein-raw")
        self.assertEqual(len(raw),1443)
        self.assertEqual(sum(int(r["bytes"]) for r in raw),4173599134686)
        self.assertEqual(len({r["api_file_id"] for r in raw}),len(raw))
        stems=defaultdict(set)
        for t in raw:
            stems[t["pxd"]].add(t["stem_sha256"])
        for p,r in projects.items():
            self.assertEqual(len(stems[p]),int(r["raw_objects"]))
            self.assertIn(p,[v.removeprefix("PRIDE: ") for v in INDEX[r["catalog_id"]]["accessions"]])
            self.assertIs(INDEX[r["catalog_id"]]["commercial_use"],True)
            self.assertEqual(r["license"],"CC0 1.0")
        for r in evidence:
            self.assertEqual(projects[r["pxd"]]["catalog_id"],r["catalog_id"])
            self.assertRegex(r["api_file_id"],"^[a-f0-9]{64}$")
            self.assertEqual(urlsplit(r["url"]).hostname,"ftp.pride.ebi.ac.uk")
            self.assertEqual(bool(r["member"]),r["verification"]=="member")
            if r["member"]:
                self.assertRegex(r["crc32"],"^[0-9a-f]{8}$")
            else:
                self.assertEqual(r["bytes"],r["object_bytes"])

    def test_pride_design_and_processing(self):
        x=rows("protein-panel")
        self.assertEqual((len(x),sum(int(t["dda_files"]) for t in x),sum(int(t["dia_files"]) for t in x)),(58,112,107))
        self.assertEqual(len(set(r["cellosaurus"] for r in x if r["cellosaurus"])),28)
        self.assertEqual(sum(int(r["subtype_needs_review"]) for r in x),8)
        self.assertEqual(Counter(t["label_check"] for t in rows("protein-h69")),
                         {"match":13,"conflict":5,"control":3})
        self.assertEqual(sum(int(r["design_rows"]) for r in rows("protein-multiplex")),1152)
        self.assertEqual(sum(int(t["selected"]) for t in rows("protein-rectal")),114)
        bad=rows("protein-hct116")
        self.assertEqual(tuple(sum(int(t[k]) for t in bad) for k in
            ("measurement_columns","direct_raw","prefix_raw","unmatched_raw","malformed_values")),(56,20,15,21,18955))
        coverage=rows("protein-coverage")
        self.assertEqual(sum(int(t["inspected_bytes"]) for t in coverage),2007272310)
        for t in rows("protein-reuse"):
            n=int(t["common_features"])*int(t["common_columns"])
            self.assertEqual(int(t["paired_positions"]),n)
            self.assertEqual(sum(int(t[k]) for k in ("both_numeric","both_missing","one_missing")),n)
            self.assertLessEqual(int(t["equal_numeric"]),int(t["both_numeric"]))

    def test_pride_panels_and_sensitivity(self):
        meta = {r["matrix"]:r for r in rows("protein-matrices")}
        self.assertEqual(len({r["pxd"] for r in meta.values()}),11)
        self.assertEqual(Counter(r["output_type"] for r in meta.values()),{"source columns":23,"quartiles":8})
        self.assertEqual(tuple(sum(int(t[k]) for t in meta.values()) for k in
                       ("feature_rows","source_positions","numeric_positions","missing_positions","zero_positions")),
                       (212772,10778365,9190347,1588018,3422680))
        channels=defaultdict(list)
        for t in rows("protein-channels"):
            channels[t["matrix"]].append(int(t["output_column"]))
        self.assertEqual(set(channels),set(meta))
        for name,m in meta.items():
            self.assertEqual(channels[name],list(range(int(m["output_columns"]))))
            cells=int(m["feature_rows"])*int(m["source_columns"])
            self.assertEqual(cells,int(m["source_positions"]))
            self.assertEqual(int(m["numeric_positions"])+int(m["missing_positions"]),cells)
        hit=rows("protein-conjectures")
        self.assertEqual(len(hit),2*len(meta))
        self.assertEqual({r["query_symbol"] for r in hit if int(r["matched_rows"])},{"MITD1"})
        keys={r["catalog_id"] for r in hit if int(r["matched_rows"])}
        self.assertEqual(len(keys),8)
        self.assertTrue(keys<={r["catalog_id"] for r in rows("conjecture-sources") if r["conjecture_id"]=="322"
                              and r["relationship"]=="independent_context"})
        for r in rows("protein-lfq"):
            self.assertEqual(int(r["positive_positions"])+int(r["zero_positions"]),int(r["total_positions"]))
            self.assertTrue(0<int(r["unflagged_positive_medians"])<=int(r["positive_medians"])<=int(r["feature_rows"]))
        eligible=[v for v in rows("protein-detection") if v["matrix"]=="PXD031705_specimen"]
        self.assertEqual(tuple(sum(int(t[k]) for t in eligible) for k in
                         ("measured_units","zero_units","numeric_outputs","positive_only_medians")),(340,339,4,0))

    def test_cms_raw_and_atlas_evidence(self):
        site = "zenodo-7760264-crc-visium-pathology"
        cx = "cellxgene-crc-cms-visium"
        files = rows("cms-files")
        self.assertEqual(Counter(x["role"] for x in files), {
            "annotation":1, "section":14, "atlas":14, "slide":4, "external analysis":5})
        self.assertEqual(len({x["cache_key"] for x in files}),len(files))
        full = [x for x in files if x["verification"]=="full"]
        self.assertEqual(sum(int(x["object_bytes"])for x in full),1928858252)
        links = {x["version"]:x for x in rows("expression-checks") if x["catalog_id"]==cx}
        self.assertEqual(len(links),14)
        for key in (site,cx):
            self.assertEqual(INDEX[key]["license"],"CC BY 4.0")
            self.assertEqual(sum(int(t["object_bytes"])for t in files if t["catalog_id"]==key),
                             INDEX[key]["size_bytes"])
        for x in files:
            role = x["role"]
            if role in ("section","atlas"):
                self.assertRegex(x["section"],"^S0[1-7][AB]$")
                self.assertEqual(x["section"][:-1],x["replicate_group"])
                self.assertIn(x["version"],links)
            if role=="atlas":
                for a,b in (("url","url"),("asset_bytes","object_bytes"),("sha256","sha256")):
                    self.assertEqual(links[x["version"]][a],x[b])
            else:
                self.assertRegex(x["provider_md5"],r"^[a-f0-9]{32}$")
                self.assertEqual(x["catalog_id"],site)
            if role in ("external analysis","slide"):
                self.assertEqual((x["verification"],x["checked_bytes"]),("prefix","65536"))
                self.assertLess(65536,int(x["object_bytes"]))
            else:
                self.assertEqual((x["verification"],x["checked_bytes"]),("full",x["object_bytes"]))
        sections = {r["section"]:r for r in rows("cms-sections")}
        self.assertEqual((len(sections),{r["version"]for r in sections.values()}),(14,set(links)))
        for name,n in {"array_positions":69888,"tissue_spots":20733,"excluded_spots":1241,
                       "blank_spots":8,"annotated_spots":19484,"scored_spots":20654,
                       "equal_positions":2478158592,"shared_nonzero":164443108,
                       "shared_counts":426527402,"tissue_counts":227825564,
                       "tissue_nonzero":77831016}.items():
            self.assertEqual(sum(int(v[name])for v in sections.values()),n,name)
        by_section = defaultdict(dict)
        for x in rows("cms-pathology"):
            self.assertEqual(x["version"],sections[x["section"]]["version"])
            self.assertNotIn(x["category"],by_section[x["section"]])
            by_section[x["section"]][x["category"]]=x
            good = x["category"] not in ("exclude","(blank)","unassigned") and int(x["tissue_spots"])>=10
            self.assertEqual(int(x["eligible"]),int(good))
        for k,r in sections.items():
            self.assertEqual(r["formats_checked"],"h5 and mtx")
            self.assertEqual(int(r["array_positions"])*int(r["shared_features"]),int(r["equal_positions"]))
            self.assertEqual((r["source_features"],r["atlas_features"],r["shared_features"],r["same_row"],
                              r["same_symbol"]),("36601","35477","35459","3","23200"))
            self.assertEqual(r["annotated_spots"],links[r["version"]]["eligible_rows"])
            self.assertEqual([(x["role"],x["version"]) for x in files if x["section"]==k],
                             [("section",r["version"]),("atlas",r["version"])])
            cats=by_section[k]
            self.assertEqual(cats["all annotated"]["tissue_spots"],r["annotated_spots"])
            for f,total in (("tissue_spots","tissue_spots"),("scored_spots","scored_spots"),("sum_counts","tissue_counts")):
                self.assertEqual(sum(int(x[f])for label,x in cats.items()if label!="all annotated"),int(r[total]))
        comparisons=rows("cms-comparisons")
        self.assertEqual(len(comparisons),357)
        distances=defaultdict(list)
        for r in comparisons:
            a,b=r["first_section"],r["second_section"]
            self.assertLess(a,b)
            self.assertEqual(a[:-1]==b[:-1],r["same_donor"]=="1")
            for key,count in ((a,"first_umis"),(b,"second_umis")):
                ref=by_section[key][r["category"]]
                self.assertEqual(ref["eligible"],"1")
                self.assertEqual(ref["sum_counts"],r[count])
                self.assertLessEqual(int(r["shared_positive"]),int(ref["detected_features"]))
            self.assertTrue(0<=float(r["total_variation"])<=1)
            if r["category"]=="all annotated":
                distances[int(r["same_donor"])].append(float(r["total_variation"]))
        self.assertEqual((len(distances[0]),len(distances[1])),(84,7))
        self.assertLess(max(distances[1]),min(distances[0]))

    def test_cms_feature_observations(self):
        test=rows("cms-features")
        self.assertEqual(len(test),252)
        self.assertEqual(len({(r["section"],r["ensembl"],r["stratum"])for r in test}),len(test))
        for x in test:
            if x["query_symbol"]=="LINC03112":
                self.assertEqual((x["ensembl"],x["coverage"],x["detected_spots"],x["umi"]),
                                 ("ENSG00000289007","neither","",""))
                continue
            self.assertLessEqual(int(x["detected_spots"]),min(int(x["spots"]),int(x["umi"])))
        for key,positive,n in (("all annotated",4704,6087),("all tissue",4971,6411)):
            y=[x for x in test if x["stratum"]==key and x["ensembl"]=="ENSG00000158411"]
            self.assertEqual(len(y),14)
            self.assertEqual(sum(int(x["detected_spots"]) for x in y),positive)
            self.assertEqual(sum(int(x["umi"]) for x in y),n)

if __name__ == "__main__":
    unittest.main()
