"""Release integrity and evidence semantics for the public cancer driver lookup."""
import importlib.util
import json
from pathlib import Path
import shutil
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "collections" / "cancer-drivers"
SPEC = importlib.util.spec_from_file_location("cancer_driver_reader", HERE / "query.py")
reader = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(reader)


class DriverEvidence(unittest.TestCase):
    def test_release_and_catalog(self):
        catalog = {r["id"] for r in json.loads((ROOT / "index.json").read_text(encoding="utf-8"))}
        result = reader.verify(catalog=catalog)
        self.assertEqual(result["symbols"], 41)
        self.assertGreater(result["resources"], 14000)
        self.assertGreater(result["links"], 60000)

    def test_exact_identifiers(self):
        self.assertEqual(reader.resolve(["HER2", "p53", "P04637", "HGNC:11998", "7157",
                                         "ENSG00000141510", "BCR-ABL", "LKB1"]),
                         {"ERBB2", "TP53", "BCR::ABL1", "STK11"})
        self.assertEqual(reader.resolve(["NTRK", "TEAD", "NTRK3"]),
                         {"NTRK-family", "TEAD-family", "NTRK3"})
        with self.assertRaises(ValueError):
            reader.resolve(["ambiguous-substring"])

    def test_same_resource_and_joint_event(self):
        pairs = reader.search(["TP53", "APC", "KRAS"], shared=True,
                              roles=["paired_adjacent_rna"], providers=["pancan"])
        self.assertEqual(len(pairs), 45)
        self.assertEqual(len({r["accession"] for r in pairs}), 15)
        triple = reader.search(["TP53+KRAS+APC"], providers=["cBioPortal"])
        self.assertIn("coadread_tcga_pan_can_atlas_2018", {r["accession"] for r in triple})
        self.assertEqual({r["role"] for r in triple}, {"triple_mutation"})
        self.assertEqual({r["role"] for r in reader.search(["CDKN2A+MTAP"],
                         providers=["cBioPortal"])}, {"joint_deep_deletion"})
        with self.assertRaises(ValueError):
            reader.search(["TP53", "p53"], shared=True)

    def test_fusion_order_and_registry_boundaries(self):
        found = reader.search(["BCR::ABL1"], providers=["Gao"])
        self.assertEqual([(r["accession"], r["role"]) for r in found],
                         [("LAML", "ordered_rna_fusion")])
        records = reader.search(["TP53"], providers=["ClinicalTrials"], layers=["all"])
        self.assertIn("numeric_with_denominator", {x["role"] for x in records})
        self.assertLessEqual({r["layer"] for r in records}, {"registry", "lead"})

    def test_scopes(self):
        seen = reader.search(["TP53", "APC", "KRAS"])
        self.assertTrue(all(r["layer"] == "reported" and
                            r["scope"] not in reader.SCOPES_HIDDEN for r in seen))
        self.assertTrue(reader.search(["KRAS"], providers=["DepMap"], scopes=["model"]))
        self.assertFalse(reader.search(["KRAS"], providers=["DepMap"]))
        subset = reader.search(["NTRK1"], providers=["PDC-Protein"], roles=["primary_ms"])
        self.assertIn("PDC000771", {r["accession"] for r in subset})
        with self.assertRaises(ValueError):
            reader.search(["APC"], scopes=["bad_scope"])

    def test_context_and_reuse(self):
        resources = reader.index("resources", "resource", HERE)
        for first, second in [("PDC000270", "PDC000629"), ("PDC000762", "PDC000771")]:
            self.assertEqual(resources["PDC-Protein/" + first]["overlap_hint"],
                             resources["PDC-Protein/" + second]["overlap_hint"])
        direct = reader.search(["TP53"], layers=["reference"], roles=["direct_human_kd"])
        self.assertTrue(direct)
        self.assertFalse(reader.search(["TP53"], layers=["reference"],
                                       roles=["several_documents_kd"]))
        self.assertTrue(reader.search(["EGFR"], layers=["reference"],
                                      roles=["several_documents_kd"]))

    def test_second_partner_filters(self):
        rows = reader.search(["ALK", "RET", "ROS1", "NTRK1", "NTRK2", "NTRK3"],
                             providers=["cBioPortal"], roles=["sv_second_partner"])
        self.assertEqual({r["marker"] for r in rows},
                         {"ALK", "RET", "ROS1", "NTRK1", "NTRK2", "NTRK3"})

    def test_file_inventory(self):
        records = reader.objects("PDC000771", assays=["dia"], scopes=["all"])
        self.assertEqual(len(records), 2)
        self.assertEqual({r["level"] for r in records}, {"file"})
        self.assertEqual(len(reader.objects("PanCan", providers=["GDC"])), 8)
        self.assertEqual(len(reader.objects("all", providers=["CELLxGENE"])), 256)
        self.assertEqual(len(reader.objects("all", providers=["DepMap"])), 0)
        with self.assertRaisesRegex(ValueError, "size mismatch"):
            reader.file_check("pa/source-mc3.json", HERE / "README.md")
        with self.assertRaises(ValueError):
            reader.objects("missing_accession")

    def test_release_checks(self):
        files = reader.objects("CPTAC-2", providers=["GDC"]) + reader.objects("CPTAC-3", providers=["GDC"])
        self.assertEqual(len({r["file_id"] for r in files}), 7657)
        self.assertEqual(sum(int(r["bytes"]) for r in files), 20763495402)
        self.assertEqual({r["level"] for r in files}, {"file"})
        self.assertEqual({r["assay"] for r in files}, {"cn", "rna", "maf"})
        self.assertTrue(all(r["receipt"] == "cptobj/" + r["file_id"] + ".json" for r in files))

    def test_modality_boundaries(self):
        triplets = reader.search(["TP53+KRAS+APC"], providers=["cBioPortal"])
        self.assertEqual(len(triplets), 123)
        pan = reader.search(["TP53+KRAS+APC"], providers=["PanCan"], roles=["three_mc3_calls"])
        self.assertEqual({r["accession"] for r in pan},
                         {"COAD", "READ", "LUAD", "LUSC", "PAAD", "STAD", "UCEC"})
        star = reader.search(["APC"], providers=["CPTAC"], roles=["paired_solid_tpm"])
        self.assertEqual(len(star), 6)
        loss = reader.search(["CDKN2A+MTAP"], providers=["PanCan"], roles=["joint_modal_zero"])
        self.assertEqual(len(loss), 24)
        self.assertFalse(reader.search(["AR"], providers=["PanCan"], roles=["absolute_span"]))
        self.assertTrue(reader.search(["AR"], providers=["PanCan"], roles=["snp6_span"]))
        self.assertTrue(reader.search(["TP53"], providers=["PanCan"], roles=["call_with_loh"]))
        linked = reader.search(["APC"], providers=["PDC-Protein"], roles=["four_modalities"])
        self.assertTrue(linked)

    def test_matched_star_files(self):
        files = [x for x in reader.objects("all", providers=["GDC"], assays=["rna"])
                 if x["accession"].startswith("TCGA-")]
        self.assertEqual(len({x["file_id"] for x in files}), 1312)
        self.assertEqual(sum(int(x["bytes"]) for x in files), 5560265233)
        self.assertTrue(all(x["receipt"] == "tcstar-obj/" + x["file_id"] + ".json" and
                            x["manifest"] == "tcstar-manifest/" + x["accession"] + ".json"
                            for x in files))
        hits = reader.search(["TP53", "APC", "KRAS"], shared=True, roles=["star_aliquot_pairs"])
        self.assertEqual(len(hits), 45)
        self.assertEqual({r["provider"] for r in hits}, {"PanCan"})
        self.assertNotIn("CHOL", {r["accession"] for r in hits})

    def test_pdc_assembly_roles(self):
        ntrk3 = reader.search(["NTRK3"], roles=["paired_ms"], providers=["PDC-Protein"])
        self.assertEqual({r["accession"] for r in ntrk3}, {"PDC000563"})
        self.assertFalse(reader.search(["NTRK1"], roles=["paired_ms"]))
        primary = reader.search(["APC"], roles=["modified_primary"])
        paired = reader.search(["APC"], roles=["modified_paired"])
        self.assertEqual(len(paired), 15)
        self.assertEqual({r["provider"] for r in primary + paired}, {"PDC-Modification"})
        self.assertLess({r["resource"] for r in paired}, {r["resource"] for r in primary})
        self.assertTrue(all(any(q.startswith("pdcfiles/") for q in r["checks"].split("|"))
                            for r in primary + paired))
        self.assertFalse(reader.search(["APC"], roles=["modified_paired"], providers=["PDC-Protein"]))
        files = reader.objects("all", providers=["PDC"], scopes=["all"])
        self.assertEqual(sum(x["level"] == "file" for x in files), 177)

    def test_count_matrix_reconciliation(self):
        records = {r["source"] for r in reader.records("checks")}
        observed = [x for x in reader.records("evidence")
                    if x["role"] in {"positive_cell_or_nucleus", "positive_spatial"}]
        self.assertEqual(len(observed), 2799 + 3427)
        self.assertEqual(len({x["resource"] for x in observed}), 157)
        for key in {x["resource"] for x in observed}:
            name = key.split("/")[1] + ".json"
            self.assertIn("cxraw/" + name, records)
            self.assertIn("cxcontext/" + name, records)

    def test_context_sensitivity(self):
        self.assertEqual(len(reader.search(["KRAS"], roles=["paired_unshared_ms"])), 16)
        self.assertEqual(len(reader.search(["TP53"], roles=["paired_unshared_ms"])), 13)
        self.assertEqual(len(reader.search(["APC"], roles=["paired_unshared_ms"])), 14)
        all_roles = {r["role"] for r in reader.search(["TP53"], providers=["PanCan"])}
        self.assertTrue({"stage_mc3", "stage_purity_mc3"} <= all_roles)
        for gene in ("TP53", "APC", "TEAD3"):
            self.assertEqual(len(reader.search([gene], roles=["immune_study_tpm"])), 3)
        for gene, roles in [("KRAS", {"location_if_uncertain"}), ("APC", {"location_if"}),
                            ("TEAD3", set())]:
            hits = reader.search([gene], layers=["reference"], providers=["HPA"])
            self.assertEqual({x["role"] for x in hits if x["accession"] == "subcellular_location"},
                             roles)

    def test_source_safety(self):
        for item in reader.records("resources"):
            for field in ("title", "context", "accession", "overlap_hint"):
                self.assertFalse(item[field].startswith(("=", "+", "@")))
            self.assertNotRegex(item["title"], r"[\x00-\x1f\u200b\u202e]")
        for record in reader.records("checks"):
            self.assertNotRegex(record["url"].lower(), "x-amz-|signature=|access_token=|api_key=")

    def test_tamper_detection(self):
        with tempfile.TemporaryDirectory() as tmp:
            copy = Path(tmp) / "collection"
            shutil.copytree(HERE, copy)
            with (copy / "genes.tsv").open("a", encoding="utf-8") as f:
                f.write("changed\n")
            with self.assertRaisesRegex(ValueError, "Checksum mismatch"):
                reader.verify(copy)


if __name__ == "__main__":
    unittest.main()
