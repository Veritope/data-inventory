"""Offline publication checks in a fresh repository containing only synthetic records."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import yaml


SOURCE = Path(__file__).resolve().parents[1] / "scripts"


def item(name, category="reference"):
    return {
        "id": name, "name": name.title(), "description": "Example aggregate",
        "category": category, "species": ["human"], "license": "unknown", "access": "open",
        "landing_url": "https://example.org/" + name, "relevance": {"programs": ["design"]},
        "provenance": {"verified_on": "2026-01-01"}, "caveats": "Reviewed",
    }


class CatalogPublishTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
        self.env.update(GIT_CONFIG_NOSYSTEM="1", GIT_CONFIG_GLOBAL=os.devnull)
        self.git("init", "-q")
        self.git("config", "user.name", "Catalog test")
        self.git("config", "user.email", "test@example.org")
        self.git("config", "core.autocrlf", "false")
        (self.root / "scripts").mkdir()
        for script in ["build_index.py", "check_catalog_publish.py"]:
            shutil.copyfile(SOURCE / script, self.root / "scripts" / script)
        (self.root / "catalog").mkdir()
        (self.root / "README.md").write_text("Intro\n<!-- SNAPSHOT:START -->\n<!-- SNAPSHOT:END -->\n")
        self.originals = [item("old-one"), item("old-two")]
        self.stage(self.originals)
        self.base = self.commit()
        self.upstream(self.base)

    def git(self, *args):
        return subprocess.check_output(["git", *args], cwd=self.root, env=self.env, text=True).strip()

    def stage(self, rows):
        for group in {r["category"] for r in rows}:
            records = [r for r in rows if r["category"] == group]
            (self.root / "catalog" / (group + ".yaml")).write_text(yaml.safe_dump(records))
        subprocess.run([sys.executable, "-B", "scripts/build_index.py"], cwd=self.root, env=self.env,
                       check=True, stdout=subprocess.DEVNULL)
        self.git("add", "--all")

    def commit(self):
        self.git("commit", "-qm", "Synthetic catalog")
        return self.git("rev-parse", "HEAD")

    def upstream(self, sha):
        self.git("update-ref", "refs/remotes/origin/main", sha)

    def check(self, *args, failure=None):
        def state():
            return self.git("write-tree"), self.git("rev-parse", "HEAD"), self.git("status", "--porcelain")
        before = state()
        p = subprocess.run([sys.executable, "-B", "scripts/check_catalog_publish.py", *args],
                           cwd=self.root, env=self.env, capture_output=True, text=True)
        self.assertEqual(before, state())
        self.assertEqual(p.returncode, 1 if failure else 0, p.stderr)
        if failure:
            self.assertIn(failure, p.stderr)
        return p.stderr if failure else p.stdout

    def test_two_additions_and_two_unrelated_reversions(self):
        stale = [dict(r, caveats="Older summary") for r in self.originals]
        self.stage(stale + [item("new-one", "structure"), item("new-two", "structure")])
        error = self.check("--add", "new-one", "new-two", failure="Unexpected changes (2)")
        self.assertIn("old-one, old-two", error)

    def test_readback_catches_later_reversion_even_with_ancestry(self):
        self.stage([dict(r, caveats="Corrected") for r in self.originals])
        self.check("--amend", "old-one", "old-two")
        pushed = self.commit()
        self.stage(self.originals + [item("new")])
        self.upstream(self.commit())
        self.git("switch", "--detach", "--quiet", pushed)
        self.check("--published", "--amend", "old-one", "old-two", failure="Published fields differ")

    def test_multiple_categories_and_concurrent_unrelated_addition(self):
        rows = self.originals + [item("new-one"), item("new-two", "structure")]
        self.stage(rows)
        self.assertIn("2 added", self.check("--add", "new-one", "new-two"))
        published = self.commit()
        self.stage(rows + [item("later")])
        self.upstream(self.commit())
        self.git("switch", "--detach", "--quiet", published)
        self.assertIn(published, self.check("--add", "new-one", "--add", "new-two", "--published"))

    def test_mixed_and_undeclared_amendment(self):
        self.stage([dict(self.originals[0], caveats="Verified"), self.originals[1], item("another")])
        self.check("--add", "another", failure="Unexpected changes (1)")
        self.check("--amend", "old-one", failure="Unexpected additions (1)")
        self.check("--add", "another", "--amend", "old-one")

    def test_removal_even_with_known_addition(self):
        self.stage([self.originals[0], item("new")])
        self.check("--add", "new", failure="Removed records (1) old-two")

    def test_declarations_must_be_exact(self):
        self.stage(self.originals + [item("new")])
        self.check(failure="Name at least one")
        self.check("--add", "new", "--amend", "new", failure="only one option")
        self.check("--add", "new", "absent", failure="Missing additions")
        self.check("--add", "new", "--amend", "old-one", failure="Missing amendments")

    def test_duplicate_id_in_index(self):
        self.stage(self.originals + [item("new")])
        path = self.root / "index.json"
        rows = json.loads(path.read_bytes())
        path.write_text(json.dumps(rows + rows[-1:]))
        self.git("add", "--", "index.json")
        self.check("--add", "new", failure="duplicate catalog ID")

    def test_data_type_substitution(self):
        self.stage(self.originals + [item("new")])
        path = self.root / "index.json"
        rows = json.loads(path.read_bytes())
        next(r for r in rows if r["id"] == "old-one")["open_access"] = 1
        path.write_text(json.dumps(rows))
        self.git("add", "--", "index.json")
        self.check("--add", "new", failure="Unexpected changes (1) old-one")

    def test_unstaged_and_unrelated_changes(self):
        self.stage(self.originals + [item("new")])
        path = self.root / "catalog" / "reference.yaml"
        path.write_text(path.read_text() + "\n")
        self.check("--add", "new", failure="Unstaged")
        self.git("add", "--", "catalog/reference.yaml")
        (self.root / "catalog" / "notes.yaml").write_text("[]")
        self.check("--add", "new", failure="Unstaged")
        (self.root / "notes.txt").write_text("Unrelated")
        self.git("add", "--all")
        self.check("--add", "new", failure="Unrelated staged path")

    def test_rebuilt_files_include_readme_and_csv(self):
        self.stage(self.originals + [item("new")])
        for name in ("README.md", "index.csv", "stats.json"):
            path = self.root / name
            path.write_bytes(b"stale\n" + path.read_bytes())
        self.git("add", "--all")
        error = self.check("--add", "new", failure="Differences in README.md, index.csv, stats.json")
        self.assertNotIn("old-two", error)

    def test_index_with_different_source_values(self):
        self.stage(self.originals + [item("new")])
        path = self.root / "catalog/reference.yaml"
        path.write_text(path.read_text().replace("Reviewed", "Previous", 1))
        self.git("add", "--all")
        self.check("--add", "new", failure="Differences in index.json")

    def test_fetched_base_and_commit_ancestry(self):
        self.stage(self.originals + [item("new")])
        head = self.commit()
        self.check("--add", "new", failure="HEAD differs")
        self.check("--published", "--add", "new", failure="does not contain")
        self.upstream(head)
        self.check("--published", "--add", "new")


if __name__ == "__main__":
    unittest.main()
