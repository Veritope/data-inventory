"""Check a catalog publication before committing or after fetching its remote copy.

Run at the repository root. Git stays on its current branch. This does not stage,
commit, push, or fetch. A temporary directory holds the reconstructed outputs.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
OUTPUTS = ("README.md", "index.json", "index.csv", "stats.json", "by-category.md", "by-program.md")
CATEGORY = re.compile(r"catalog/([a-z0-9-]+)\.ya?ml")


def git(*args: str) -> bytes:
    return subprocess.check_output(["git", *args], cwd=ROOT)


def ref(name: str) -> str:
    return git("rev-parse", "--verify", name).decode().strip()


def blob(tree: str, path: str) -> bytes:
    return git("cat-file", "blob", f"{tree}:{path}")


def records(tree: str) -> dict:
    rows = json.loads(blob(tree, "index.json"))
    if not isinstance(rows, list):
        raise ValueError("Expected an array in index.json")
    result = {}
    for row in rows:
        key = row.get("id") if isinstance(row, dict) else None
        if not isinstance(key, str) or not key or key in result:
            raise ValueError(f"Missing or duplicate catalog ID {key!r}")
        result[key] = row
    return result


def same(a: dict, b: dict) -> bool:
    # Python equality alone would treat a boolean as the integer 0 or 1.
    return json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def describe(keys: set[str]) -> str:
    sample = sorted(keys)[:8]
    return ", ".join(sample) + (" …" if len(keys) > len(sample) else "")


def compare(before: dict, after: dict, added: set[str], amended: set[str]) -> None:
    new = after.keys() - before.keys()
    gone = before.keys() - after.keys()
    changed = {k for k in before.keys() & after.keys() if not same(before[k], after[k])}
    problems = {
        "Unexpected additions": new - added,
        "Missing additions": added - new,
        "Removed records": gone,
        "Unexpected changes": changed - amended,
        "Missing amendments": amended - changed,
    }
    failures = [f"{label} ({len(ids)}) {describe(ids)}" for label, ids in problems.items() if ids]
    if failures:
        raise ValueError("\n".join(failures))


def check_files(base: str, tree: str, expected_categories: set[str]) -> None:
    diff = git("diff-tree", "-r", "--no-renames", "--no-commit-id", "--name-only", "-z", base, tree)
    paths = set(diff.decode().split("\0")) - {""}
    categories = set()
    for path in sorted(paths):
        if git("ls-tree", tree, "--", path).split(b" ", 1)[0] != b"100644":
            raise ValueError(f"Expected a regular catalog file at {path!r}")
        if path in OUTPUTS:
            continue
        match = CATEGORY.fullmatch(path)
        if not match:
            raise ValueError(f"Unrelated staged path {path!r}")
        categories.add(match.group(1))
    if categories != expected_categories:
        raise ValueError("Changed YAML categories do not match the declared records")

    # Start from the old README so a manual edit outside the snapshot cannot slip in.
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        (root / "catalog").mkdir()
        (root / "scripts").mkdir()
        builder = root / "scripts/build_index.py"
        shutil.copyfile(ROOT / "scripts/build_index.py", builder)
        (root / "README.md").write_bytes(blob(base, "README.md"))
        files = git("ls-tree", "-r", "--name-only", "-z", tree, "catalog/").decode()
        for path in files.split("\0"):
            if CATEGORY.fullmatch(path):
                (root / path).write_bytes(blob(tree, path))
        subprocess.run([sys.executable, "-B", str(builder)], cwd=root, check=True,
                       stdout=subprocess.DEVNULL)
        stale = [name for name in OUTPUTS if (root / name).read_bytes() != blob(tree, name)]
        if stale:
            raise ValueError("Rebuild and stage the catalog outputs. Differences in " + ", ".join(stale))


def check(added: set[str], amended: set[str], published: bool) -> None:
    if not (added or amended) or added & amended:
        raise ValueError("Name at least one dataset. List each ID under only one option.")
    head = ref("HEAD")
    remote = ref("refs/remotes/origin/main")
    if published:
        if len(git("rev-list", "--parents", "-n", "1", head).split()) != 2:
            raise ValueError("Expected a single catalog commit with one parent")
        if subprocess.run(["git", "merge-base", "--is-ancestor", head, remote], cwd=ROOT).returncode:
            raise ValueError("The fetched origin/main does not contain this commit")
        base, tree = ref(head + "^"), head
    else:
        if head != remote:
            raise ValueError("HEAD differs from the fetched origin/main. Recheck the latest catalog.")
        untracked = git("ls-files", "--others", "--exclude-standard", "-z", "--", "catalog/")
        if untracked or git("diff", "--name-only", "-z", "--", "catalog/", *OUTPUTS, "scripts/build_index.py"):
            raise ValueError("Unstaged catalog or builder changes. Review the files and stage the intended changes.")
        base, tree = head, git("write-tree").decode().strip()

    before, after = records(base), records(tree)
    compare(before, after, added, amended)
    ids = added | amended
    if published:
        latest = records(remote)
        mismatched = {key for key in ids if key not in latest or not same(after[key], latest[key])}
        if mismatched:
            raise ValueError("Published fields differ on origin/main for " + describe(mismatched))
        print(f"Verified commit {head} on fetched main {remote}")
    else:
        check_files(base, tree, {after[k]["category"] for k in ids})
        if (head != ref("HEAD") or tree != git("write-tree").decode().strip()
                or remote != ref("refs/remotes/origin/main")):
            raise ValueError("Checkout, staging area or upstream changed during verification. Check again.")
        print(f"Checked staged tree {tree} against {base}")
    print(f"{len(added)} added, {len(amended)} amended, {len(before) - len(amended)} preserved")
    for key in sorted(ids):
        print(key)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--add", action="extend", nargs="+", default=[], metavar="ID", help="New public dataset IDs")
    parser.add_argument("--amend", action="extend", nargs="+", default=[], metavar="ID", help="Existing IDs with verified revisions")
    parser.add_argument("--published", action="store_true", help="Compare HEAD to a freshly fetched origin/main")
    args = parser.parse_args()
    try:
        check(set(args.add), set(args.amend), args.published)
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
        print(f"Catalog check failed. {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
