#!/usr/bin/env python3
"""Offline accession lookup for human oncology. Python 3.10+ and the standard library."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parent
LAYERS = ("reported", "axis", "reference", "registry", "lead")
SPECIAL = ("BCR::ABL1", "CDKN2A+MTAP", "TP53+KRAS+APC", "NTRK-family", "TEAD-family")
SCOPES_HIDDEN = {"mixed_or_xenograft", "model_or_mixed", "model", "unclassified"}
ORDER = ("PanCan", "CPTAC", "PDC-Protein", "PDC-Modification", "Gao", "GDC", "PDC", "cBioPortal", "CELLxGENE", "GTEx", "HPA")
FIELDS = ("marker", "resource", "layer", "role", "provider", "accession", "scope",
          "title", "context", "overlap_hint", "catalog_ids", "url", "checks")
COUNTS = ("marker", "layer", "provider", "role", "scope", "resources")
OBJECT_FIELDS = ("provider", "accession", "assay", "file_type", "file_id", "level", "scope",
                 "bytes", "md5", "receipt", "manifest", "url")
HEX64 = re.compile(r"[0-9a-f]{64}")


def records(name, folder=ROOT):
    with (folder / (name + ".tsv")).open(encoding="utf-8", newline="") as fh:
        for position, row in enumerate(csv.DictReader(fh, delimiter="\t"), 2):
            if None in row or None in row.values():
                raise ValueError(f"Invalid columns in {name}.tsv at line {position}")
            yield row


def markers(folder=ROOT):
    """Resolve exact identifiers. A family reference is never expanded into individual hits."""
    result = {k.casefold(): k for k in SPECIAL}
    for row in records("genes", folder):
        keys = [row[k] for k in ("symbol", "alias", "hgnc_id", "ensembl_gene", "entrez_id")]
        for name in keys + row["uniprot"].split("|"):
            if name and result.setdefault(name.casefold(), row["symbol"]) != row["symbol"]:
                raise ValueError(f"Ambiguous identifier {name}")
    result.update({"bcr-abl": "BCR::ABL1", "bcr-abl1": "BCR::ABL1",
                   "β-catenin": "CTNNB1", "pi3kα": "PIK3CA", "er": "ESR1",
                   "tead": "TEAD-family", "ntrk": "NTRK-family"})
    return result


def resolve(values, folder=ROOT):
    lut = markers(folder)
    found = set()
    for key in values:
        match = lut.get(key.strip().casefold())
        if not match:
            raise ValueError(f"Unknown marker {key!r}. Use --list to see genes and event keys.")
        found.add(match)
    return found


def index(name, key, folder):
    table = {}
    for row in records(name, folder):
        label = row[key]
        if not label or label in table:
            raise ValueError(f"Missing or repeated {key} in {name}.tsv")
        table[label] = row
    return table


def check(value, message):
    if not value:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify(folder=ROOT, catalog=None):
    """Check the release manifest, linked rows, requests and ordered range receipts offline."""
    manifest = {}
    for line in (folder / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        check(HEX64.fullmatch(digest) and name not in manifest and
              re.fullmatch(r"[a-zA-Z0-9_.-]+", name) and not name.startswith("."),
              "Invalid checksum manifest")
        path = folder / name
        check(path.is_file() and not path.is_symlink() and sha(path.read_bytes()) == digest,
              f"Checksum mismatch for {name}")
        manifest[name] = digest
    expected = {"genes.tsv", "resources.tsv", "roles.tsv", "evidence.tsv", "checks.tsv",
                "post-bodies.tsv", "byte-ranges.tsv", "objects.tsv", "query.py", "README.md"}
    check(set(manifest) == expected, "Incomplete manifest")
    genes = index("genes", "symbol", folder)
    check(len(genes) == 41 and len({x["ensembl_gene"] for x in genes.values()}) == 41,
          "Unexpected gene list")
    recognized = set(markers(folder).values())
    roles = index("roles", "role", folder)
    sources = index("checks", "source", folder)
    resources = index("resources", "resource", folder)
    refs, seen, present, links, used_roles = set(), set(), set(), set(), set()
    for key, row in sources.items():
        addr = urlsplit(row["url"])
        check(addr.scheme == "https" and addr.hostname and not addr.username and
              not addr.password and HEX64.fullmatch(row["sha256"]) and int(row["bytes"]) > 0,
              f"Invalid receipt {key}")
    requests = index("post-bodies", "source", folder)
    check(requests.keys() == {k for k, v in sources.items() if v["mode"] == "post"},
          "POST receipt list differs from the body table")
    for key, row in requests.items():
        check(sha(row["json"].encode()) == row["request_sha256"] == sources[key]["request_sha256"]
              and json.loads(row["json"])["studyIds"], f"Request mismatch for {key}")
    chunks = defaultdict(list)
    for row in records("byte-ranges", folder):
        key = row["source"]
        left, right = int(row["start"]), int(row["end_inclusive"])
        check(int(row["ordinal"]) == len(chunks[key]) and 0 <= left <= right
              and HEX64.fullmatch(row["range_sha256"]), f"Bad range for {key}")
        chunks[key].append([left, right, row["range_sha256"]])
    check(chunks.keys() == {k for k, v in sources.items() if v["mode"] == "ranges"},
          "Missing range ledger")
    for key, segments in chunks.items():
        digest = sha(json.dumps(segments, separators=(",", ":")).encode())
        check(sources[key]["sha256"] == digest and
              sum(b - a + 1 for a, b, _ in segments) == int(sources[key]["bytes"]),
              f"Range receipt mismatch for {key}")
    files = set()
    for row in records("objects", folder):
        tag = row["provider"], row["accession"], row["file_id"]
        mode = row["level"]
        check(tag not in files and all(tag) and mode in ("file", "ranges", "listing") and
              row["url"].startswith("https://") and int(row["bytes"]) > 0 and
              (not row["md5"] or re.fullmatch("[a-f0-9]{32}", row["md5"])), "Invalid file entry")
        files.add(tag)
        if row["manifest"]:
            refs.add(row["manifest"])
        src = row["receipt"]
        if mode == "listing":
            check(row["manifest"] and not src and row["md5"], "Missing manifest")
            continue
        refs.add(src)
        check(src in sources, "Missing object receipt")
        if mode == "file":
            check(sources[src]["mode"] != "ranges" and row["bytes"] == sources[src]["bytes"],
                  "Full object size mismatch")
        else:
            check(src in chunks and max(b for _, b, _ in chunks[src]) < int(row["bytes"]),
                  "Range exceeds object length")
    for key, row in resources.items():
        check(key == row["provider"] + "/" + row["accession"], f"Invalid ID {key}")
        check(row["url"].startswith("https://") and row["record_check"] in sources,
              f"Missing source for {key}")
        if catalog is not None and row["catalog_ids"]:
            check(set(row["catalog_ids"].split("|")) <= catalog, f"Unknown catalog ID for {key}")
        refs.add(row["record_check"])
    for row in records("evidence", folder):
        marker, item, level, role = (row[k] for k in ("marker", "resource", "layer", "role"))
        link = marker, item, level, role
        check(marker in recognized and item in resources and level in LAYERS and role in roles
              and level == roles[role]["layer"] and link not in links and row["checks"],
              f"Invalid or repeated evidence row {link}")
        if level == "reported" and resources[item]["scope"] not in SCOPES_HIDDEN:
            present.add(marker)
        links.add(link)
        used_roles.add(role)
        seen.add(item)
        refs.update(row["checks"].split("|"))
    check(not refs.difference(sources), "Unresolved source reference")
    check(not genes.keys() - present, "Gene missing reported evidence")
    check(seen == resources.keys(), "Unlinked resource")
    check(used_roles == roles.keys(), "Unlinked role")
    return dict(symbols=len(genes), resources=len(resources), links=len(links),
                checks=len(sources), roles=len(used_roles), files=len(files))


def objects(accession, providers=(), assays=(), scopes=(), folder=ROOT):
    data = list(records("objects", folder))
    def choose(values):
        return {value.casefold() for value in values}

    providers = choose(providers)
    assays = choose(assays)
    scopes = choose(scopes)
    for key, options in (("provider", providers), ("assay", assays), ("scope", scopes - {"all"})):
        check(options <= {r[key].casefold() for r in data}, "Unknown file " + key)
    check(accession.casefold() in {"all"} | {r["accession"].casefold() for r in data},
          "Unknown accession in file inventory")
    return [r for r in data if accession.casefold() in ("all", r["accession"].casefold())
            and (not providers or r["provider"].casefold() in providers)
            and (not assays or r["assay"].casefold() in assays)
            and ((not scopes and r["scope"] not in SCOPES_HIDDEN)
                 or "all" in scopes or r["scope"] in scopes)]


def file_check(key, path, folder=ROOT):
    """Check a local object in the scope supported by its receipt."""
    matches = [r for r in records("objects", folder)
               if key and key in (r["file_id"], r["receipt"])]
    check(len(matches) == 1, "Expected one exact file ID or receipt key")
    row = matches[0]
    check(path.is_file() and path.stat().st_size == int(row["bytes"]), "File size mismatch")
    src = row["receipt"]
    result = {"file_id": row["file_id"], "level": row["level"], "bytes": int(row["bytes"])}
    with path.open("rb") as stream:
        if row["level"] == "ranges":
            spans = [x for x in records("byte-ranges", folder) if x["source"] == src]
            check(spans, "Missing range ledger")
            for part in spans:
                a, b = int(part["start"]), int(part["end_inclusive"])
                stream.seek(a)
                check(sha(stream.read(b - a + 1)) == part["range_sha256"], "Range mismatch")
            return dict(result, verified="listed ranges only", ranges=len(spans))
        digest = hashlib.sha256()
        original = hashlib.md5(usedforsecurity=False)
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
            original.update(block)
        if row["md5"]:
            check(row["md5"] == original.hexdigest(), "Provider MD5 mismatch")
        if row["level"] == "listing":
            check(row["md5"], "No provider digest")
            return dict(result, verified="provider size and MD5 only")
        check(index("checks", "source", folder)[src]["sha256"] == digest.hexdigest(),
              "File SHA-256 mismatch")
        return dict(result, verified="whole file", sha256=digest.hexdigest())


def search(values=(), *, layers=("reported",), providers=(), roles=(), scopes=(),
           text="", shared=False, folder=ROOT):
    """Return filtered links. Sharing an accession does not imply sharing a sample."""
    wanted = resolve(values, folder)
    if shared and len(wanted) < 2:
        raise ValueError("--shared needs at least two distinct markers")
    data = index("resources", "resource", folder)
    roledefs = index("roles", "role", folder)
    scope_types = {r["scope"] for r in data.values()}
    provider_names = {r["provider"].casefold() for r in data.values()}
    providers = {p.casefold() for p in providers}
    for group, accepted, label in [(layers, set(LAYERS) | {"all"}, "layer"),
                                  (roles, set(roledefs), "role"),
                                  (providers, provider_names, "provider"),
                                  (scopes, scope_types | {"all"}, "scope")]:
        bad = set(group) - accepted
        if bad:
            raise ValueError(f"Unknown {label} {', '.join(sorted(bad))}")
    allowed = set(scopes) if scopes else scope_types - SCOPES_HIDDEN
    needle = text.strip().casefold()
    found = []
    resource_markers = defaultdict(set)
    for row in records("evidence", folder):
        if wanted and row["marker"] not in wanted:
            continue
        if "all" not in layers and row["layer"] not in layers:
            continue
        if roles and row["role"] not in roles:
            continue
        item = row["resource"]
        record = data[item]
        if providers and record["provider"].casefold() not in providers:
            continue
        if "all" not in allowed and record["scope"] not in allowed:
            continue
        if needle and not any(needle in record[f].casefold()
                              for f in ("title", "accession", "context", "overlap_hint")):
            continue
        resource_markers[item].add(row["marker"])
        found.append({**row, **record})
    if shared:
        found = [row for row in found if resource_markers[row["resource"]] >= wanted]
    priority = {name: i for i, name in enumerate(ORDER)}
    found.sort(key=lambda r: (r["marker"], LAYERS.index(r["layer"]),
                              priority.get(r["provider"], len(ORDER)), r["resource"], r["role"]))
    return found


def summarize(found):
    counts = Counter(tuple(r[k] for k in COUNTS[:-1]) for r in found)
    return [dict(zip(COUNTS, (*key, n))) for key, n in sorted(counts.items())]


def display(rows, fields, kind):
    if kind == "json":
        print(json.dumps([{k: row[k] for k in fields} for row in rows], ensure_ascii=False))
        return
    writer = csv.DictWriter(sys.stdout, fieldnames=fields, extrasaction="ignore",
                            delimiter="\t" if kind == "tsv" else ",", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("markers", nargs="*", help="Gene symbols, IDs, aliases or exact event keys")
    parser.add_argument("--layer", action="append", choices=LAYERS + ("all",))
    parser.add_argument("--scope", action="append", help="Repeat a scope or use all to include models and mixed studies")
    parser.add_argument("--role", action="append", help="Repeat to include more than one role")
    parser.add_argument("--provider", action="append", help="Source name, case insensitive")
    parser.add_argument("--assay", action="append", help="Filter --objects by assay")
    parser.add_argument("--text", default="", help="Literal title, accession, context or overlap search")
    parser.add_argument("--shared", action="store_true", help="Require all markers at resource level")
    parser.add_argument("--summary", action="store_true", help="Return resource counts by source, role and scope")
    parser.add_argument("--format", choices=("tsv", "csv", "json"), default="tsv")
    parser.add_argument("--limit", type=int, default=25, help="Number of displayed rows, 0 for all")
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--list", action="store_true", help="Show symbols, events, roles and scopes")
    options.add_argument("--verify", action="store_true", help="Verify files and cross-references offline")
    options.add_argument("--check", metavar="SOURCE", help="Print a receipt and any associated POST body")
    options.add_argument("--objects", metavar="ACCESSION", help="File inventory for an accession or all")
    options.add_argument("--verify-file", nargs=2, metavar=("FILE_ID", "PATH"),
                         help="Check a local file against an exact ID or receipt")
    args = parser.parse_args(argv)
    if args.assay and not args.objects:
        parser.error("--assay requires --objects")
    if args.objects and (args.markers or args.layer or args.role or args.shared or args.summary or args.text):
        parser.error("File queries support accession, provider, assay, scope, format and limit")
    if args.limit < 0:
        parser.error("Use a nonnegative limit")
    try:
        if args.verify:
            print(json.dumps(verify(), indent=2))
        elif args.list:
            print(json.dumps(dict(symbols=sorted(index("genes", "symbol", ROOT)), events=SPECIAL,
                                  roles=list(records("roles")),
                                  scopes=sorted({r["scope"] for r in records("resources")})), indent=2))
        elif args.objects:
            rows = objects(args.objects, args.provider or (), args.assay or (), args.scope or ())
            if args.limit and len(rows) > args.limit:
                print(f"Showing {args.limit} of {len(rows)} rows. Use --limit 0 for all.", file=sys.stderr)
                rows = rows[:args.limit]
            if not rows and not args.scope:
                print("No files in the default scopes. Use --scope all to inspect mixed material.", file=sys.stderr)
            display(rows, OBJECT_FIELDS, args.format)
        elif args.verify_file:
            print(json.dumps(file_check(args.verify_file[0], Path(args.verify_file[1])), indent=2))
        elif args.check:
            source = index("checks", "source", ROOT).get(args.check)
            if not source:
                raise ValueError("Unknown receipt")
            if source["mode"] == "post":
                source["request"] = json.loads(index("post-bodies", "source", ROOT)[args.check]["json"])
            print(json.dumps(source, indent=2))
        else:
            rows = search(args.markers, layers=args.layer or ("reported",), scopes=args.scope or (),
                          providers=args.provider or (), roles=args.role or (), text=args.text, shared=args.shared)
            if args.summary:
                rows = summarize(rows)
            if args.limit and len(rows) > args.limit:
                print(f"Showing {args.limit} of {len(rows)} rows. Use --limit 0 for all.", file=sys.stderr)
                rows = rows[:args.limit]
            display(rows, COUNTS if args.summary else FIELDS, args.format)
    except (ValueError, KeyError, OSError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
