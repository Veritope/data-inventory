"""Validate public citations. Optional watch fetches public metadata only."""
import argparse
import datetime as dt
import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COLLECTION = ROOT / "collections/comparative-oncology/collection.json"


def check(doc, catalog, today):
    if doc["schemaVersion"] != 1 or not doc["records"]:
        raise ValueError("Missing or unsupported collection")
    seen, groups, overdue = set(), {}, []
    for row in doc["records"]:
        key = row["id"]
        for field in "id team title source topic methods availability limitations".split():
            if not row[field].strip():
                raise ValueError(field)
        if key in seen or row["source"] in seen:
            raise ValueError("Repeated reference " + key)
        seen.update([key, row["source"]])
        if row["kind"] not in ("Institution", "Preprint", "Article"):
            raise ValueError(key)
        age = (today - dt.date.fromisoformat(row["checked"])).days
        if age < 0:
            raise ValueError("Future review date")
        if age >= 30:
            overdue.append(key)
        for cohort in row["cohorts"]:
            groups.setdefault("cohort:" + cohort.casefold(), set()).add(key)
        for a in row["assets"]:
            if a["kind"] not in ("source", "software", "dataset") or not a["license"]:
                raise ValueError(a["name"])
            if "inventoryId" in a and catalog.get(a["inventoryId"]) != a["url"]:
                raise ValueError("Invalid inventory reference " + a["name"])
            if a["kind"] == "dataset":
                groups.setdefault(a["url"], set()).add(key)
            if a["kind"] == "software" and not re.fullmatch(r"[\w.-]+/[\w.-]+", a["name"]):
                raise ValueError("Invalid repository name")
        for url in [row["source"]] + [a["url"] for a in row["assets"]]:
            parsed = urllib.parse.urlsplit(url)
            if parsed.scheme != "https" or not parsed.hostname or parsed.username or parsed.query and parsed.hostname != "www.ncbi.nlm.nih.gov":
                raise ValueError("Invalid public link " + url)
    return {"review_due": overdue, "possible_overlap": {
        k: sorted(ids) for k, ids in groups.items() if len(ids) > 1}}


def fetch(url):
    with urllib.request.urlopen(url, timeout=45) as response:
        return json.load(response)


def watch(rows, today):
    # Overlap the preceding week to tolerate delayed indexing. Never auto-approve.
    query = ('(TITLE_ABS:"comparative oncology" OR (TITLE:canine AND '
             '(TITLE:immunotherapy OR TITLE:osteosarcoma OR TITLE:lymphoma))) '
             f'AND FIRST_IDATE:[{today - dt.timedelta(days=14)} TO {today}]')
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        dict(query=query, format="json", pageSize=100))
    report = {"search": url, "repositories": {}, "errors": {}}
    try:
        data = fetch(url)
        papers = data["resultList"]["result"]
        known = {r["id"].lower() for r in rows}
        report["truncated"] = data["hitCount"] > len(papers)
        report["candidates"] = [
            {k: p.get(k) for k in ("source", "id", "doi", "title")}
            for p in papers if (p.get("doi") or "").lower() not in known]
    except (OSError, ValueError, KeyError) as exc:
        report["errors"]["publications"] = str(exc)
    for repo in sorted({a["name"] for r in rows for a in r["assets"] if a["kind"] == "software"}):
        try:
            api = "https://api.github.com/repos/" + repo
            meta = fetch(api)
            report["repositories"][repo] = {
                "last_push": meta["pushed_at"], "archived": meta["archived"],
                "license_hint": (meta.get("license") or {}).get("spdx_id"),
                "releases": [rel["tag_name"] for rel in fetch(api + "/releases?per_page=3")]}
        except (OSError, ValueError, KeyError) as exc:
            report["errors"][repo] = str(exc)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--watch", action="store_true")
    args = parser.parse_args()
    today = dt.datetime.now(dt.timezone.utc).date()
    doc = json.loads(COLLECTION.read_text())
    catalog = {d["id"]: d["landing_url"] for d in json.loads((ROOT / "index.json").read_text())}
    result = {"date": str(today), **check(doc, catalog, today)}
    if args.watch:
        result.update(watch(doc["records"], today))
    print(json.dumps(result, indent=2))
    raise SystemExit(int(bool(result.get("errors"))))
