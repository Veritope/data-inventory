"""Check the public metadata underlying comparison links, without fetching any datasets."""
import datetime as dt
import json
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "comparative-oncology" / "collection.json"


def provider(asset):
    name = asset["name"]
    if asset["kind"] == "software" and re.fullmatch(r"[\w.-]+/[\w.-]+", name):
        return "github", "https://api.github.com/repos/" + name, "https://github.com/" + name
    if re.fullmatch(r"GSE\d+", name):
        uid = 200000000 + int(name[3:])
        return ("geo", f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id={uid}&retmode=json",
                "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + name)
    if re.fullmatch(r"E-MTAB-\d+", name):
        return ("biostudies", "https://www.ebi.ac.uk/biostudies/api/v1/studies/" + name,
                "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/" + name)
    if re.fullmatch(r"PRJNA\d+", name):
        return ("ena", "https://www.ebi.ac.uk/ena/browser/api/xml/" + name,
                "https://www.ncbi.nlm.nih.gov/bioproject/" + name)
    if re.fullmatch(r"Zenodo \d+", name):
        number = name.split()[1]
        return ("datacite", "https://api.datacite.org/dois/10.5281/zenodo." + number,
                "https://zenodo.org/records/" + number)
    raise ValueError("unsupported provider")


def inspect(provider_name, name, raw):
    if provider_name == "ena":
        project = ET.fromstring(raw).find("PROJECT")
        if project is None:
            raise ValueError("project missing")
        return project.attrib["accession"], {"title": project.findtext("TITLE")}
    doc = json.loads(raw)
    if provider_name == "github":
        if doc["private"]:
            raise ValueError("repository not public")
        license_id = (doc.get("license") or {}).get("spdx_id")
        return doc["full_name"], {
            "license_id": None if license_id in ("NOASSERTION", "OTHER") else license_id,
            "archived": doc["archived"], "last_push": doc["pushed_at"],
        }
    if provider_name == "geo":
        result = doc["result"]
        series = result[result["uids"][0]]
        return series["accession"], {"title": series["title"], "taxon": series["taxon"],
                                     "related_pmids": series.get("pubmedids", [])}
    if provider_name == "biostudies":
        attrs = {a["name"]: a.get("value") for a in doc["attributes"]}
        return doc["accno"], {"title": attrs["Title"], "released": attrs.get("ReleaseDate")}
    if provider_name == "datacite":
        record = doc["data"]["attributes"]
        if record["doi"] != "10.5281/zenodo." + name.split()[1]:
            raise ValueError("DOI mismatch")
        ids = [r["rightsIdentifier"] for r in record.get("rightsList", [])
               if r.get("rightsIdentifierScheme", "").upper() == "SPDX" and r.get("rightsIdentifier")]
        return name, {"title": record["titles"][0]["title"],
                      "license_id": ids[0].upper() if len(ids) == 1 else None}
    raise ValueError("unknown provider")


def review(asset):
    name = asset["name"]
    row = {"name": name, "kind": asset["kind"], "url": asset["url"],
           "catalog_license": asset["license"], "license_id": None, "metadata_verified": False}
    try:
        service, api, expected = provider(asset)
        if expected != asset["url"]:
            raise ValueError("catalog URL differs from provider reference")
        row["metadata_api"] = api
        if service == "geo":
            time.sleep(0.4)
        with urlopen(api, timeout=45) as response:
            found, fields = inspect(service, name, response.read())
        if found.casefold() != name.casefold():
            raise ValueError("identity mismatch")
        row.update(fields, metadata_verified=True)
    except (ValueError, KeyError, TypeError, IndexError, ET.ParseError, OSError) as error:
        row["error"] = str(error)[:160]
    observed = (row["license_id"] or "unknown").casefold()
    row["license_change_to_review"] = observed != row["catalog_license"].casefold()
    return row


def main():
    report = {"checked_utc": dt.datetime.now(dt.timezone.utc).date().isoformat(), "assets": []}
    for paper in json.loads(SOURCE.read_text())["records"]:
        for asset in paper["assets"]:
            if asset["kind"] in ("dataset", "software"):
                report["assets"].append(dict(study=paper["id"], **review(asset)))
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return int(not report["assets"] or any(not r["metadata_verified"] or r["license_change_to_review"]
                                           for r in report["assets"]))


if __name__ == "__main__":
    raise SystemExit(main())
