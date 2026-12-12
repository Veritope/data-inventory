"""Export a gzipped bibliography snapshot to CSV or Zotero-compatible RIS."""
import argparse
import csv
import datetime
import gzip
import json
import os
from pathlib import Path
import re
import tempfile
import unicodedata

FIELDS = ("id", "title", "date", "authors", "journal", "doi", "url", "topics", "status")


def clean(value):
    if not isinstance(value, str):
        raise ValueError("expected text")
    # An embedded line break could introduce an extra RIS tag or record.
    return re.sub(r"[\s\x00-\x1f\x7f-\x9f]+", " ", value).strip()


def normalize(record):
    if not isinstance(record, dict):
        raise ValueError("expected an object")
    row = {}
    for field in FIELDS:
        value = record.get(field)
        if field in ("authors", "topics"):
            if not isinstance(value, list):
                raise ValueError(f"{field} must be an array")
            row[field] = list(filter(None, map(clean, value)))
        else:
            row[field] = clean(value if value is not None else "")
    if not row["id"] or not row["title"]:
        raise ValueError("missing id or title")
    if row["date"]:
        datetime.date.fromisoformat(row["date"])
    return row


def cell(value):
    text = " | ".join(value) if isinstance(value, list) else value
    # Spreadsheet applications can ignore whitespace and invisible format marks.
    prefix = next((c for c in text if not c.isspace() and unicodedata.category(c) != "Cf"), "")
    if unicodedata.normalize("NFKC", prefix) in {"=", "+", "-", "@"}:
        return "'" + text
    return text


def write_ris(out, row):
    def tag(key, value):
        if value:
            out.write(f"{key}  - {value}\r\n")

    tag("TY", "JOUR" if row["journal"] else "GEN")
    tag("ID", row["id"])
    tag("TI", row["title"])
    for author in row["authors"]:
        tag("AU", author)
    tag("T2", row["journal"])
    tag("PY", row["date"][:4])
    tag("DA", row["date"].replace("-", "/"))
    tag("DO", row["doi"])
    tag("UR", row["url"])
    for topic in row["topics"]:
        tag("KW", topic)
    tag("N1", f"Record {row['id']} · status {row['status'] or 'unspecified'}")
    out.write("ER  - \r\n\r\n")


def export(source, destination, terms=()):
    fmt = destination.suffix.lower()
    if fmt not in (".csv", ".ris") or source.resolve() == destination.resolve():
        raise ValueError("choose a distinct .csv or .ris output")
    terms = [clean(t).casefold() for t in terms]
    count = 0
    temp = tempfile.NamedTemporaryFile(mode="w", dir=destination.parent,
                                       encoding="utf-8", newline="", delete=False)
    try:
        with temp as out, gzip.open(source, "rt", encoding="utf-8") as items:
            if fmt == ".csv":
                writer = csv.writer(out, quoting=csv.QUOTE_ALL)
                writer.writerow(FIELDS)
            for number, line in enumerate(items, 1):
                try:
                    row = normalize(json.loads(line))
                except ValueError as exc:
                    raise ValueError(f"input line {number}: {exc}") from exc
                document = "\n".join("\n".join(v) if isinstance(v, list) else v for v in row.values()).casefold()
                if not all(term in document for term in terms):
                    continue
                if fmt == ".csv":
                    writer.writerow(cell(row[key]) for key in FIELDS)
                else:
                    write_ris(out, row)
                count += 1
        os.replace(temp.name, destination)
        return count
    finally:
        Path(temp.name).unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--term", action="append", default=[], help="repeat to require all terms")
    args = parser.parse_args()
    try:
        count = export(args.input, args.output, args.term)
    except (ValueError, OSError, EOFError) as exc:
        parser.error(str(exc))
    print(f"Exported {count} records to {args.output}")
