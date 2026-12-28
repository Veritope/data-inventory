"""Reconcile GSE60052 RNA headers with the GEO matrix by label. Python 3.11+."""
from argparse import ArgumentParser
from collections import Counter
import csv
import gzip
import hashlib
import math
from pathlib import Path

RECORD = "gse60052-jiang-sclc"
MATRIX = "GSE60052_79tumor.7normal.normalized.log2.data.Rda.tsv.gz"
SERIES = "GSE60052_series_matrix.txt.gz"
SHA = {
    SERIES: "76483b146b1ee1a8c5b273e91d92f08e42080ac9fce996a3a15c0662f9d86fd4",
    MATRIX: "cbb2c8123529ff5128850dc98901605975ab517199d8c6beb534e836d3e3d74a",
}


def checked(root, name):
    path = root / name
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA[name]:
            raise ValueError(f"Unexpected input version for {name}")
    return gzip.open(path, "rt", encoding="utf-8-sig", newline="")


def link(labels, titles, tissues):
    """Return column ordinals, never identifiable donor or specimen names."""
    clean = [s.strip().removesuffix(".normal") for s in labels]
    if not (labels and len(labels) == len(titles) == len(tissues)
            == len(set(clean)) == len(set(titles)) and set(clean) == set(titles)):
        raise ValueError("Expected a complete one-to-one match")
    positions = {s: i for i, s in enumerate(titles)}
    items = []
    for i, name in enumerate(clean):
        j = positions[name]
        normal = labels[i].strip().endswith(".normal")
        if tissues[j] != ("normal" if normal else "tumor"):
            raise ValueError("Header suffix and GEO tissue disagree")
        items.append(dict(catalog_id=RECORD, matrix_column=i+2, series_column=j+2,
                          tissue=tissues[j], positional_tissue=tissues[i],
                          trimmed=int(labels[i] != labels[i].strip()),
                          normal_suffix=int(normal), position_matches=int(i == j),
                          tissue_matches_by_position=int(tissues[i] == tissues[j])))
    return items


def verify(root):
    with checked(root, SERIES) as f:
        metadata = {}
        for row in csv.reader(f, delimiter="\t"):
            if row and row[0] in {"!Sample_title", "!Sample_source_name_ch1",
                                  "!Sample_geo_accession", "!Sample_characteristics_ch1"}:
                if row[0] in metadata:
                    raise ValueError("Duplicate GEO attribute")
                metadata[row[0]] = row[1:]
    if len(set(metadata["!Sample_geo_accession"])) != 86:
        raise ValueError("Unexpected sample count")
    tissues = metadata["!Sample_source_name_ch1"]
    states = {"tumor": "small cell lung cancer", "normal": "healthy"}
    if ["disease status: " + states[s] for s in tissues] != metadata["!Sample_characteristics_ch1"]:
        raise ValueError("Unexpected status values")
    with checked(root, MATRIX) as f:
        it = csv.reader(f, delimiter="\t")
        header = next(it)
        if header[0] != "gene" or len(header) != 87:
            raise ValueError("Unexpected matrix width")
        cols = link(header[1:], metadata["!Sample_title"], tissues)
        features = set()
        zeros = noninteger = 0
        for row in it:
            if len(row) != len(header) or not row[0] or row[0] in features:
                raise ValueError("Unexpected row width or feature label")
            features.add(row[0])
            values = list(map(float, row[1:]))
            if not all(math.isfinite(x) and x >= 0 for x in values):
                raise ValueError("Non-finite or negative measurement")
            zeros += values.count(0)
            noninteger += sum(not x.is_integer() for x in values)
    counts = Counter((r["tissue"], r["positional_tissue"]) for r in cols)
    if (len(features), zeros, noninteger) != (51131, 2243098, 2154168):
        raise ValueError("Unexpected numeric counts")
    if counts != {("tumor", "tumor"): 72, ("tumor", "normal"): 7, ("normal", "tumor"): 7}:
        raise ValueError("Unexpected cross-tabulation")
    print(len(features), "features,", len(cols), "RNA columns,", zeros, "zeros,", noninteger, "fractional")
    return cols


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path, help="Directory containing the two original GEO gzip files")
    p.add_argument("output", type=Path, help="New TSV path")
    args = p.parse_args()
    rows = verify(args.inputs)
    with args.output.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
