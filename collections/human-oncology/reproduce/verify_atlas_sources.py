"""Compare two original supplemental workbooks with the colorectal atlas.

Supply the pinned atlas H5AD and the two table paths listed in supplement-files.tsv.
No patient labels, sample labels, barcodes or cell-level data are exported.
Use Python 3.11+, h5py, numpy, openpyxl and defusedxml. Read only the pinned files.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import openpyxl

from atlas import DIGEST, VERSION

BORRAS = "72c8a003492108c18a597bf5279f0b485d80bcd7261861d1d29815e514e58141"
QI = "537e9b843b769b6fca741090d436cc5046bf79cd6d9a9c386c123cdd1343ee37"


def workbook(path, expected, header):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError("Unexpected workbook")
    w = openpyxl.load_workbook(path, read_only=True, data_only=True, keep_links=False)
    try:
        table = w.active.iter_rows(values_only=True, max_col=len(header))
        if next(table) != header:
            raise ValueError("Unexpected workbook layout")
        return list(table)
    finally:
        w.close()


def check_borras(path):
    rows = workbook(path, BORRAS, ("Internal ID", "MSI status", "Random ID", "Dataset", "Patient", "CD8+T Cells"))
    names = ["internal_ids", "msi_labels", "random_ids", "dataset_labels", "patient_labels"]
    sizes = {k: len({r[i] for r in rows}) for i, k in enumerate(names)}
    joint = len({(r[1], r[2]) for r in rows})
    assert len(rows) == sizes["internal_ids"] == sizes["patient_labels"] == joint == 63
    assert sizes["random_ids"] == 41
    return dict(catalog_id="pmc-10652011-crc-cd8-source-labels", sha256=BORRAS,
                data_rows=len(rows), **sizes, msi_and_random_ids=joint,
                status=Counter(r[1] for r in rows), cd8_t_cell_sum=sum(r[5] for r in rows))


def atlas_rows(h):
    o = h["obs"]
    studies = o["study_id"]
    code = list(studies["categories"].asstr()[:]).index("Qi_2022_Nat_Commun")
    rows = np.flatnonzero(studies["codes"][:] == code)
    first, stop = int(rows[0]), int(rows[-1])+1
    assert stop - first == len(rows) == 53564
    block = slice(first, stop)
    names = o[o.attrs["_index"]].asstr()[block]
    sample = o["sample_id"]["codes"][block]
    donor = o["donor_id"]["codes"][block]
    kind = o["sample_type"]
    tissue_codes = kind["codes"][block]
    assert min(sample.min(), donor.min(), tissue_codes.min()) >= 0
    tissue = kind["categories"].asstr()[:][tissue_codes]
    values = {k: o[k][block] for k in ("total_counts", "n_counts", "n_genes", "n_genes_by_counts")}
    x = h["raw/X"]
    assert x.attrs["encoding-type"] == "csr_matrix"
    ptr = x["indptr"][first:stop+1].astype("int64")
    sizes = np.diff(ptr)
    assert sizes.min() > 0
    values["raw_positive_features"] = sizes
    counts = np.zeros(len(rows), dtype=np.int64)
    for start in range(0, len(rows), 1024):
        end = min(start+1024, len(rows))
        sl = slice(ptr[start], ptr[end])
        v = x["data"][sl]
        ix = x["indices"][sl]
        assert (v > 0).all() and np.isfinite(v).all() and np.array_equal(v, v.astype("int64"))
        starts = ptr[start:end] - ptr[start]
        ordered = ix[1:] > ix[:-1]
        ordered[starts[1:]-1] = True
        if not ordered.all():
            # Column order may differ. Confirm that no feature recurs within a cell.
            for group in np.split(ix, starts[1:]):
                assert len(np.unique(group)) == len(group)
        counts[start:end] = np.add.reduceat(v.astype("int64"), starts)
    values["raw_total_counts"] = counts
    return names, sample, donor, tissue, values


def compare_qi(path, parts):
    rows = workbook(path, QI, ("Barcode", "PatientID", "nCount_RNA", "nFeature_RNA", "Tissues",
                               "percent.mito", "Cell Types", "MainTypes"))
    names, samples, donors, kinds, values = parts
    assert len(rows) == len({r[0] for r in rows}) == 54103
    original = {(r[1], r[4], r[0].rsplit("_", 1)[1]): r for r in rows}
    assert len(original) == len(rows)
    ids = [s.rsplit("-", 1)[1] for s in names]
    assert all(len(k[2]) == 16 for k in original) and all(len(s) == 16 for s in ids)
    source_freq = Counter(k[2] for k in original)
    atlas_freq = Counter(ids)
    # Infer library correspondence only from suffixes that occur once in BOTH sources.
    anchors = {suffix: (label, kind) for label, kind, suffix in original
               if source_freq[suffix] == atlas_freq[suffix] == 1}
    assignments = defaultdict(Counter)
    for sample, suffix in zip(samples, ids):
        if suffix in anchors:
            assignments[sample][anchors[suffix]] += 1
    assert all(len(a) == 1 for a in assignments.values())
    mapping = {k: next(iter(m)) for k, m in assignments.items()}
    assert len(mapping) == len(set(mapping.values())) == len(set(samples)) == 10
    keyed = [(*mapping[s], suffix) for s, suffix in zip(samples, ids)]
    assert len(set(keyed)) == len(keyed) and set(keyed) <= original.keys()
    assert len({(d, k[0]) for d, k in zip(donors, keyed)}) == len(set(donors)) == 5
    assert len({k[0] for k in keyed}) == 5
    assert all({"T": "tumor", "N": "normal"}[k[1]] == kind for k, kind in zip(keyed, kinds))
    qc = {}
    for name, vec in values.items():
        field = "nCount_RNA" if name in {"raw_total_counts", "n_counts", "total_counts"} else "nFeature_RNA"
        ref = np.array([original[k][2 if field == "nCount_RNA" else 3] for k in keyed])
        assert np.isfinite(vec).all() and np.array_equal(vec, vec.astype("int64"))
        delta = vec.astype("int64") - ref
        qc[name] = dict(reference=field, equal=int((delta == 0).sum()), lower=int((delta < 0).sum()),
                        higher=int((delta > 0).sum()), median_delta=float(np.median(delta)),
                        minimum_delta=int(delta.min()), maximum_delta=int(delta.max()))
    assert qc["n_genes_by_counts"]["equal"] == len(names)
    return dict(catalog_id="pmc-8976074-crc-cell-annotations", sha256=QI,
                original_rows=len(rows), atlas_rows=len(names), libraries=len(mapping),
                patient_labels=5, original_suffixes=len(source_freq), atlas_suffixes=len(atlas_freq),
                recurring_source_suffixes=sum(v > 1 for v in source_freq.values()),
                recurring_atlas_suffixes=sum(v > 1 for v in atlas_freq.values()),
                shared_unique_suffixes=len(anchors),
                fewest_anchors_per_library=min(sum(m.values()) for m in assignments.values()),
                conflicting_anchors=0, sample_barcode_matches=len(keyed),
                original_only=len(rows)-len(keyed), atlas_only=0,
                original_tissues=Counter(r[4] for r in rows), atlas_tissues=Counter(map(str, kinds)),
                tissue_disagreements=0, measurements=qc)


def summarize(h, borras, qi):
    if not __debug__:
        raise ValueError("Enable Python assertions")
    return dict(version=VERSION, sha256=DIGEST, borras=check_borras(borras),
                qi=compare_qi(qi, atlas_rows(h)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("h5ad", type=Path)
    p.add_argument("borras", type=Path)
    p.add_argument("qi", type=Path)
    a = p.parse_args()
    with a.h5ad.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != DIGEST:
            raise ValueError("Unexpected atlas version")
    with h5py.File(a.h5ad, "r") as h:
        print(json.dumps(summarize(h, a.borras, a.qi), indent=2))


if __name__ == "__main__":
    main()
