"""Reconstruct colorectal atlas study coverage. No donor or sample identifiers are exported.

Run python atlas.py VERSION.h5ad OUTPUT_DIRECTORY. The H5AD digest is checked
before opening the file. Only the atlas observation fields are needed here.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import h5py
import numpy as np

VERSION = "4a8b9568-965e-46b8-a427-baab6bf018e5"
DIGEST = "718774363933b57c6a4661e8aaf0ee7d86b717b047442afe6457c01986789ac6"
CATALOG = "cellxgene-crc-integrated-atlas"
MISSING = "unassigned"
STRATA = ("tissue", "disease", "cell_type", "study_id", "sample_type",
          "microsatellite_status", "mismatch_repair_deficiency_status", "assay",
          "treatment_status_before_resection", "matrix_type")
FIELDS = STRATA + ("study_pmid", "study_doi", "donor_id", "sample_id",
                   "NCBI_BioProject_accession", "treatment_response", "RECIST", "tumor_stage")
STATUS = ("study_id", "sample_type", "microsatellite_status", "mismatch_repair_deficiency_status")


def read_field(node):
    if isinstance(node, h5py.Group):
        labels = list(node["categories"].asstr()[:])
        codes = node["codes"][:].astype(np.int32)
    else:
        values, codes = np.unique(node.asstr()[:], return_inverse=True)
        labels = list(values)
    assert codes.min() >= -1 and codes.max() < len(labels)
    assert MISSING not in labels
    codes[codes < 0] = len(labels)
    return np.array(labels + [MISSING]), codes


def save_table(file, rows):
    with file.open("w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def summarize(columns, primary, dest):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    n = len(primary)
    assert n == 3790266 and primary.sum() == 2945593
    assert all(len(columns[k][1]) == n for k in FIELDS)
    dest.mkdir(parents=True, exist_ok=True)

    def codes(k):
        return columns[k][1]

    def label(k, i):
        return str(columns[k][0][codes(k)[i]])

    def equals(k, value):
        names = columns[k][0].tolist()
        return codes(k) == names.index(value)

    def distinct(k, rows):
        q = np.unique(codes(k)[rows])
        return sum(1 for i in q if columns[k][0][i] != MISSING)

    def single(k, rows):
        hits = np.unique(codes(k)[rows])
        assert len(hits) == 1
        return label(k, rows[0])

    def encode(keys):
        # A mixed-radix index computes the same grouping without using aggregate.py.
        assert math.prod(len(columns[k][0]) for k in keys) < 2**63
        v = np.zeros(n, dtype=np.int64)
        for k in keys:
            v *= len(columns[k][0])
            v += codes(k)
        return v

    def partitions(keys, mask):
        idx = np.flatnonzero(mask)
        e = encode(keys)[idx]
        order = np.argsort(e, kind="stable")
        for group in np.split(idx[order], np.flatnonzero(np.diff(e[order])) + 1):
            yield group

    def coverage(indices):
        return dict(cells=len(indices), donors=distinct("donor_id", indices),
                    samples=distinct("sample_id", indices))

    def prefixed(prefix, indices):
        return {prefix + "_" + k: v for k, v in coverage(indices).items()}

    raw = equals("matrix_type", "raw counts")
    log = equals("matrix_type", "log norm")
    assert (raw ^ log).all()
    assert not (equals("donor_id", MISSING) | equals("sample_id", MISSING)).any()
    eligible = primary & raw
    groups, inv, counts = np.unique(encode(STRATA)[eligible], return_inverse=True, return_counts=True)
    included = np.zeros(n, dtype=bool)
    included[eligible] = counts[inv] >= 10
    assert counts.sum() == eligible.sum() and included.sum() == counts[counts >= 10].sum()
    all_rows = np.arange(n)
    studies = []
    for ix in partitions(("study_id",), np.ones(n, dtype=bool)):
        keep = ix[primary[ix]]
        projects = sorted(str(x) for x in columns["NCBI_BioProject_accession"][0][
            np.unique(codes("NCBI_BioProject_accession")[ix])] if x != MISSING)
        studies.append(dict(catalog_id=CATALOG, version=VERSION, study_id=single("study_id", ix),
                            study_pmid=single("study_pmid", ix), study_doi=single("study_doi", ix),
                            bioprojects=",".join(projects), **prefixed("all", ix), **prefixed("primary", keep),
                            **prefixed("eligible", ix[eligible[ix]]), **prefixed("profiled", ix[included[ix]]),
                            primary_log_cells=int(log[keep].sum()),
                            primary_mss_cells=int(equals("microsatellite_status", "MSS")[keep].sum()),
                            primary_msi_h_cells=int(equals("microsatellite_status", "MSI-H")[keep].sum())))
    studies.sort(key=lambda r: r["study_id"])
    assert len(studies) == 45 and len({s["study_doi"] for s in studies}) == 45
    status = []
    for ix in partitions(STATUS, primary):
        status.append(dict(**{k: single(k,ix) for k in STATUS}, **prefixed("primary",ix),
                           **prefixed("eligible",ix[eligible[ix]]), **prefixed("profiled",ix[included[ix]]),
                           stage_labeled_cells=int((~equals("tumor_stage", MISSING)[ix]).sum()),
                           response_labeled_cells=int((~equals("treatment_response", MISSING)[ix]).sum()),
                           recist_labeled_cells=int((~equals("RECIST", MISSING)[ix]).sum())))
    status.sort(key=lambda r: tuple(r[k] for k in STATUS))
    for key, mask in [("primary_cells",primary), ("eligible_cells",eligible), ("profiled_cells",included)]:
        assert sum(row[key] for row in studies) == sum(row[key] for row in status) == int(mask.sum())
    mss = equals("microsatellite_status", "MSS")
    pmmr = equals("mismatch_repair_deficiency_status", "pMMR")
    dmmr = equals("mismatch_repair_deficiency_status", "dMMR")
    msi = equals("microsatellite_status", "MSI") | equals("microsatellite_status", "MSI-H")
    unknown_msi = equals("microsatellite_status", MISSING)
    unknown_mmr = equals("mismatch_repair_deficiency_status", MISSING)
    tumor = equals("sample_type", "tumor")
    metastasis = equals("sample_type", "metastasis")
    masks = dict(explicit_mss=mss, mss_tumor=mss&tumor, mss_metastasis=mss&metastasis,
                 mss_pmmr=mss&pmmr, mss_dmmr=mss&dmmr, mss_missing_mmr=mss&unknown_mmr,
                 pmmr_missing_msi=pmmr&unknown_msi, msi_or_msi_h_pmmr=msi&pmmr,
                 missing_msi=unknown_msi, missing_mmr=unknown_mmr)
    stats = dict(catalog_id=CATALOG, version=VERSION, sha256=DIGEST, studies=len(studies),
                 contributing_primary=sum(s["primary_cells"] > 0 for s in studies),
                 contributing_raw=sum(s["eligible_cells"] > 0 for s in studies),
                 all_secondary=sum(s["primary_cells"] == 0 for s in studies),
                 mixed_primary_secondary=sum(0<s["primary_cells"]<s["all_cells"] for s in studies),
                 all=coverage(all_rows), primary=coverage(np.flatnonzero(primary)),
                 secondary=coverage(np.flatnonzero(~primary)), primary_log=coverage(np.flatnonzero(log & primary)),
                 eligible=coverage(np.flatnonzero(eligible)), profiled=coverage(np.flatnonzero(included)),
                 groups_pre_threshold=len(groups), groups_retained=int((counts>=10).sum()),
                 observations_below_threshold=int((eligible&~included).sum()), status_rows=len(status),
                 counts={k:{stage:coverage(np.flatnonzero(mask & use)) for stage,use in
                            [("primary",primary), ("eligible",eligible), ("profiled",included)]}
                         for k,mask in masks.items()})
    save_table(dest / "crc_atlas_studies.tsv", studies)
    save_table(dest / "crc_atlas_status.tsv", status)
    with (dest / "crc_atlas_summary.json").open("w",encoding="utf-8") as f:
        json.dump(stats, f, indent=2)
        f.write("\n")
    return stats


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h5ad", type=Path)
    parser.add_argument("output", type=Path)
    args=parser.parse_args()
    with args.h5ad.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest() != DIGEST:
            raise ValueError("Unexpected version or damaged input")
    with h5py.File(args.h5ad,"r") as f:
        obs=f["obs"]
        columns={k: read_field(obs[k]) for k in FIELDS}
        primary=obs["is_primary_data"][:].astype(bool)
    print(json.dumps(summarize(columns,primary,args.output),indent=2))

if __name__ == "__main__":
    main()
