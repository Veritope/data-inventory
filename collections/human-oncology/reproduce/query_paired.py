"""Look up exact feature IDs or symbols in paired MSS specimen comparisons.

Examples
    python query_paired.py EPCAM --study Chen_2024_Cancer_Cell
    python query_paired.py MITD1 --liver --min-pairs 5 --annotation "B cell"
Rates average per-donor detection fractions. Delta is comparison minus baseline.
These are descriptive differences between specimen classes. Groups can share donors.
"""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
COLS = ("query status feature_id feature_name catalog_id version paired_row study_id assay "
        "treatment_status_before_resection mismatch_repair_deficiency_status tissue anatomic_region "
        "primary_tissue_labels primary_anatomic_region_labels cell_type_coarse_crc_atlas cell_type "
        "baseline comparison matched_donor_labels baseline_cells comparison_cells baseline_detected_cells "
        "comparison_detected_cells baseline_mean comparison_mean paired_delta paired_sd pairs_higher "
        "pairs_lower pairs_tied").split()


def metadata(liver, root=ROOT):
    stem = root / ("paired_liver" if liver else "paired_mss")
    a, b = ("primary", "liver") if liver else ("normal", "tumor")
    qc = json.loads(stem.with_suffix(".json").read_text(encoding="utf-8"))
    with stem.with_suffix(".tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != qc["groups"] or any(i != int(r["paired_row"]) or r["version"] != qc["version"]
                                       for i, r in enumerate(rows)):
        raise ValueError("Group order or provenance mismatch")
    return a, b, stem.with_suffix(".h5"), rows, qc


def check_header(h, rows, qc):
    if (h.attrs["source_sha256"] != qc["sha256"] or h.attrs["version"] != qc["version"]
            or any(r["catalog_id"] != h.attrs["catalog_id"] for r in rows)):
        raise ValueError("Matrix source mismatch")


def verify(liver=False, root=ROOT):
    if not __debug__:
        raise ValueError("Enable assertions")
    a, b, file, rows, qc = metadata(liver, root)
    pairs = np.array([int(r["matched_donor_labels"]) for r in rows])[:, None]
    assert pairs.min() >= qc["minimum_pairs"] and pairs.sum() == qc["donor_group_pairs"]
    assert len({r["study_id"] for r in rows}) == qc["studies"]
    with h5py.File(file, "r") as h:
        check_header(h, rows, qc)
        p = qc["features_per_group"]
        assert len(set(h["feature_id"].asstr()[:])) == p
        assert len(h["feature_name"]) == p and p*len(rows) == qc["feature_group_pairs"]
        arrays = {k:h[k][:] for k in h if not k.startswith("feature_")}
        assert len(arrays) == 8
        assert all(m.shape == (len(rows),p) and np.isfinite(m).all() for m in arrays.values())
        for arm in (a,b):
            cells = np.array([int(r[arm+"_cells"]) for r in rows])[:,None]
            assert cells.sum() == qc["matched_"+arm+"_cells"]
            assert np.all(cells >= qc["minimum_cells_per_arm"]*pairs)
            assert all(int(r[arm+"_sample_labels"]) >= int(r["matched_donor_labels"]) for r in rows)
            hit, rate = arrays[arm+"_detected_cells"], arrays[arm+"_mean"]
            assert np.all((0<=hit) & (hit<=cells)) and np.all((0<=rate) & (rate<=1))
            assert np.array_equal(hit==0,rate==0) and np.array_equal(hit==cells,rate==1)
        up, down = arrays["pairs_higher_"+b], arrays["pairs_lower_"+b]
        assert np.all(up+down<=pairs)
        d, sd = arrays["paired_delta"], arrays["paired_sd"]
        assert np.allclose(arrays[b+"_mean"]-arrays[a+"_mean"],d,atol=1e-14,rtol=0)
        assert np.all(np.abs(d)<=1) and np.all(sd>=0)
        assert np.all(sd**2 <= (1-d*d)*pairs/(pairs-1)+1e-12)
        assert np.all(d[up==0]<=1e-14) and np.all(d[down==0]>=-1e-14)
        assert np.all(sd[up+down==0]==0)
    return {file.stem:qc["feature_group_pairs"]}


def find(terms, liver=False, study="", annotation="", min_pairs=3, treatment="", root=ROOT):
    a, b, file, rows, qc = metadata(liver, root)
    chosen = [r for r in rows if (not study or r["study_id"]==study)
              and (not treatment or r["treatment_status_before_resection"]==treatment)
              and annotation.casefold() in (r["cell_type"]+" "+r["cell_type_coarse_crc_atlas"]).casefold()
              and int(r["matched_donor_labels"]) >= min_pairs]
    if not chosen:
        raise ValueError("No matching specimen groups")
    with h5py.File(file, "r") as h:
        check_header(h, rows, qc)
        ids = h["feature_id"].asstr()[:]
        symbols = h["feature_name"].asstr()[:]
        lookup = defaultdict(list)
        for j, pair in enumerate(zip(ids, symbols)):
            for v in set(pair):
                lookup[v].append(j)
        for term in dict.fromkeys(terms):
            if term not in lookup:
                yield dict(query=term, status="not_in_matrix", version=qc["version"], baseline=a, comparison=b)
                continue
            for j in lookup[term]:
                vec = {k:h[k][:,j] for k in h if not k.startswith("feature_")}
                for r in chosen:
                    i = int(r["paired_row"])
                    result = {k:r[k] for k in COLS if k in r}
                    up = int(vec["pairs_higher_"+b][i])
                    down = int(vec["pairs_lower_"+b][i])
                    found = vec[a+"_detected_cells"][i] or vec[b+"_detected_cells"][i]
                    result.update(query=term, status="counts_present" if found else "no_counts_in_group",
                                  feature_id=ids[j],feature_name=symbols[j],baseline=a,comparison=b,
                                  paired_delta=float(vec["paired_delta"][i]),paired_sd=float(vec["paired_sd"][i]),
                                  pairs_higher=up,pairs_lower=down,pairs_tied=int(r["matched_donor_labels"])-up-down)
                    for name, arm in [("baseline",a),("comparison",b)]:
                        result[name+"_cells"] = r[arm+"_cells"]
                        result[name+"_detected_cells"] = int(vec[arm+"_detected_cells"][i])
                        result[name+"_mean"] = float(vec[arm+"_mean"][i])
                    yield result


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("terms", nargs="*")
    p.add_argument("--root",type=Path,default=ROOT,help="Directory containing the two paired outputs")
    p.add_argument("--liver", action="store_true", help="Liver metastasis minus primary tumor")
    p.add_argument("--study", default="", help="Exact study_id")
    p.add_argument("--treatment", choices=["naive","treated"], default="")
    p.add_argument("--annotation", default="")
    p.add_argument("--min-pairs", type=int, default=3)
    p.add_argument("--verify", action="store_true", help="Check both matrices and exit")
    args = p.parse_args()
    if args.verify:
        print(json.dumps({**verify(root=args.root),**verify(True,args.root)},indent=2))
    else:
        del args.verify
        if not args.terms or args.min_pairs < 3:
            p.error("Supply a feature name or ID. Minimum matched donors must be at least three.")
        writer = csv.DictWriter(sys.stdout, delimiter="\t", fieldnames=COLS, lineterminator="\n")
        try:
            writer.writeheader()
            writer.writerows(find(**vars(args)))
        except ValueError as e:
            p.error(str(e))
        except BrokenPipeError:
            pass
