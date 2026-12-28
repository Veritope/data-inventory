"""Check NCI SCLC releases against each other, GEO, Cellosaurus and DepMap.

The inputs are local files whose digests are verified before parsing. ZIP members
are read as streams and never extracted. No network access or database writes.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import re
from statistics import median
import zipfile

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1] if (HERE.parents[1] / "nci-files.tsv").is_file() else HERE.parent / "catalog" / "review"
SWITCH = {"SW 1271": "NCI-H2066", "NCI-H2066": "SW 1271"}
RNA_CONTROLS = {"NLRna1", "NLRna2", "NARna"}
MISSING = {"", "NA", "null", "nan"}


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def output(folder, name, records):
    records = list(records)
    with (folder / ("nci-" + name + ".tsv")).open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for r in records:
            if any(re.search(r"[\r\n\t]", str(x)) for x in r.values()):
                raise ValueError("Unexpected control character")
            writer.writerow(r)
    print(name, len(records), flush=True)


def verified(cache, row):
    p = cache / row["object_name"]
    if not p.resolve().is_relative_to(cache.resolve()) or p.is_symlink():
        raise ValueError("Invalid file path")
    with p.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != row["sha256"] or p.stat().st_size != int(row["bytes"]):
        raise ValueError("Snapshot changed for " + p.name)
    return p


def norm(s):
    return re.sub("[^A-Z0-9]", "", s.upper())


def within_nci(name):
    # These three labels have distinct punctuation in the molecular and response files.
    key = norm(name)
    return {"H69CPR": "NCIH69CPR", "H69LX10": "NCIH69LX10",
            "H69VCR": "NCIH69VCRR", "NCIH69VCR": "NCIH69VCRR"}.get(key, key)


def numeric(s):
    if s in MISSING:
        return None
    value = float(s)
    if not math.isfinite(value):
        raise ValueError("Unexpected nonfinite value")
    return value


def response(path):
    content = {}
    with zipfile.ZipFile(path) as z:
        for member in z.infolist():
            if member.filename == "tmp/README":
                z.read(member)
                continue
            match = re.fullmatch(r"(?:tmp/)?sclc_export_([a-z_]+)[._](?:19FEB2016|22DEC2021)\.csv", member.filename)
            assert match and match[1] not in content
            with z.open(member) as stream:
                it = csv.reader(io.TextIOWrapper(stream, encoding="utf-8-sig", newline=""))
                header = next(it)
                data = []
                for entry in it:
                    assert len(entry) == len(header)
                    data.append(entry)
                content[match[1]] = data
    panel = dict(content["cell_line"])
    chemicals = {c[0]: tuple(c[1:]) for c in content["compound"]}
    experiments = {key: (line, nsc) for key, nsc, high, line in content["experiment"]}
    curves = {e[0]: tuple(e[1:]) for e in content["experiment_curve"]}
    assert len(panel) == len(content["cell_line"]) == 76
    assert len(chemicals) == len(content["compound"]) == 526
    assert len(experiments) == len(content["experiment"]) == len(curves) == len(content["experiment_curve"])
    assert curves.keys() == experiments.keys()
    well = defaultdict(dict)
    for key, level, mean, sd, count in content["experiment_dose_resp_element"]:
        n = int(count)
        assert 0 <= n <= 3 and (n == 0) == (mean == "") and (n <= 1) == (sd == "")
        assert key in experiments and level not in well[key]
        well[key][level] = (numeric(mean), numeric(sd), n)
    signatures = defaultdict(list)
    pairs = defaultdict(list)
    for key, (line, nsc) in experiments.items():
        assert line in panel and nsc in chemicals and len(well[key]) == 9
        assert curves[key][-1] in {"<", "=", ">"}
        signatures[nsc, *curves[key]].append((line, key))
        pairs[line, nsc].append((float(curves[key][-2]), curves[key][-1], key))
    return panel, chemicals, dict(signatures), dict(pairs), dict(well)


def compare_response(src, out):
    old, c0, s0, _, raw0 = response(src["legacy.zip"])
    panel, c1, s1, pairs, raw1 = response(src["archive.zip"])
    assert s0.keys() == s1.keys() and old.keys() == panel.keys() and c0.keys() == c1.keys()
    assert not (raw0.keys() & raw1.keys())
    single, switches = Counter(), Counter()
    max_delta = [0.0, 0.0]
    for signature, values in s0.items():
        current = s1[signature]
        assert Counter(SWITCH.get(line, line) for line, key in values) == Counter(line for line, key in current)
        if len(values) != 1:
            continue
        (before, i), (after, j) = values[0], current[0]
        single[after] += 1
        switches[after] += int(before != after)
        assert raw0[i].keys() == raw1[j].keys()
        for level, row in raw0[i].items():
            new = raw1[j][level]
            assert row[2] == new[2]
            for k in range(2):
                assert (row[k] is None) == (new[k] is None)
                if row[k] is not None:
                    max_delta[k] = max(max_delta[k], abs(row[k] - new[k]))
    assert max(max_delta) < 1e-8
    print("Replicate summary maxima", max_delta, "changed compound annotations",
          sum(c0[k] != c1[k] for k in c0), flush=True)

    # Compare the lookup table under two descriptive aggregation conventions.
    # The comparison includes the finite limits supplied for censored fits.
    with gzip.open(src["GSE73160_NCI-SCLC_median-log10-IC50.csv.gz"], "rt", encoding="utf-8-sig", newline="") as f:
        it = csv.reader(f)
        header = next(it)
        ns = [v.removeprefix("NSC") for v in header[1:]]
        assert len(ns) == len(set(ns)) and set(ns) == c1.keys()
        matrix = {}
        for row in it:
            assert len(row) == len(header)
            for n, v in zip(ns, row[1:]):
                if v != "NA":
                    assert (row[0], n) not in matrix
                    matrix[row[0], n] = numeric(v)
    assert matrix.keys() == pairs.keys()
    per = defaultdict(Counter)
    for (line, code), values in pairs.items():
        counts = per[line]
        counts["assayed_pairs"] += 1
        counts["multiple_experiments"] += int(len(values) > 1)
        for log_value, flag, key in values:
            counts[flag] += 1
            counts["experiments"] += 1
            for mean, sd, n in raw1[key].values():
                counts["replicates_" + str(n)] += 1
        v = [e[0] for e in values]
        ref = matrix[SWITCH.get(line, line), code]
        simple = median(v) + 6
        transformed = math.log10(median(10 ** s for s in v)) + 6
        counts["same_name_matches"] += int(abs(simple - matrix[line, code]) <= 1e-8)
        counts["legacy_log_matches"] += int(abs(simple - ref) <= 1e-8)
        counts["legacy_linear_matches"] += int(abs(transformed - ref) <= 1e-8)
        if len(v) == 1:
            assert abs(simple - ref) <= 1e-8
    checks = []
    for line in sorted(per):
        c = per[line]
        checks.append(dict(nci_label=line, experiments=c["experiments"], assayed_pairs=c["assayed_pairs"],
                           multiple_experiments=c["multiple_experiments"], exact_calls=c["="],
                           upper_bounds=c["<"], lower_bounds=c[">"], unique_fits=single[line],
                           legacy_label=SWITCH.get(line, line), changed_labels=switches[line],
                           replicate_zero=c["replicates_0"], replicate_one=c["replicates_1"],
                           replicate_two=c["replicates_2"], replicate_three=c["replicates_3"],
                           same_name_matches=c["same_name_matches"], legacy_log_matches=c["legacy_log_matches"],
                           legacy_linear_matches=c["legacy_linear_matches"]))
    output(out, "response", checks)
    return panel, old, set(per)


def lineages(cv, panel, old, assayed, methylation, registry, out):
    current = {}
    for name in sorted(panel.keys() - RNA_CONTROLS):
        recs = json.loads(cv[name].read_bytes())["Cellosaurus"]["cell-line-list"]
        hits = [r for r in recs if norm(name) in {norm(x["value"]) for x in r["name-list"]}]
        record, = hits
        assert "9606" in {x["accession"] for x in record["species-list"]}
        accession, = [x["value"] for x in record["accession-list"] if x["type"] == "primary"]
        assert re.fullmatch("CVCL_[0-9A-Z]+", accession) and accession not in current
        current[accession] = (name, record)
    assert len(current) == 73
    models = defaultdict(list)
    for r in rows(registry):
        if r["RRID"] in current and r["release"] in ("24Q2", "24Q4"):
            models[r["release"], r["RRID"]].append(r)
    entries, linked = [], []
    for ac, (name, record) in sorted(current.items(), key=lambda x: x[1][0]):
        display, = [v["value"] for v in record["name-list"] if v["type"] == "identifier"]
        diagnosis = sorted(v["label"] for v in record.get("disease-list", []) if v["database"] == "NCIt")
        parents = sorted(v["accession"] for v in record.get("derived-from", []) if v["accession"] in current)
        shared = sorted(v["accession"] for v in record.get("same-origin-as", []) if v["accession"] in current)
        labels = []
        for version in ("24Q2", "24Q4"):
            group = models[version, ac]
            labels.append(len(group))
            for r in sorted(group, key=lambda x: x["model_id"]):
                linked.append(dict(nci_label=name, cellosaurus=ac, release=version,
                                   model_id=r["model_id"], model_name=r["CellLineName"],
                                   model_cohort=r["cohort"], oncotree_code=r["OncotreeCode"],
                                   oncotree_subtype=r["OncotreeSubtype"], rrid_matches=len(group)))
        entries.append(dict(nci_label=name, panel=panel[name], previous_panel=old[name],
                            has_response=int(name in assayed), epic_column=int(within_nci(name) in methylation),
                            cellosaurus=ac, cellosaurus_name=display, ncit_disease=" | ".join(diagnosis),
                            parent_in_panel=",".join(parents), shared_origin_in_panel=",".join(shared),
                            depmap_24q2=labels[0], depmap_24q4=labels[1],
                            url="https://www.cellosaurus.org/" + ac))
    output(out, "labels", entries)
    output(out, "depmap", linked)


def series(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        it = csv.reader(f, delimiter="\t")
        for row in it:
            if not row:
                continue
            if row[0] == "!Sample_title":
                names = row[1:]
            if row[0] == "!Sample_geo_accession":
                codes = row[1:]
            if row[0] == "ID_REF":
                assert row[1:] == codes and len(names) == len(set(codes)) == len(codes)
                yield names
                break
        for row in it:
            if not row:
                continue
            if row[0] == "!series_matrix_table_end":
                return
            assert len(row) == len(names) + 1
            yield row
    raise ValueError("Incomplete GEO file " + path.name)


def beta(path):
    # The provider's member name contains parent-directory components. Use the
    # checked archive as a stream only. Never write a path supplied by a ZIP.
    with zipfile.ZipFile(path) as z:
        member, = z.infolist()
        assert member.file_size < 510_000_000
        with z.open(member) as stream:
            it = csv.reader(io.TextIOWrapper(stream, encoding="utf-8-sig", newline=""))
            header = next(it)
            assert header[0] == "probe" and len(header) == 67
            yield header[1:]
            for row in it:
                assert len(row) == len(header)
                yield row


def check_probes(src, out):
    big = beta(src["meth_filtered.zip"])
    small = beta(src["meth_before.zip"])
    geo = series(src["GSE145156_series_matrix.txt.gz"])
    a, b = next(geo), next(big)
    assert b == next(small)
    head = list(itertools.islice(geo, 100))
    start = list(itertools.islice(big, 100))
    assert len(head) == len(start) == 100

    def initial(data):
        return {tuple(map(numeric, v)): i for i, v in enumerate(zip(*(r[1:] for r in data)))}
    g, n = initial(head), initial(start)
    assert len(g) == len(a) == 70 and len(n) == len(b) == 66 and n.keys() <= g.keys()
    order = sorted((j, g[k]) for k, j in n.items())
    absent = Counter()
    # Require every overlapping probe row to have the same order and values.
    # The smaller NCI file can order its rows independently.
    def signature(row):
        return hashlib.sha256("\t".join(row[1:]).encode()).digest()
    all_probes = {}
    combined = zip(itertools.chain(head, geo), itertools.chain(start, big), strict=True)
    for x, y in combined:
        assert x[0] == y[0] and y[0] not in all_probes
        all_probes[y[0]] = signature(y)
        for j, i in order:
            s, t = x[i + 1], y[j + 1]
            if s == t and t not in MISSING:
                continue
            assert numeric(s) == numeric(t)
            if t in MISSING:
                absent[j] += 1
    count = len(all_probes)
    small_n = 0
    for row in small:
        assert all_probes.pop(row[0]) == signature(row)
        small_n += 1
    assert (count, small_n, len(all_probes)) == (866091, 760637, 105454)
    output(out, "epic", (dict(nci_column=j + 1, nci_label=b[j], geo_column=i + 1, geo_label=a[i],
                               normalized_name_match=int(norm(b[j]) == norm(a[i])),
                               matched_numeric=count - absent[j], both_missing=absent[j],
                               shared_probes=small_n, larger_only=count - small_n) for j, i in order))
    return b


def expression(src, panel, assayed, epic, out):
    active = {within_nci(v) for v in assayed if panel[v] == "Small Cell Lung Cancer"}
    assert len(active) == 67
    assert set(map(within_nci, epic)) == active - {within_nci("COR L88")}
    matrices = []

    def summary(file, features, labels, missing=0):
        assert len(set(labels)) == len(labels)
        matrices.append(dict(object_name=file, feature_count=features, profile_count=len(labels),
                             matrix_entries=features * len(labels), missing_values=missing))

    keys = set()
    with (src["rna.csv"]).open(encoding="utf-8", newline="") as x, \
            (src["rna_legacy.csv"]).open(encoding="utf-8", newline="") as y:
        current, legacy = csv.reader(x), csv.reader(y)
        columns, old = next(current), next(legacy)
        assert columns[0] == "TranscriptClusterID" and columns[77] == "UNIT_ID"
        assert set(columns[1:77]) == panel.keys() and [SWITCH.get(a, a) for a in columns] == old
        missing = 0
        for row, previous in zip(current, legacy, strict=True):
            assert row == previous and len(row) == len(columns) and row[0] not in keys
            keys.add(row[0])
            missing += sum(numeric(s) is None for s in row[1:77])
        summary("rna.csv", len(keys), columns[1:77], missing)
        summary("rna_legacy.csv", len(keys), old[1:77], missing)

    filename = "GSE73160_series_matrix.txt.gz"
    it = series(src[filename])
    geo = [re.sub("^HuEx_[0-9]+_", "", v) for v in next(it)]
    assert geo == old[1:77]
    indices = set()
    missing = 0
    for row in it:
        assert row[0] not in indices and row[0] not in keys
        indices.add(row[0])
        missing += sum(value in MISSING for value in row[1:])
    assert len(indices) == 284258
    summary(filename, len(indices), geo, missing)

    corrected, original = {}, {}
    for file, dest in (("mirna.tsv", corrected), ("mirna_legacy.tsv", original)):
        for entry in rows(src[file]):
            key = entry["miRNAName"], entry["CellLineName"]
            assert key not in dest
            dest[key] = numeric(entry["Expression"])
        features = {k[0] for k in dest}
        labels = {k[1] for k in dest}
        assert len(dest) == len(features) * len(labels)
        assert labels == panel.keys() - {"A549/ATCC"}
        summary(file, len(features), labels, sum(v is None for v in dest.values()))
    assert {(k, SWITCH.get(l, l)): v for (k, l), v in original.items()} == corrected

    filename = "GSE73161_series_matrix.txt.gz"
    it = series(src[filename])
    mi = [v.removesuffix("_miRNA") for v in next(it)]
    g = {(r[0], name): numeric(x) for r in it for name, x in zip(mi, r[1:], strict=True)}
    assert g.keys() == corrected.keys() and all(x is not None for x in g.values())
    summary(filename, len(features), mi)
    alt = "GSE73161_normalized_data_with_annotation.txt.gz"
    with gzip.open(src[alt], "rt", encoding="utf-8", newline="") as f:
        it = csv.reader(f, delimiter="\t")
        mi2 = next(it)[3:]
        m = {(r[0], name): numeric(x) for r in it for name, x in zip(mi2, r[3:], strict=True)}
        assert m == g
        summary(alt, len(features), mi2)
    checks = []
    for label in sorted(labels):
        coord = [(k, label) for k in sorted(features)]
        pairs = {"current": corrected, "legacy": original}
        rec = dict(nci_label=label, mirna_features=len(coord))
        for version, data in pairs.items():
            delta = [abs(g[t] - data[t]) for t in coord]
            rec[version + "_mean_abs"] = f"{math.fsum(delta) / len(delta):.10g}"
            rec[version + "_max_abs"] = f"{max(delta):.10g}"
        checks.append(rec)
    output(out, "mirna", checks)

    for file, leading in (("rna_adjusted.csv", 1), ("mirna_adjusted.csv", 1), ("meth_regions.csv", 3)):
        with src[file].open(encoding="utf-8", newline="") as f:
            it = csv.reader(f)
            header = next(it)
            cols = header[leading:]
            assert set(map(within_nci, cols)) == (active if leading == 1 else set(map(within_nci, epic)))
            seen = set()
            missing = 0
            for row in it:
                key = row[0] if leading == 1 else tuple(row[:2])
                assert len(row) == len(header) and key not in seen
                seen.add(key)
                missing += sum(numeric(v) is None for v in row[leading:])
            if file == "rna_adjusted.csv":
                assert seen == keys
            elif file == "mirna_adjusted.csv":
                dictionary = list(rows(src["mirna_names.tsv"]))
                assert len(dictionary) == len(seen) == len(features) == 800
                assert {r["GeneName"] for r in dictionary} == features
                assert len({r["Accession"] for r in dictionary}) == 800
                assert features - seen == {"hsa-miR-548x-3p"}
                assert seen - features == {"hsa-miR-548X-3p"}
                assert len({v.casefold() for v in seen | features}) == 800
            else:
                assert len(seen) == 108795
            summary(file, len(seen), cols, missing)
    output(out, "matrices", sorted(matrices, key=lambda r: r["object_name"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--registry", type=Path, required=True, help="DepMap model_registry.tsv")
    parser.add_argument("--review", type=Path, default=REVIEW)
    args = parser.parse_args()
    source = {r["object_name"]: verified(args.cache, r) for r in rows(args.review / "nci-files.tsv")}
    cv = {r["nci_label"]: verified(args.cache, r) for r in rows(args.review / "nci-cellosaurus.tsv")}
    args.out.mkdir(parents=True, exist_ok=True)
    panel, old, assayed = compare_response(source, args.out)
    epic = check_probes(source, args.out)
    lineages(cv, panel, old, assayed, set(map(within_nci, epic)), args.registry, args.out)
    expression(source, panel, assayed, epic, args.out)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
