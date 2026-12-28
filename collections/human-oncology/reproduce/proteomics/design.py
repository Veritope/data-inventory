"""Reconcile public PRIDE annotations. Output counts and nonpatient model labels."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import csv
import hashlib
import re
import openpyxl
from acquire import verify

HERE = Path(__file__).resolve().parent


def rows(path, sep="\t"):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=sep))


def save(path, records):
    if not records:
        raise ValueError(f"No rows for {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in records:
            if r.keys() != records[0].keys():
                raise ValueError("Inconsistent result keys")
            w.writerow(r)


def stem(s):
    return re.sub(r"\.(?:raw|mzml)$", "", re.split(r"[/\\]", s.strip())[-1].lower())


def key(s):
    return hashlib.sha256(stem(s).encode("utf-8")).hexdigest()


def sheet(path, which=0):
    w = openpyxl.load_workbook(path, read_only=True, data_only=True, keep_links=False)
    try:
        ws = w.worksheets[which] if isinstance(which, int) else w[which]
        return [list(r) for r in ws.values if any(v is not None and str(v).strip() for v in r)]
    finally:
        w.close()


def single(items):
    unique = set(items)
    if len(unique) != 1:
        raise ValueError(f"Expected a unique value, received {len(unique)}")
    return next(iter(unique))


class Inputs:
    def __init__(self, cache, sources=HERE, check=True):
        self.cache, self.sources = cache, sources
        self.records = rows(sources/"protein-inputs.tsv")
        self.meta = {x["pxd"]: x for x in rows(sources/"protein-projects.tsv")}
        self.raw = defaultdict(set)
        self.paths = defaultdict(list)
        for r in rows(sources/"protein-raw.tsv"):
            self.raw[r["pxd"]].add(r["stem_sha256"])
        for k, r in self.meta.items():
            if len(self.raw[k]) != int(r["raw_objects"]):
                raise ValueError("Duplicate normalized RAW file name")
        for r in self.records:
            p = cache/r["pxd"]/r["local_file"]
            if check:
                verify(r, p)
            self.paths[r["pxd"]].append(p)
        self.annotations = {k: rows(single(x)) if (x := self.find(k, "*sdrf.tsv")) else []
                            for k in self.meta}

    def find(self, pxd, pattern):
        return sorted(p for p in self.paths[pxd] if p.match(pattern))

    def one(self, pxd, pattern):
        return single(self.find(pxd, pattern))


RF = "comment[data file]"
DISEASE = "characteristics[disease]"
PERSON = "characteristics[individual]"
CELL = "characteristics[cell line]"
ID = "characteristics[cellosaurus accession]"
TYPE = "characteristics[material type]"
POOL = "characteristics[pooled sample]"
RESP = "characteristics[treatment response]"
LBL = "comment[label]"
PH = "characteristics[phenotype]"


def file_summary(d):
    output = []
    for k, record in d.meta.items():
        design = d.annotations[k]
        inputs = set(key(r[RF]) for r in design)
        part = [row for row in d.records if row["pxd"] == k]
        output.append(dict(catalog_id=record["catalog_id"], pxd=k, raw_objects=len(d.raw[k]),
            design_rows=len(design), distinct_design_names=len(inputs),
            matched_design_names=len(inputs & d.raw[k]),
            full_files=sum(r["verification"]=="full" for r in part),
            checked_members=sum(r["verification"]=="member" for r in part),
            inspected_bytes=sum(int(r["bytes"]) for r in part)))
    return output


def panels(d):
    """Join by file, then compare paired workbook line labels. No RRID inference for DIA."""
    output = []
    for k in ("PXD029805", "PXD029821"):
        book = sheet(d.one(k, "*.xlsx"))
        assert book[0][4:6] == ["Data acquisition mode", "Raw file ID"]
        rows1 = book[1:]
        ann = {key(x[RF]): x for x in d.annotations[k]}
        assert len(ann) == len(d.annotations[k])
        assert len(rows1) == len(d.raw[k]) and {key(r[5]) for r in rows1} == d.raw[k]
        assert {key(r[5]) for r in rows1 if r[4] == "DDA"} == set(ann)
        by_name = defaultdict(list)
        for r in rows1:
            by_name[r[0]].append(r)
        for name, recs in sorted(by_name.items()):
            selected = [ann[key(r[5])] for r in recs if key(r[5]) in ann]
            phenotype = single(r[2] for r in recs)
            cls = single(r[PH] for r in selected)
            assert cls.startswith({"CARCINOID": "lung carcinoid", "NSCLC":"non-small"}.get(phenotype,phenotype))
            disease = single(r[DISEASE] for r in selected)
            cell = single(r[CELL] for r in selected)
            rrid = single(r[ID] for r in selected)
            types = Counter(r[4] for r in recs)
            assert types["DIA"]+types["DDA"] == len(recs)
            output.append(dict(catalog_id=d.meta[k]["catalog_id"], pxd=k, workbook_line=name,
                workbook_subtype=phenotype, dda_files=types["DDA"], dia_files=types["DIA"],
                design_line=cell, design_disease=disease, design_phenotype=cls,
                cellosaurus=rrid if rrid.startswith("CVCL_") else "",
                subtype_needs_review=int(phenotype.startswith("SCLC-") and disease != "small cell lung carcinoma")))
    assert len(output)==58
    for i in range(29):
        assert all(output[i][f]==output[i+29][f] for f in
                   ("workbook_line","workbook_subtype","design_disease","cellosaurus"))
    return output


def h69(d):
    k = "PXD067850"
    inputs = {key(r[RF]): r for r in d.annotations[k]}
    assert set(inputs) == d.raw[k]
    with d.one(k,"Metadata*.txt").open(encoding="utf-16", newline="") as f:
        raw = list(csv.reader(f, delimiter="\t"))
    assert raw[0][:5] == ["Label raw file","label PG matrix","Treatment","ProtA Target","Replicate"]
    metadata = {r[1]: r for r in raw[1:] if r and r[0]}
    with d.one(k,"*.pg_matrix.tsv").open(encoding="utf-8-sig") as f:
        labels = next(csv.reader(f, delimiter="\t"))[5:]
    assert set(metadata) == set(labels) and len(labels)==len(inputs)==len(metadata)
    assert {key(r[0]) for r in metadata.values()} == set(inputs)
    result = []
    for j, label in enumerate(labels, 6):
        meta = metadata[label]
        r = inputs[key(meta[0])]
        treatment = r["factor value[treatment]"]
        target = r["factor value[protA target]"]
        flag = "control" if not meta[2] and treatment=="not available" else (
            "match" if meta[2]==treatment else "conflict")
        assert (target=="IgG" and meta[3]=="Control") or meta[3]==target
        result.append(dict(catalog_id=d.meta[k]["catalog_id"],pxd=k,matrix_column=j,
            matrix_label=label, cellosaurus=r[ID], original_group=meta[2],
            design_group=treatment, original_target=meta[3], design_target=target,
            replicate=meta[4], label_check=flag))
    return result


def multiplex(d):
    k = "PXD052033"
    inc = sheet(d.one(k, "*.xlsx"))[1:]
    groups = defaultdict(list)
    for r in d.annotations[k]:
        groups[(r["comment[sample preparation batch]"][-1],r[LBL][3:])].append(r)
    labels = {(str(r[6]).strip(), r[7].split(": ")[-1]): r[3] for r in inc}
    assert len(labels)==len(inc)==36 and set(groups)=={x for x,t in labels.items() if t!="N/A"}
    results = []
    for (batch, label), tissue in sorted(labels.items()):
        g = groups.get((batch,label))
        if g:
            assert len(g)==len({key(r[RF]) for r in g})==36
            assert all(key(r[RF]) in d.raw[k] for r in g)
        field = lambda name: single(r[name] for r in g) if g else ""
        results.append(dict(catalog_id=d.meta[k]["catalog_id"],pxd=k,plex=batch,reporter=label,
            workbook_tissue=tissue, design_rows=len(g or []), pooling=field(POOL),
            cell_type=field("characteristics[cell type]"), design_disease=field(DISEASE)))
    return results


def rectal(d):
    """Map experiment columns through run names. Never infer patients by experiment digits."""
    k = "PXD030422"
    light = {stem(x[RF]):x for x in d.annotations[k] if x[LBL]=="SILAC light"}
    heavy = {stem(x[RF]):x for x in d.annotations[k] if x[LBL]=="SILAC heavy"}
    assert set(light)==set(heavy) and {key(x) for x in light}==d.raw[k]
    assert all(x[TYPE]=="tissue" for x in light.values()) and all(x[TYPE]=="cell line" for x in heavy.values())
    with d.one(k,"*IDs.txt").open(encoding="utf-8-sig", newline="") as f:
        records = list(csv.reader(f,delimiter="\t"))
    assert records[1][1:3]==["Internal ID","Sample Name"] and records[1][13]=="pCR vs non-PCR"
    clinical = {x[1]:x for x in records[2:] if x[0].isdigit()}
    assert len(clinical)==61 and set(clinical)=={x[PERSON] for x in light.values()}
    for r in light.values():
        reference = clinical[r[PERSON]]
        assert reference[2]==r["source name"]
        assert {"pCR":"Pathologic Complete Response","Non-pCR":"Residual Disease"}[reference[13]]==r[RESP]
    join = defaultdict(list)
    for x in rows(d.one(k,"*summary.txt")):
        if x["Experiment"]:
            join[x["Experiment"]].append(stem(x["Raw file"]))
    prefix = "Ratio H/L normalized "
    with d.one(k,"*proteinGroups.txt").open(encoding="utf-8-sig") as f:
        head = next(csv.reader(f, delimiter="\t"))
    columns = {name[len(prefix):]:j for j,name in enumerate(head,1) if name.startswith(prefix)}
    assert set(join)==set(columns) and len(columns)==122
    selected, report = {}, []
    for exp, col in columns.items():
        names = join[exp]
        matched = [light[x] for x in names if x in light]
        individuals = set(x[PERSON] for x in matched)
        state = "unmatched" if not matched else "one_run" if len(names)==1 else "multiple_runs"
        if state=="one_run":
            who = single(individuals)
            selected[col] = (who, clinical[who][13])
        report.append(dict(catalog_id=d.meta[k]["catalog_id"],pxd=k,matrix_column=col,
            summary_runs=len(names), linked_runs=len(matched), individual_count=len(individuals),
            mapping=state, selected=int(state=="one_run")))
    assert len(selected)==114
    return selected, report


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--sources", type=Path, default=HERE)
    args=p.parse_args()
    d=Inputs(args.cache,args.sources)
    for name,action in [("coverage",file_summary),("panel",panels),("h69",h69),("multiplex",multiplex)]:
        result = action(d)
        save(args.out/("protein-"+name+".tsv"),result)
        print(name, len(result))
    selected, detail = rectal(d)
    save(args.out/"protein-rectal.tsv",detail)
    print("Rectal coverage", len(selected), "measurements and", len(set(selected.values())), "labels")


if __name__=="__main__":
    main()
