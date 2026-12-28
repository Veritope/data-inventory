"""Independent check of grouping assumptions and specimen-level assay coverage."""
from collections import Counter, defaultdict
import csv
from argparse import ArgumentParser
from pathlib import Path
import re
from design import HERE, Inputs, rows, sheet, single, save, stem, key, RF, RESP, POOL, DISEASE, PERSON, TYPE, PH, rectal, panels


def checks(inputs):
    d=inputs
    output=[]
    def count(project, measure, value, denominator, unit, further=""):
        if not 0 <= value <= denominator:
            raise ValueError("Invalid coverage count")
        output.append(dict(catalog_id=d.meta[project]["catalog_id"], pxd=project, measure=measure,
                           matched=value, denominator=denominator, unit=unit, description=further))

    plasma={}
    for k in ("PXD028885","PXD028944"):
        ann=d.annotations[k]
        ident=rows(d.one(k,"Protein_ID*.txt"))
        assert not any(name.startswith(("Intensity ", "LFQ intensity ")) for name in ident[0])
        ids={x["Majority protein IDs"] for x in ident}
        assert len(ids)==len(ident)
        donors=defaultdict(list)
        for r in ann:
            donors[r[PERSON]].append(r[DISEASE])
        assert all(len(set(v))==1 for v in donors.values())
        states={s:v[0] for s,v in donors.items()}
        count(k,"SCLC labels",sum(v=="small cell lung carcinoma" for v in states.values()),len(states),"individual label")
        count(k,"two files",sum(len(v)==2 for v in donors.values()),len(donors),"individual label")
        plasma[k]=ids,states
    a,aa=plasma["PXD028885"]
    b,bb=plasma["PXD028944"]
    for k,ids,st in [("PXD028885",a,aa),("PXD028944",b,bb)]:
        count(k,"shared protein groups",len(a&b),len(ids),"majority protein ID field",
              "Exact field equality between the two plasma projects. No sample-level intensities in these ID tables.")
        count(k,"same disease and label",sum(aa[x]==bb[x] for x in aa.keys()&bb.keys()),len(st),"individual label",
              "Project-local identifiers. Verify common donors in the publication before pooling.")

    for k in ("PXD029805","PXD029821"):
        lines=[x for x in panels(d) if x["pxd"]==k]
        count(k,"all named runs",sum(x["dda_files"]+x["dia_files"] for x in lines),len(d.raw[k]),"RAW file",
              "Original workbook resolves both DDA and DIA files. The SDRF covers DDA only.")
        count(k,"annotated Cellosaurus ID",sum(bool(x["cellosaurus"]) for x in lines),len(lines),"workbook line")
        count(k,"SCLC disease label",sum(x["design_disease"]=="small cell lung carcinoma" for x in lines),len(lines),"workbook line")
        yc=[x for x in lines if x["workbook_subtype"]=="SCLC-Y"]
        count(k,"SCLC-Y with different histology",sum(x["subtype_needs_review"] for x in yc),len(yc),"workbook line",
              "Original phenotype and community disease are separate fields.")
    k="PXD030422"
    selected,report=rectal(d)
    count(k,"ambiguous individuals",sum(r["individual_count"]>1 for r in report),len(report),"experiment column")
    count(k,"multiple runs",sum(r["mapping"]=="multiple_runs" for r in report),len(report),"experiment column")
    count(k,"no RAW match",sum(r["mapping"]=="unmatched" for r in report),len(report),"experiment column")
    count(k,"one unambiguous run",len(selected),len(report),"experiment column")
    for label in ("pCR","Non-pCR"):
        n=Counter(who for who,g in selected.values() if g==label)
        count(k,"two unambiguous runs "+label,sum(v==2 for v in n.values()),len(n),"individual label",
              "The denominator allows one or two runs. Both groups use one median per individual.")
    k="PXD052033"
    ann=d.annotations[k]
    people=defaultdict(set)
    for row in ann:
        if row[POOL]=="not pooled":
            people[row[PERSON]].add(row["characteristics[cell type]"])
    count(k,"both annotated compartments",sum(len(v)==2 for v in people.values()),len(people),"nonpooled individual label",
          "Covers small cell lung and bladder disease labels. A shared label alone does not ensure matched sections.")
    k="PXD055821"
    ann=d.annotations[k]
    phen=defaultdict(set)
    for row in ann:
        phen[row[PERSON]].add(row[PH])
    count(k,"more than one phenotype",sum(len(v)>1 for v in phen.values()),len(phen),"individual label",
          "This count applies only to the 92 annotated file names.")
    with d.one(k,"*DIANN.pg_matrix.tsv").open(encoding="utf-8-sig") as f:
        names={key(x) for x in next(csv.reader(f,delimiter="\t"))[5:]}
    count(k,"matrix stems in RAW",len(names & d.raw[k]),len(names),"measurement column")
    count(k,"matrix stems in SDRF",len(names & {key(x[RF]) for x in ann}),len(names),"measurement column",
          "Remove paths and the terminal .raw or .mzML extension. Do not transfer phenotypes.")
    k="PXD046999"
    for p in d.find(k,"*.csv"):
        new = "revision" in p.name
        archive_names={r["Zip Folder"] for r in rows(p,";")}
        base={key(x if x.lower().endswith(".zip") else x+".zip") for x in archive_names}
        count(k,("revised" if new else "initial")+" ZIP coverage",len(d.raw[k]&base),len(d.raw[k]),"RAW ZIP",
              "Case-insensitive archive names with an optional .zip suffix. File labels inside archives have a different unit.")
    for k in ("PXD015270","PXD036441"):
        for f in d.find(k,"*summary.txt"):
            summary=[r for r in rows(f) if r["Experiment"]]
            match={key(r["Raw file"]) for r in summary}&d.raw[k]
            count(k,"name match in "+f.name,len(match),len(summary),"run name",
                  "The summary can use different names. No inferred run-level relabeling.")
    return output


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("cache",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--sources",type=Path,default=HERE)
    a=p.parse_args()
    data=checks(Inputs(a.cache,a.sources))
    save(a.output/"protein-checks.tsv",data)
    print(len(data),"checks")
