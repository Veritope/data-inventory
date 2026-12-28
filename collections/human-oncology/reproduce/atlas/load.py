"""Load six primary HPA v26 measurement tables. External-source archives stay out.

A separate index preserves identities of all 27 files. Only 17 primary archives
are distributed here, including 11 companion label tables. For source citations
see source_files.tsv and the README.
"""
import csv
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import sqlite3
import zipfile

ROOT=Path(__file__).resolve().parent
MAIN={"normal_ihc_data":"hpa_normal_ihc","cancer_data":"hpa_cancer_ihc",
      "rna_tissue_hpa":"hpa_rna","rna_immune_cell":"hpa_rna",
      "rna_brain_region_hpa":"hpa_rna","subcellular_location":"hpa_locations"}
BODY="""
CREATE TABLE hpa_normal_ihc(
    gene_id TEXT NOT NULL, gene_name TEXT, tissue TEXT, ihc_tissue TEXT, cell_type TEXT,
    level TEXT, reliability TEXT,
    PRIMARY KEY(gene_id,tissue,ihc_tissue,cell_type)) WITHOUT ROWID;
CREATE TABLE hpa_cancer_ihc(
    gene_id TEXT NOT NULL, gene_name TEXT, cancer TEXT, high INTEGER, medium INTEGER,
    low INTEGER, not_detected INTEGER, scored INTEGER,
    CHECK(high+medium+low+not_detected=scored AND scored>0),
    PRIMARY KEY(gene_id,cancer)) WITHOUT ROWID;
CREATE TABLE hpa_rna(
    gene_id TEXT NOT NULL, gene_name TEXT, panel TEXT, label TEXT, tpm REAL, ptpm REAL, ntpm REAL,
    CHECK(tpm>=0 AND ptpm>=0 AND ntpm>=0),
    PRIMARY KEY(gene_id,panel,label)) WITHOUT ROWID;
CREATE TABLE hpa_locations(
    gene_id TEXT PRIMARY KEY, gene_name TEXT, reliability TEXT,
    main_location TEXT, additional_location TEXT, extracellular_location TEXT,
    enhanced TEXT, supported TEXT, approved TEXT, uncertain TEXT,
    variation_intensity TEXT, variation_spatial TEXT, cell_cycle_dependency TEXT, go_id TEXT
) WITHOUT ROWID;
CREATE TABLE hpa_panel_labels(
    source_file TEXT, row_number INTEGER, data_json TEXT NOT NULL,
    PRIMARY KEY(source_file,row_number)) WITHOUT ROWID;
"""
RNA={"rna_immune_cell":"Immune cell","rna_brain_region_hpa":"Brain region","rna_tissue_hpa":"Tissue"}


def source(path, record):
    if path.is_symlink() or path.stat().st_size!=int(record["bytes"]):
        raise ValueError("Unexpected size for "+path.name)
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=record["sha256"]:
            raise ValueError("Source digest mismatch for "+path.name)
    with zipfile.ZipFile(path) as z:
        item,=z.infolist()
        assert item.filename==record["member"] and item.file_size==int(record["uncompressed_bytes"])
        assert item.file_size<=100_000_000
        with z.open(item) as f, io.TextIOWrapper(f,encoding="utf-8-sig",newline="") as reader:
            records=csv.reader(reader,delimiter="\t",quoting=csv.QUOTE_NONE)
            header=next(records)
            assert len(header)==len(set(header))==int(record["column_count"])
            yield header
            i=0
            for i, row in enumerate(records,1):
                assert len(row)==len(header)
                yield row
            assert i==int(record["rows_after_header"])


def load(db,root=ROOT):
    if not __debug__:
        raise ValueError("Enable assertions")
    with (root/"source_files.tsv").open(newline="",encoding="utf-8") as f:
        files=[r for r in csv.DictReader(f,delimiter="\t") if r["file_scope"]=="HPA primary table"]
    if {r["object_name"] for r in files}!={p.name for p in (root/"sources").glob("*.zip")}:
        raise ValueError("HPA files do not match the primary manifest")
    db.executescript(BODY)
    for r in files:
        rows=source(root/"sources"/r["object_name"],r)
        header=next(rows)
        name=Path(r["member"]).stem
        if name not in MAIN:
            assert r["role"]=="supporting"
            db.executemany("INSERT INTO hpa_panel_labels VALUES(?,?,?)",
                            ((name,i,json.dumps(dict(zip(header,row)),ensure_ascii=False))
                             for i,row in enumerate(rows,1)))
            continue
        assert r["role"]=="primary"
        assert header[:2]==["Gene","Gene name"]
        table=MAIN[name]
        if name=="normal_ihc_data":
            assert header[2:]==["Tissue","IHC tissue name","Cell type","Level","Reliability"]
            db.executemany("INSERT INTO hpa_normal_ihc VALUES(?,?,?,?,?,?,?)",rows)
        elif name=="cancer_data":
            assert header[2:]==["Cancer","High","Medium","Low","Not detected"]
            def cases():
                for row in rows:
                    counts=[int(v) for v in row[3:]]
                    assert min(counts)>=0
                    yield row[:3]+counts+[sum(counts)]
            db.executemany("INSERT INTO hpa_cancer_ihc VALUES(?,?,?,?,?,?,?,?)",cases())
        elif name=="subcellular_location":
            assert header[2]=="Reliability" and header[-1]=="GO id" and len(header)==14
            db.executemany("INSERT INTO hpa_locations VALUES("+",".join(["?"]*14)+")",
                            (tuple(v or None for v in row) for row in rows))
        elif name in RNA:
            panel=RNA[name]
            assert header[2:]==[panel,"TPM","pTPM","nTPM"]
            db.executemany("INSERT INTO hpa_rna VALUES(?,?,?,?,?,?,?)",
                            ((g,s,panel,label,float(t),float(p),float(n)) for g,s,label,t,p,n in rows))
        else:
            raise ValueError("Unknown HPA source")
        query="SELECT count(*),count(DISTINCT gene_id) FROM "+table
        fetched=db.execute(query+" WHERE panel=?",(RNA[name],)).fetchone() if name in RNA else db.execute(query).fetchone()
        assert tuple(fetched)==(int(r["rows_after_header"]),int(r["distinct_genes"]))
    db.executescript("""
        CREATE TABLE hpa_gene_labels(gene_name TEXT NOT NULL, gene_id TEXT NOT NULL,
           PRIMARY KEY(gene_name,gene_id)) WITHOUT ROWID;
        INSERT OR IGNORE INTO hpa_gene_labels
           SELECT gene_name,gene_id FROM hpa_normal_ihc WHERE gene_name IS NOT NULL;
        INSERT OR IGNORE INTO hpa_gene_labels
           SELECT gene_name,gene_id FROM hpa_cancer_ihc WHERE gene_name IS NOT NULL;
        INSERT OR IGNORE INTO hpa_gene_labels
           SELECT gene_name,gene_id FROM hpa_rna WHERE gene_name IS NOT NULL;
        INSERT OR IGNORE INTO hpa_gene_labels
           SELECT gene_name,gene_id FROM hpa_locations WHERE gene_name IS NOT NULL;
        CREATE VIEW hpa_cancer_coverage AS
           SELECT cancer,count(*) AS gene_rows,min(scored) AS min_scored,
             max(scored) AS max_scored,count(DISTINCT scored) AS different_denominators
           FROM hpa_cancer_ihc GROUP BY cancer;
    """)
    audit=check(db)
    return audit


def check(db):
    def count(q):
        return db.execute("SELECT count(*) FROM ("+q+")").fetchone()[0]
    def rows(q):
        return [list(x) for x in db.execute(q)]
    result=dict(normal_rows=count("SELECT * FROM hpa_normal_ihc"),
                tumor_rows=count("SELECT * FROM hpa_cancer_ihc"),
                localizations=count("SELECT * FROM hpa_locations"),
                gene_ids=count("SELECT DISTINCT gene_id FROM hpa_gene_labels"),
                symbols_with_multiple_ids=count("SELECT gene_name FROM hpa_gene_labels GROUP BY gene_name HAVING count(*)>1"),
                rna_rows=count("SELECT * FROM hpa_rna"),
                rna_panels=rows("SELECT panel,count(DISTINCT label),count(DISTINCT gene_id) FROM hpa_rna GROUP BY panel ORDER BY panel"),
                cancer_only_genes=count("SELECT gene_id FROM hpa_cancer_ihc EXCEPT SELECT gene_id FROM hpa_normal_ihc"),
                normal_only_genes=count("SELECT gene_id FROM hpa_normal_ihc EXCEPT SELECT gene_id FROM hpa_cancer_ihc"),
                colorectal_scored=rows("SELECT scored,count(*) FROM hpa_cancer_ihc WHERE cancer='colorectal cancer' GROUP BY scored ORDER BY scored"),
                normal_reliability=rows("SELECT reliability,count(*) FROM hpa_normal_ihc GROUP BY reliability ORDER BY reliability"),
                label_rows=count("SELECT * FROM hpa_panel_labels"))
    assert result["tumor_rows"]==265538 and result["normal_rows"]==1179586
    assert result["rna_rows"]==20162*(40+19+11)
    return result


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=ROOT)
    parser.add_argument("--output",type=Path,help="New SQLite file. Default is an in-memory check.")
    args=parser.parse_args()
    if args.output and (args.output.exists() or args.output.is_symlink()):
        parser.error("Use a new path for the output database")
    db=sqlite3.connect(args.output or ":memory:")
    try:
        audit=load(db,args.root)
        expected=json.loads((ROOT/"validation.json").read_text(encoding="utf-8"))
        if audit!=expected:
            raise ValueError("Differences from the expected HPA validation counts")
        db.commit()
        if db.execute("PRAGMA integrity_check").fetchone()!=("ok",):
            raise ValueError("Database integrity check failed")
        print(json.dumps(audit,indent=2))
    finally:
        db.close()
