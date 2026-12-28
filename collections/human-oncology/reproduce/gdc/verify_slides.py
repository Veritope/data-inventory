"""Check all aggregate slide counts and section differences with SQL joins in memory."""
import argparse
import csv
from pathlib import Path
import json
import sqlite3
from statistics import median
from collections import Counter

METRICS=('percent_tumor_cells','percent_tumor_nuclei','percent_necrosis',
         'percent_normal_cells','percent_stromal_cells','percent_lymphocyte_infiltration')


def items(p):
    return json.loads(p.read_bytes())['data']['hits']


def rows(file):
    with file.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def run(cache,out):
    db=sqlite3.connect(':memory:')
    db.executescript("""
    CREATE TABLE labels(ref TEXT PRIMARY KEY, status TEXT);
    CREATE TABLE participants(cid TEXT PRIMARY KEY, project TEXT, label TEXT, colorectal INTEGER);
    CREATE TABLE objects(uuid TEXT PRIMARY KEY,cid TEXT,sid TEXT,part TEXT,role TEXT);
    CREATE TABLE slides(uuid TEXT,cid TEXT,sid TEXT,part TEXT,role TEXT,location TEXT,
      percent_tumor_cells REAL,percent_tumor_nuclei REAL,percent_necrosis REAL,
      percent_normal_cells REAL,percent_stromal_cells REAL,percent_lymphocyte_infiltration REAL,
      PRIMARY KEY(uuid,part));
    CREATE TABLE files(fid TEXT PRIMARY KEY, uuid TEXT,kind TEXT,strategy TEXT);
    """)
    for x in json.loads((cache/'coadread_tcga_pub'/'s.json').read_bytes()):
        if x['clinicalAttributeId']=='MSI_STATUS':
            db.execute('INSERT INTO labels VALUES (?,?)',(x['patientId'],x['value']))
    for pr in ['TCGA-COAD','TCGA-READ','HCMI-CMDC']:
        for x in items(cache/('map-'+pr+'.json')):
            db.execute("""INSERT INTO participants SELECT ?,?,coalesce(
                (SELECT status FROM labels WHERE ref=?),'absent'),?""",
                (x['case_id'],pr,x['submitter_id'],int(x['primary_site'] in ['Colon','Rectum','Rectosigmoid junction'])))
        for c in items(cache/'slide'/('slides-'+pr+'.json')):
            for s in c.get('samples',[]):
                for p in s.get('portions',[]):
                    for t in p.get('slides',[]):
                        db.execute('INSERT INTO slides VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',
                         (t['slide_id'],c['case_id'],s['sample_id'],p['portion_id'],s['sample_type'],
                          t['section_location'],*[t.get(k) for k in METRICS]))
    for name in cache.glob('colorectal-cases-*.json'):
        for c in items(name):
            for s in c.get('samples',[]):
                for p in s.get('portions',[]):
                    for uid in [p['portion_id']]+[x['aliquot_id'] for a in p.get('analytes',[]) for x in a.get('aliquots',[])]:
                        db.execute("INSERT INTO objects VALUES (?,?,?,?,?)",
                             (uid,c['case_id'],s['sample_id'],p['portion_id'],s.get('sample_type')))
    for p in cache.glob('colorectal-files-*.json'):
        for f in items(p):
            if f['data_type'] in ('Gene Expression Quantification','Protein Expression Quantification','Slide Image'):
                e,=f['associated_entities']
                db.execute('INSERT INTO files VALUES (?,?,?,?)',
                        (f['file_id'],e['entity_id'],f['data_type'].split()[0],f['experimental_strategy']))
    db.executescript("""
     CREATE TABLE hist AS SELECT s.*, f.fid,f.strategy,c.project,c.label,c.colorectal,
           count(*) OVER (PARTITION BY f.fid) AS n
       FROM slides s JOIN participants c USING(cid) JOIN files f USING(uuid) WHERE f.kind='Slide';
     CREATE TABLE profile AS SELECT o.*,f.kind,f.fid FROM objects o JOIN files f USING(uuid);
     CREATE INDEX assay_keys ON profile(cid,role,kind);
     CREATE INDEX assay_ports ON profile(part,kind);
    """)
    assert db.execute('SELECT count(DISTINCT fid),count(*) FROM hist').fetchone()==(2181,2218)
    coverage=rows(out/'slide-coverage.tsv')
    assert len(coverage)==39
    for r in coverage:
        q="""SELECT count(DISTINCT h.fid),count(DISTINCT CASE WHEN h.n>1 THEN h.fid END),
           count(DISTINCT h.sid),count(DISTINCT h.cid),count(DISTINCT a.cid),
           count(DISTINCT CASE WHEN a.sid=h.sid THEN a.cid END),
           count(DISTINCT CASE WHEN a.part=h.part THEN a.cid END),
           count(DISTINCT CASE WHEN a.part=h.part AND h.n=1 THEN a.cid END),
           count(DISTINCT b.cid),
           count(DISTINCT CASE WHEN b.sid=h.sid THEN b.cid END),
           count(DISTINCT CASE WHEN b.part=h.part THEN b.cid END),
           count(DISTINCT CASE WHEN b.part=h.part AND h.n=1 THEN b.cid END),
           count(DISTINCT CASE WHEN a.sid=h.sid AND h.sid=b.sid THEN h.cid END),
           count(DISTINCT CASE WHEN a.part=h.part AND h.n=1 AND h.sid=b.sid THEN h.cid END)
           FROM hist h LEFT JOIN profile a ON a.cid=h.cid AND a.role=h.role AND a.kind='Gene'
           LEFT JOIN profile b ON b.cid=h.cid AND b.role=h.role AND b.kind='Protein'
           WHERE h.project=? AND h.strategy=? AND h.role=? AND (?='project' OR h.colorectal=1)
             AND (?='all' OR ?=h.label)"""
        actual=db.execute(q,tuple(list(r.values())[:5]+[r['msi_status']])).fetchone()
        assert actual==tuple(map(int,list(r.values())[5:])),(actual,r)
    print('Verified',len(coverage),'coverage groups from slide, sample, portion and assay links.')
    result=rows(out/'slide-variation.tsv')
    expected={}
    for field in METRICS:
        for subset in ('all','rna_portion'):
            for group in ('all','MSS'):
                q=f"""WITH complete AS (
                SELECT project,cid,part,abs(max({field})-min({field})) AS delta
                FROM hist WHERE role='Primary Tumor' AND strategy='Tissue Slide' AND n=1
                   AND colorectal=1 AND (?='all' OR label='MSS')
                   AND (?='all' OR EXISTS(SELECT 1 FROM profile p WHERE p.part=hist.part AND p.kind='Gene'))
                GROUP BY project,cid,part HAVING count(*)=2 AND count({field})=2
                   AND sum(location='TOP')=1 AND sum(location='BOTTOM')=1)
                SELECT project,count(*),avg(delta) FROM complete GROUP BY project,cid"""
                vals=db.execute(q,(group,subset)).fetchall()
                for pr in {t[0] for t in vals}:
                    ds=[t[2] for t in vals if t[0]==pr]
                    if len(ds)<10:
                        continue
                    n=sum(t[1] for t in vals if t[0]==pr)
                    expected[pr,group,subset,field]=[len(ds),n,median(ds),sum(ds)/len(ds),
                                                                  sum(v>=10 for v in ds),sum(v>=20 for v in ds)]
    assert len(result)==len(expected)==60
    for r in result:
        values=expected.pop(tuple(list(r.values())[:4]))
        assert all(abs(v-float(w))<5.001e-7 for v,w in zip(values,list(r.values())[4:],strict=True))
    assert not expected
    print('Verified',len(result),'section comparisons including all minimum-case filters.')
    db.close()


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache',type=Path)
    parser.add_argument('results',type=Path)
    args=parser.parse_args()
    run(args.cache,args.results)
