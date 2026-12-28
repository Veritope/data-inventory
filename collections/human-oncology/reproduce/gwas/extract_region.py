"""Select association records by original chromosome label and inclusive coordinates.

Example
    python extract_region.py /data/Oncology-GWAS GCST004746 GRCh37 1 760000 780000

Output is a header and the original matching TSV lines, in original file order.
Point coordinates must lie within the query. An interval is retained if start <=
query end and end >= query start. Verify the provider's endpoint convention
before biological interpretation. No liftover or allele recoding is performed.
Each request verifies the entire source file before writing results to stdout.
"""
import argparse
import gzip
import json
from pathlib import Path
import shutil
import sys
import tempfile
import zipfile

from verify_volumes import load, require, Tap, ROOT


def lines(stream):
    carry=b""
    while chunk:=stream.read(1<<20):
        complete=(carry+chunk).split(b"\n")
        carry=complete.pop()
        yield from complete
    if carry:
        yield carry


def select(source, record, chromosome, lo, hi, output):
    tap=Tap(source)
    raw=gzip.GzipFile(fileobj=tap) if record["member"].endswith(".gz") else tap
    rows=lines(raw)
    header=next(rows)
    exact=header.decode("utf-8-sig").strip().split("\t")
    require(exact==json.loads(record["columns_json"]),"Unexpected original header")
    cols=[v.strip('"') for v in exact]
    c=cols.index("chromosome")
    if "base_pair_location" in cols:
        a=b=cols.index("base_pair_location")
    else:
        a,b=cols.index("base_pair_start"),cols.index("base_pair_end")
    limit=max(a,b,c)+1
    target=chromosome.encode("ascii")
    valid={target,b'"'+target+b'"'}
    matched=0
    processed=0
    present=False
    output.write(header+b"\n")
    for line in rows:
        processed+=1
        fields=line.split(b"\t",limit)
        if fields[c] not in valid:
            continue
        present=True
        start=int(fields[a].strip(b'"'))
        if start>hi:
            continue
        end=start if b==a else int(fields[b].strip(b'"'))
        if end>=lo:
            output.write(line+b"\n")
            matched+=1
    if raw is not tap:
        raw.close()
    require(tap.read(1)==b"" and tap.size==int(record["bytes"]),"Original byte count mismatch")
    require(tap.md5.hexdigest()==record["provider_md5"],"Provider MD5 mismatch")
    require(tap.sha.hexdigest()==record["sha256"],"Source SHA-256 mismatch")
    require(processed==int(record["rows_after_header"]),"Original line count mismatch")
    require(present,"Chromosome label absent. Check chromosome_coverage.tsv for exact labels.")
    return matched


def run(args):
    require(1<=args.start<=args.end,"Expected positive inclusive coordinates with start <= end")
    h=load(args.manifest)
    hit=[v for group in h.values() for v in group.values() if v["accession"]==args.accession]
    require(len(hit)==1,"Accession is not in the released CC0 manifest")
    r=hit[0]
    require(r["assembly"]==args.assembly,
            "Assembly mismatch. "+r["accession"]+" uses "+r["assembly"]+". No conversion was attempted.")
    volume=args.directory/r["volume"]
    with zipfile.ZipFile(volume) as z, tempfile.SpooledTemporaryFile(max_size=8<<20) as result:
        member=r["member"]
        require(z.namelist().count(member)==1 and z.getinfo(member).file_size==int(r["bytes"]),
                "ZIP member differs from manifest")
        with z.open(member) as f:
            matched=select(f,r,args.chromosome,args.start,args.end,result)
        result.seek(0)
        shutil.copyfileobj(result,sys.stdout.buffer,1<<20)
    print(r["accession"],r["assembly"],"chromosome",args.chromosome,args.start,args.end,
          "verified and selected",matched,"rows",file=sys.stderr)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("accession")
    p.add_argument("assembly",choices=["GRCh37","GRCh38"])
    p.add_argument("chromosome",help="Exact original label, including the distinction between 23 and X")
    p.add_argument("start",type=int)
    p.add_argument("end",type=int)
    p.add_argument("--manifest",type=Path,default=ROOT/"verified-files.tsv")
    try:
        run(p.parse_args())
    except (ValueError,OSError,EOFError,IndexError,zipfile.BadZipFile) as error:
        p.error(str(error))
