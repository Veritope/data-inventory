"""Profile GWAS column counts, coordinates and statistics. Compile scan_columns.cpp first.

python scan_volumes.py /data/Oncology-GWAS ./scan_columns ./output
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

from verify_volumes import load, require, Tap, ROOT


def scan(entry, directory, program):
    cols=[s.strip('"') for s in json.loads(entry["columns_json"])]
    if "base_pair_location" in cols:
        start=end=cols.index("base_pair_location")
    else:
        start,end=cols.index("base_pair_start"),cols.index("base_pair_end")
    name="p_value" if "p_value" in cols else "neg_log_10_p_value"
    args=[len(cols),cols.index("chromosome"),start,end,cols.index(name),int(name!="p_value")]
    member=entry["member"]
    with zipfile.ZipFile(directory/entry["volume"]) as z, z.open(member) as original:
        src=Tap(original)
        stream=gzip.GzipFile(fileobj=src) if member.endswith(".gz") else src
        with subprocess.Popen([str(program.resolve()),*map(str,args)], stdin=subprocess.PIPE,stdout=subprocess.PIPE) as p:
            with p.stdin:
                shutil.copyfileobj(stream,p.stdin,1<<20)
            data=p.stdout.read().decode().splitlines()
            require(p.wait()==0,entry["accession"]+" scan failed")
        if stream is not src:
            stream.close()
        require(not src.read(1) and src.size==int(entry["bytes"]),member+" size")
        require(src.md5.hexdigest()==entry["provider_md5"] and src.sha.hexdigest()==entry["sha256"],member+" checksum")
    keys=("rows_after_header","width_errors","unparsed_coordinates","reversed_intervals",
          "nonpositive_start","zero_statistic","missing_statistic","unparsed_or_out_of_bounds")
    summary=dict(zip(keys,map(int,data[0].split("\t")),strict=True))
    require(summary["rows_after_header"]==int(entry["rows_after_header"]),member+" line count")
    common={k:entry[k] for k in ["catalog_id","accession","assembly"]}
    parts=[]
    for line in data[1:]:
        chrom,n,lo,hi,falls,blocks=line.split("\t")
        parts.append(dict(**common,chromosome=chrom,coordinate_rows=int(n),min_start=int(lo),max_end=int(hi),
                          start_decreases=int(falls),contiguous_blocks=int(blocks)))
    total=sum(r["coordinate_rows"] for r in parts)
    require(total+sum(summary[k] for k in keys[1:4])==summary["rows_after_header"],member+" coordinate accounting")
    return dict(**common,statistic=name,**summary,coordinate_rows=total,chromosome_labels=len(parts),
                start_decreases=sum(r["start_decreases"] for r in parts),
                contiguous_blocks=sum(r["contiguous_blocks"] for r in parts)),parts


def output(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run(args):
    entries=[r for files in load(args.manifest).values() for r in files.values()]
    summaries=[]
    parts=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        result=pool.map(lambda r: scan(r,args.directory,args.program),entries)
        for row,regions in result:
            summaries.append(row)
            parts.extend(regions)
            print(row["accession"],row["coordinate_rows"],row["width_errors"],row["unparsed_coordinates"],
                  row["unparsed_or_out_of_bounds"],flush=True)
    args.output.mkdir(parents=True,exist_ok=True)
    output(args.output/"coordinate_checks.tsv",summaries)
    output(args.output/"chromosome_coverage.tsv",parts)
    print(json.dumps({k:sum(r[k] for r in summaries) for k in summaries[0] if type(summaries[0][k])==int},indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("program",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--manifest",type=Path,default=ROOT/"verified-files.tsv")
    parser.add_argument("--workers",type=int,choices=[1,2,3,4],default=2)
    run(parser.parse_args())
