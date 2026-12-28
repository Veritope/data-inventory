"""Build a small, version-specific index for offline tissue maps.

The HTML viewer includes geometry and selected example genes. For another
gene it can read individual compressed chunks of the exact local HDF5 file.
"""
import argparse
import base64
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import struct
import zlib

import h5py
import numpy as np
from query import rows, gene_values, metadata

HERE = Path(__file__).resolve().parent
EXAMPLES = ["MITD1","EPCAM","MKI67","COL1A1","PTPRC","VIM","ACTB","GAPDH"]


def sha_file(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def blocks(path,dataset):
    # Verify the browser reader's assumptions against h5py, including the last padded chunk.
    kind = dataset.dtype
    width = dataset.chunks[0]
    if (kind.str not in ("<u2","<u4") or dataset.compression!="gzip" or not dataset.shuffle or dataset.fletcher32
            or dataset.scaleoffset is not None or len(dataset.shape)!=1):
        raise ValueError("Unsupported count layout")
    addresses=[]
    with path.open("rb") as f:
        for j in range(dataset.id.get_num_chunks()):
            d = dataset.id.get_chunk_info(j)
            if d.filter_mask or d.chunk_offset[0]!=j*width:
                raise ValueError("Skipped or missing HDF5 chunk")
            offset,size=d.byte_offset,d.size
            addresses.append([offset,size])
            f.seek(offset)
            decoded=zlib.decompress(f.read(size))
            a=np.frombuffer(decoded,dtype=np.uint8).reshape(kind.itemsize,width).T.copy().ravel().view(kind)
            expected=dataset[j*width:(j+1)*width]
            if not np.array_equal(a[:len(expected)],expected):
                raise ValueError("Offset decoding failed")
    if len(addresses)!=(len(dataset)+width-1)//width:
        raise ValueError("Sparse allocation")
    return dict(width=width,bytes=kind.itemsize,length=len(dataset),chunks=addresses)


def make(root):
    sections,positions=metadata(root)
    features=list(rows(root/"features.tsv.gz"))
    genes=[[x["ensembl"],x["symbol"],x["atlas_symbol"] if x["atlas_symbol"]!=x["symbol"] else ""]
           for x in features if x["feature_row"]!=""]
    if [int(x["feature_row"])for x in features if x["feature_row"]!=""]!=list(range(len(genes))):
        raise ValueError("Feature order changed")
    terms={}
    for name in EXAMPLES:
        ids=[j for j,x in enumerate(genes)if x[1]==name]
        if len(ids)!=1:
            raise ValueError("Expected a unique example")
        terms[name]=ids[0]
    source=root/"spatial.h5"
    result=dict(genes=genes,examples=terms,size=source.stat().st_size,sha256=sha_file(source),sections={})
    crc=0
    with source.open("rb") as fp:
        for chunk in iter(lambda:fp.read(1024*1024), b""):
            crc=zlib.crc32(chunk,crc)
    result["crc32"]=crc
    with h5py.File(source,"r")as f:
        for key,meta in sections.items():
            s=f[key]
            labels=sorted({row["label"] for row in positions[key]})
            scale=float(meta["scale"])
            p=[[round(int(r["pixel_col"])*scale,3),round(int(r["pixel_row"])*scale,3),
                labels.index(r["label"]),int(r["sum_counts"]),int(r["features"])] for r in positions[key]]
            example={str(i):gene_values(s,i).tolist()for i in terms.values()}
            address={field:blocks(source,s[field]) for field in ("indptr","umi","spot")}
            result["sections"][key]=dict(labels=labels,spots=p,counts=example,layout=address)
    return result


def output(root,outfile):
    content=json.dumps(make(root),ensure_ascii=False,separators=(",",":")).encode("utf-8")
    with outfile.open("wb")as f,gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0)as z:
        z.write(content)
    print("Index verified",outfile.name,len(content),outfile.stat().st_size)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=HERE)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    output(args.root,args.out or (args.root/"map-index.json.gz"))
