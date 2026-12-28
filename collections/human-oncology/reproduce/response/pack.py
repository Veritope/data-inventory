"""Make a lossless verified PRISM ZIP from the 33 downloaded originals."""
import argparse
import csv
import hashlib
from pathlib import Path
import tempfile
import zipfile

ROOT=Path(__file__).resolve().parent


def pack(raw,dest):
    if dest.exists() or dest.is_symlink():
        raise FileExistsError("Choose a new destination for the ZIP")
    with (ROOT/"files.tsv").open(encoding="utf-8",newline="") as f:
        refs=list(csv.DictReader(f,delimiter="\t"))
    if len(refs)!=33:
        raise ValueError("Unexpected number of input files")
    dest.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as work:
        temp=Path(work)/"prism.zip"
        with zipfile.ZipFile(temp,"x",compression=zipfile.ZIP_DEFLATED,compresslevel=4) as z:
            for r in refs:
                name=r["object_name"]
                if (r["release"] not in {"19Q4","20Q2"} or Path(name).name!=name or "\\" in name
                    or name in {".",".."} or r["license"]!="CC BY 4.0"):
                    raise ValueError("Unexpected object path or license")
                key=r["release"]+"/"+name
                path=raw/key
                if path.is_symlink() or not path.is_file() or path.stat().st_size!=int(r["bytes"]):
                    raise ValueError("Source file missing or different size for "+key)
                z.write(path,key)
        with zipfile.ZipFile(temp) as z:
            if len(set(z.namelist()))!=33:
                raise ValueError("Repeated file key")
            for r in refs:
                key=r["release"]+"/"+r["object_name"]
                with z.open(key) as f:
                    if hashlib.file_digest(f,"sha256").hexdigest()!=r["sha256"]:
                        raise ValueError("Different file content for "+key)
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        temp.replace(dest)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    pack(a.raw,a.output)
