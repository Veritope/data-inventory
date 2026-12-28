"""Check cached metadata, optionally verify the DepMap 24Q2 version API or seven local CSV files."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
from verify_amplicon_runs import fetch, read

API = "https://api.figshare.com/v2/articles/25880521/versions/1"


def check(live=False, folder=None):
    rows = read("depmap")
    assert len(rows) == len({r["file"] for r in rows}) == len({r["file_id"] for r in rows}) == 7
    if live:
        info = json.loads(fetch(API))
        assert info["id"] == 25880521 and info["version"] == 1
        by_id = {str(r["id"]): r for r in info["files"]}
    for r in rows:
        assert re.fullmatch("[0-9]+", r["file_id"])
        assert r["url"] == "https://ndownloader.figshare.com/files/" + r["file_id"]
        assert re.fullmatch("[0-9a-f]{32}", r["md5"]) and re.fullmatch("[0-9a-f]{64}", r["sha256"])
        assert int(r["records"]) >= int(r["distinct"]) > 0
        assert r["first_column"] in ("ModelID", "ProfileID", "ModelConditionID")
        if live:
            z = by_id[r["file_id"]]
            assert z["name"] == r["file"] and z["size"] == int(r["bytes"]) and z["computed_md5"] == r["md5"]
        if folder:
            assert Path(r["file"]).name == r["file"]
            path = folder / r["file"]
            if not path.exists():
                path = folder / ("depmap_24q2_" + r["file"])
            assert path.stat().st_size == int(r["bytes"])
            for algo in ("md5", "sha256"):
                with path.open("rb") as f:
                    assert hashlib.file_digest(f, algo).hexdigest() == r[algo]
            with path.open(encoding="utf-8-sig", newline="") as f:
                reader = csv.reader(f)
                header = next(reader)
                assert header[0] == r["first_column"]
                keys = set()
                n = 0
                for row in reader:
                    assert len(row) == len(header)
                    keys.add(row[0])
                    n += 1
            assert n == int(r["records"]) and len(keys) == int(r["distinct"])
    print("Checked seven DepMap records. API =", live, "local files =", bool(folder))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--files", type=Path)
    options = parser.parse_args()
    check(options.live, options.files)
