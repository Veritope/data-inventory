"""Recheck a cross-project overlap in two public COLO320DM records.

With no arguments check the joins and the released summaries offline. With
--replay PATH_TO_EXECUTABLE, recover the relevant ranges in sparse temporary
files, verify their digests and rerun the raw VDB calculations. Optional
--archives DIR reads ranges from DIR/SRR*.sra instead of using HTTPS.
"""
import argparse
from array import array
from collections import Counter
import hashlib
import math
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile
from urllib.request import Request, urlopen

from verify_ecdna_runs import PAIR, ROOT, table

READ_LEN_START = dict(zip(PAIR, (1458048, 73989236)))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def region(record, start, stop, expected, size, archives):
    if archives:
        with (archives / (record["run"] + ".sra")).open("rb") as f:
            f.seek(start)
            data = f.read(stop - start)
    else:
        headers = {"Range": f"bytes={start}-{stop - 1}", "Accept-Encoding": "identity"}
        with urlopen(Request(record["url"], headers=headers), timeout=180) as response:
            assert response.status == 206
            assert response.headers["Content-Range"] == f"bytes {start}-{stop - 1}/{size}"
            data = response.read(stop - start + 1)
    assert len(data) == stop - start and sha(data) == expected
    return data


def decode(exe, archives, row, size, selected):
    assert sys.byteorder == "little" and array("I").itemsize == 4
    prefix = region(row, 0, int(row["prefix_bytes"]), row["prefix_sha256"], size, archives)
    off = READ_LEN_START[row["run"]]
    chunk = prefix[off:off + int(row["compressed_bytes"])]
    assert hashlib.md5(chunk).hexdigest() == row["compressed_md5"]
    with tempfile.TemporaryDirectory() as temp:
        src = Path(temp) / (row["run"] + ".sra")
        with src.open("wb") as out:
            out.truncate(size)
            out.write(prefix)
            for h in selected:
                a, b = int(h["start"]), int(h["end_exclusive"])
                out.seek(a)
                out.write(region(row, a, b, h["block_sha256"], size, archives))
        raw = subprocess.check_output([exe, src, "length"])
        qualities = subprocess.check_output([exe, src, "qual", *[x["spot"] for x in selected]])
    assert sha(raw) == row["ordered_sha256"]
    lengths = array("I", raw)
    assert len(lengths) == int(row["spots"]) and sum(lengths) == int(row["bases"])
    freq = Counter(lengths)
    assert (min(freq), max(freq)) == (int(row["min_length"]), int(row["max_length"]))
    assert len(freq) == int(row["n_lengths"]) and sum(x == 1 for x in freq.values()) == int(row["unique_lengths"])
    ordered = array("I")
    for n in sorted(freq):
        ordered.extend(array("I", [n]) * freq[n])
    assert sha(ordered) == row["sorted_sha256"]
    i = 0
    results = {}
    for d in selected:
        n, = struct.unpack_from("<I", qualities, i)
        s = int(d["spot"])
        assert n == lengths[s - 1] == int(d["length"]) and freq[n] == 1
        q = qualities[i + 4:i + 4 + n]
        i += 4 + n
        assert len(q) == n and max(q) <= 93
        assert sha(q) == d["quality_sha256"] and sha(q[::-1]) == d["reverse_sha256"]
        counts = Counter(q)
        assert len(counts) == int(d["different_scores"])
        assert math.isclose(sum(q) / n, float(d["mean"]), abs_tol=1e-8)
        entropy = -sum(m / n * math.log2(m / n) for m in counts.values())
        assert math.isclose(entropy, float(d["entropy"]), abs_tol=1e-8)
        results[s] = q
    assert i == len(qualities)
    return lengths, freq, results


def same(x, y):
    return sum(a == b for a, b in zip(x, y))


def check(exe=None, archives=None):
    runs = {q["run"]: q for q in table("ecdna-runs.tsv")}
    lengths = table("ecdna-lengths.tsv")
    samples = table("ecdna-quality-blocks.tsv")
    pairs = table("ecdna-quality-pairs.tsv")
    assert tuple(q["run"] for q in lengths) == PAIR
    assert len(pairs) == len({q["length"] for q in pairs}) == 32
    assert len(samples) == len({(q["run"], q["spot"]) for q in samples}) == 64
    assert len({q["quality_sha256"] for q in samples}) == 32
    assert lengths[0]["sorted_sha256"] == lengths[1]["sorted_sha256"]
    assert lengths[0]["ordered_sha256"] != lengths[1]["ordered_sha256"]
    validation = []
    for side, row in zip(("left", "right"), lengths):
        k = row["run"]
        record = runs[k]
        assert record["length_group"] == PAIR[0]
        for dest, src in (("bio", "project"), ("experiment", "srx"), ("original", "original_files"),
                          *[(v, v) for v in ["title", "original_md5", "sra_md5", "spots", "bases"]]):
            assert row[dest] == record[src]
        assert row["url"] == f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{k}/{k}"
        assert row["source_code"] == sha((ROOT / "genome_identity.cpp").read_bytes())
        assert int(row["spots"]) == int(row["matched_lengths"]) == 1906845 and int(row["bases"]) == 41090142790
        assert int(row["n_lengths"]) == 114879 and int(row["matched_positions"]) == 67
        assert int(row["bins_disagree"]) == 0 and row["shared_singletons"] == row["unique_lengths"] == "22743"
        size = int(record["sra_bytes"])
        pool = {q["spot"]: q for q in samples if q["run"] == k}
        assert len(pool) == 32
        for pair in pairs:
            assert pair[side] == k
            z = pool[pair[side + "_spot"]]
            assert z["url"] == row["url"] and pair["length"] == z["length"] and int(z["length"]) >= 10000
            assert int(z["block_first_row"]) <= int(z["spot"]) <= int(z["block_last_row"]) <= int(row["spots"])
            assert int(row["prefix_bytes"]) <= int(z["start"]) < int(z["end_exclusive"]) <= size
            for col in ["quality_sha256", "reverse_sha256", "block_sha256"]:
                assert re.fullmatch("[a-f0-9]{64}", z[col])
        if exe:
            validation.append(decode(exe, archives, row, size, list(pool.values())))
    index = {(r["run"], r["spot"]): r for r in samples}
    if exe:
        (a, x, left), (b, y, right) = validation
        assert x == y and same(a, b) == 67
        assert all(math.isclose(float(z["expected_positions_random_reorder"]), sum(n*n for n in x.values()) / len(a))
                   for z in lengths)
        eligible = [i for i, n in enumerate(a, 1) if n >= 10000 and x[n] == 1]
        assert len(eligible) == 22581
        assert [eligible[(2*j+1)*len(eligible)//64] for j in range(32)] == [int(q["left_spot"]) for q in pairs]
    for i, pair in enumerate(pairs):
        p, q = [index[(pair[s], pair[s + "_spot"])] for s in ("left", "right")]
        assert p["quality_sha256"] == q["quality_sha256"] != p["reverse_sha256"] == q["reverse_sha256"]
        assert pair["singleton_match"] == pair["direct_match"] == "1"
        assert pair["reversed_match"] == pair["control_perfect"] == "0"
        assert int(pair["same_reversed"]) < int(pair["same_direct"]) == int(pair["length"])
        nxt = pairs[(i+1) % len(pairs)]
        assert max(int(pair["control_same"]), int(pair["control_rev_same"])) < int(pair["control_length"])
        assert int(pair["control_length"]) == min(int(pair["length"]), int(nxt["length"]))
        if exe:
            l = left[int(pair["left_spot"])]
            r = right[int(pair["right_spot"])]
            c = right[int(nxt["right_spot"])]
            assert l == r and same(l, r[::-1]) == int(pair["same_reversed"])
            assert same(l, c) == int(pair["control_same"]) and same(l, c[::-1]) == int(pair["control_rev_same"])
    assert sum(int(q["length"]) for q in pairs) == 4081403
    print("VDB replay passed." if exe else "Offline cross-check passed.")
    print("32 matched quality vectors, 4,081,403 scores. No perfect cyclic control matches.")


if __name__ == "__main__":
    ps = argparse.ArgumentParser(description=__doc__)
    ps.add_argument("--replay", type=Path)
    ps.add_argument("--archives", type=Path)
    opt = ps.parse_args()
    if opt.archives and not opt.replay:
        ps.error("--archives requires --replay")
    check(opt.replay.resolve() if opt.replay else None, opt.archives)
