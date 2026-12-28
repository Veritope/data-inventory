"""Recheck two NCI-H2170 template comparisons from GSE293274.
By default, only check the summary totals. For sequence replay see README.md.
This is a sequencing QC diagnostic. It cannot establish a complete circular path.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import statistics
import subprocess
import tempfile

from verify_amplicon_runs import ROOT, fetch, read

GAP = "https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr8;start=127639025;end=127639233"
RUNS = ["SRR32906804", "SRR32906805"]
REPAIRS = {"1R_3L": "reference_gap", "3R_1L": "trim_right_47"}


def digest(file, kind="sha256"):
    with file.open("rb") as f:
        return hashlib.file_digest(f, kind).hexdigest()


def sha(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def rc(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def check():
    exp = read("joins")
    arcs = read("archives")
    assert len(arcs) == 2 and [a["run"] for a in arcs] == RUNS
    for a in arcs:
        row, = [r for r in read("runs") if r["run"] == a["run"]]
        assert row["series"] == "GSE293274" and a["spots"] == row["spots"] and a["bases"] == row["bases"]
        assert a["sra_https"] == "https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}".format(**a)
        assert a["capture_cpp_sha256"] == digest(ROOT / "amplicon_capture.cpp")
        assert a["ends_cpp_sha256"] == digest(ROOT / "amplicon_ends.cpp")
    assert len(exp) == 12
    amounts = {"rapid_even": [(147, 147), (145, 145)], "ligation": [(398, 396), (452, 451)],
               "rapid_odd": [(143, 143), (136, 136)]}
    for split, expected in amounts.items():
        for (key, method), (n, above) in zip(REPAIRS.items(), expected):
            sub = [q for q in exp if q["split"] == split and q["link"] == key]
            assert {q["model"] for q in sub} == {"direct", method}
            for q in sub:
                assert q["run"] == (RUNS[0] if split.startswith("rapid") else RUNS[1])
                assert n == int(q["anchored"]) == sum(int(q[col]) for col in ["improved", "worse", "tied"])
                assert int(q["improved"]) == (0 if q["model"] == "direct" else above)
                assert n >= int(q["at_least_85"]) >= int(q["at_least_90"]) >= int(q["at_least_95"]) >= 0
                assert 0 <= float(q["identity_q05"]) <= float(q["identity_median"]) <= 1
    print("Checked two join comparisons, three splits, two templates per comparison.")
    return exp, arcs


def graph(folder, gapfile):
    item, = [r for r in read("files") if r["series"] == "GSE293274"]
    gfa = folder / item["file"]
    assert digest(gfa) == item["sha256"]
    seq, links = {}, []
    with gzip.open(gfa, "rt") as f:
        for row in f:
            v = row.strip().split("\t")
            if v[0] == "S":
                seq[v[1]] = v[2]
            if v[0] == "L":
                assert v[2] == v[4] and v[5] == "0M"
                links.append((v[1], v[3]) if v[2] == "+" else (v[3], v[1]))
    assert set(links) == {("edge_1", "edge_3"), ("edge_3", "edge_1"), ("edge_1", "edge_2"), ("edge_2", "edge_1")}
    record = json.loads(gapfile.read_bytes() if gapfile else fetch(GAP))
    assert (record["genome"], record["chrom"], record["start"], record["end"]) == ("hg38", "chr8", 127639025, 127639233)
    gap = rc(record["dna"].upper())
    assert len(gap) == 208
    tips = {str(i) + side: (seq[k][-3200:] if side == "R" else rc(seq[k][:3200]))
            for side in ["R", "L"] for i, k in enumerate(sorted(seq), 1)}
    one = tips["1R"][-300:]
    three = tips["3R"][-300:]
    a, b = rc(tips["1L"])[:300], rc(tips["3L"])[:300]
    models = {("1R_3L", "direct"): one + b, ("1R_3L", "reference_gap"): one + gap + b,
              ("3R_1L", "direct"): three + a, ("3R_1L", "trim_right_47"): three + a[47:]}
    return seq, tips, models


def seed_list(seq):
    words = set()
    for edge in seq.values():
        for j in itertools.chain(range(0, len(edge)-26, 127), range(0, 12000-26, 11),
                                 range(len(edge)-12000, len(edge)-26, 11)):
            w = edge[j:j+27]
            if set(w) <= set("ACGT") and max(Counter(w).values()) <= 13:
                words.add(min(w, rc(w)))
    return "\n".join(sorted(words)) + "\n"


def extract(folder, work, seq, tips, record, capture, ends):
    k = record["run"]
    archive = folder / (k + ".sra")
    assert archive.stat().st_size == int(record["sra_bytes"]) and digest(archive, "md5") == record["sra_md5"]
    seeds = work / "seeds"
    seeds.write_text(seed_list(seq))
    tips_file = work / "tips"
    tips_file.write_text("\n".join(tips.values()) + "\n")
    assert digest(seeds) == record["anchors_sha256"] and digest(tips_file) == record["tips_sha256"]
    reads, pairs, summary = work / "reads.gz", work / "windows.gz", work / "summary"
    for argv, target in (([capture.resolve(), archive.resolve(), seeds, "1", record["spots"], summary], reads),
                         ([ends.resolve(), tips_file, reads, summary], pairs)):
        with subprocess.Popen(argv, stdout=subprocess.PIPE) as proc, gzip.open(target, "wb", compresslevel=2) as f:
            shutil.copyfileobj(proc.stdout, f, 1 << 20)
            assert proc.wait() == 0
        expected = (["spots", "bases", "retained", "retained_bases"] if target == reads
                    else ["retained", "retained_bases", "paired_windows"])
        assert summary.read_text().split()[:len(expected)] == [record[z] for z in expected]
    return pairs


def match(anchor, readseq, pos):
    import edlib
    a, b = max(0, pos-170), min(len(readseq), pos+len(anchor)+170)
    if b-a < .8*len(anchor):
        return None
    res = edlib.align(anchor, readseq[a:b], mode="HW", task="locations", k=int(.15*len(anchor)))
    if res["editDistance"] < 0:
        return None
    x, y = res["locations"][0]
    if abs(a+x-pos) > 165:
        return None
    return a+x, a+y+1, res["editDistance"]


def interiors(path, tips, record):
    with gzip.open(path, "rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == record["windows_sha256"]
    names = list(tips)
    hits = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            fields = line.rstrip().split("\t")
            spot, length, i, j, a, b, _, _, _, _, offset = map(int, fields[:-1])
            s = fields[-1]
            assert len(s) <= length
            a -= offset
            b -= offset
            if i > j:
                s = rc(s)
                i, j, a, b = j, i, len(s)-b, len(s)-a
            link = names[i] + "_" + names[j]
            if link not in REPAIRS or abs(a-b) > 2200:
                continue
            x = match(tips[names[i]][-1500:-300], s, a-1500)
            y = match(rc(tips[names[j]])[300:1500], s, b+300)
            if not x or not y or y[0] <= x[1]:
                continue
            score = x[2] + y[2]
            if (spot, link) not in hits or hits[spot, link][0] > score:
                hits[spot, link] = score, s[x[1]:y[0]]
    return hits


def compare(record, path, tips, models, rows):
    import edlib
    hits = interiors(path, tips, record)
    for r in rows:
        if r["run"] != record["run"]:
            continue
        method, link = r["model"], r["link"]
        template = models[link, method]
        assert sha(template) == r["template_sha256"]
        gain, ident, errors = [], [], []
        for (spot, name), (_, interval) in hits.items():
            if name != link or (r["split"] != "ligation" and spot % 2 != int(r["split"] == "rapid_odd")):
                continue
            changed = edlib.align(template, interval)["editDistance"]
            original = edlib.align(models[link, "direct"], interval)["editDistance"]
            gain.append(original - changed)
            ident.append(1 - changed / max(len(interval), len(template)))
            errors.append(changed)
        assert len(gain) == int(r["anchored"])
        assert sum(x > 0 for x in gain) == int(r["improved"])
        assert sum(x < 0 for x in gain) == int(r["worse"])
        assert statistics.median(gain) == float(r["median_errors_saved"])
        assert statistics.median(errors) == float(r["median_errors"])
        assert abs(statistics.mean(errors) - float(r["mean_errors"])) <= 5.01e-6
        assert abs(statistics.median(ident) - float(r["identity_median"])) <= 5.01e-7
        assert abs(statistics.quantiles(ident, n=20, method="inclusive")[0] - float(r["identity_q05"])) <= 5.01e-7
        for p in [85, 90, 95]:
            assert sum(v >= p / 100 for v in ident) == int(r[f"at_least_{p}"])
        print(r["split"], link, method, len(ident), "intervals verified.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, help="Directory of GFA and two normalized SRA files")
    parser.add_argument("--gap", type=Path, help="Local JSON from the UCSC GAP URL")
    parser.add_argument("--windows", type=Path, help="Replay from previously obtained SRR*.tips.gz instead of SRA")
    parser.add_argument("--capture", type=Path)
    parser.add_argument("--ends", type=Path)
    opt = parser.parse_args()
    exp, archives = check()
    if opt.folder:
        if not opt.windows and not (opt.capture and opt.ends):
            parser.error("provide --capture and --ends, or --windows")
        seq, tips, models = graph(opt.folder, opt.gap)
        for row in archives:
            with tempfile.TemporaryDirectory() as tmp:
                if opt.windows:
                    source = opt.windows / (row["run"] + ".tips.gz")
                else:
                    source = extract(opt.folder, Path(tmp), seq, tips, row, opt.capture, opt.ends)
                compare(row, source, tips, models, exp)
