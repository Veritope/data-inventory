"""Regenerate an outcome-level audit from the normalized registry release.

Results are counts of supplied rows. Keep outcome and group identifiers local
to the registry record. A denominator can refer to sites, tests or time units.
"""
import argparse
import csv
import gzip
import sqlite3
from collections import defaultdict
from pathlib import Path

COLUMNS = ("nct scope mmr_mention observational_model time_perspective sampling_method "
           "patient_registry target_duration retention status has_results last_updated url").split()


def observations(archive):
    with gzip.open(archive, "rt", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            yield {key: row[key] for key in COLUMNS}


def checks(db):
    groups = defaultdict(set)
    denominators = defaultdict(list)
    values = defaultdict(list)
    comparisons = defaultdict(int)
    for n, i, g in db.execute("SELECT nct, outcome_index, group_id FROM outcome_groups"):
        groups[n, i].add(g)
    for n, i, g, c, unit, val in db.execute(
        "SELECT nct, outcome_index, group_id, class_index, units, value FROM outcome_denominators"
    ):
        if g not in groups[n, i] or not val or not val.isdecimal():
            raise ValueError(f"Unrecognized denominator for {n} outcome {i}")
        denominators[n, i].append((g, c, unit, int(val)))
    for n, i, g in db.execute("SELECT nct, outcome_index, group_id FROM outcome_values"):
        if g not in groups[n, i]:
            raise ValueError(f"Unrecognized measurement group for {n} outcome {i}")
        values[n, i].append(g)
    for key in db.execute("SELECT nct, outcome_index FROM outcome_comparisons"):
        comparisons[tuple(key)] += 1
    query = """SELECT nct, study_type, outcome_index, outcome_type, reporting_status
               FROM trials JOIN outcomes USING(nct) ORDER BY nct, outcome_index"""
    for n, kind, i, role, posted in db.execute(query):
        key = (n, i)
        den = denominators[key]
        val = values[key]
        people = [v for g, c, u, v in den if u == "Participants"]
        yield dict(nct=n, study_type=kind, outcome_index=i, outcome_type=role,
                   reporting_status=posted, result_groups=len(groups[key]),
                   denominator_rows=len(den), class_denominators=sum(c != 0 for g, c, u, v in den),
                   nonparticipant_denominators=len(den) - len(people),
                   zero_denominators=sum(v == 0 for g, c, u, v in den),
                   min_participants=min(people, default=None), max_participants=max(people, default=None),
                   measurement_rows=len(val), groups_with_measurements=len(set(val)),
                   comparison_rows=comparisons[key])


def export(path, rows):
    first = next(rows)
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(first), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("register", type=Path, help="observation_register.tsv.gz from register.py")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(args.database.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        export(args.output / "outcome-checks.tsv", checks(conn))
    export(args.output / "observational-studies.tsv", observations(args.register))
