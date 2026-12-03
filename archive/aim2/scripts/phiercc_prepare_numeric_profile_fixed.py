#!/usr/bin/env python3
"""
Prepare chewBBACA ExtractCgMLST output for pHierCC.

Input:
  cgMLST95.tsv / cgMLST99.tsv / cgMLST100.tsv from chewBBACA ExtractCgMLST.

Output:
  1) pHierCC-ready profile with numeric ST_id in column 1.
  2) ID map from numeric ST_id back to original sample ID.

Important:
  Keep ST_id 1-based for pHierCC/HCCeval input: 1..N.
  HCCeval's off-by-one issue is fixed by patching pHierCC/getDistance.py,
  not by changing the profile to zero-based.
"""

import argparse
import csv
import gzip
import re
import sys

MISSING = {"", "NA", "NaN", "nan", ".", "-", "None", "none", "NULL", "null"}


def open_text(path, mode="rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, newline="")
    return open(path, mode, newline="")


def is_int_like(value):
    return re.fullmatch(r"-?\d+", str(value).strip()) is not None


def clean_isolate_id(value):
    value = str(value)
    m = re.search(r"(MB\d+|CR\d+)", value)
    return m.group(1) if m else value


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="ExtractCgMLST cgMLST TSV")
    ap.add_argument("--profile-out", required=True, help="Output pHierCC profile TSV or TSV.GZ")
    ap.add_argument("--id-map-out", required=True, help="Output ID map TSV")
    ap.add_argument("--start-id", type=int, default=1, help="Numeric ST_id start value; default 1")
    args = ap.parse_args()

    with open_text(args.input, "rt") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))

    if not rows:
        raise SystemExit(f"ERROR: empty input file: {args.input}")

    header = rows[0]
    data = rows[1:]

    if len(header) < 2:
        raise SystemExit("ERROR: expected first column as sample ID plus allele columns")

    expected_cols = len(header)
    bad_rows = [i + 2 for i, row in enumerate(data) if len(row) != expected_cols]
    if bad_rows:
        raise SystemExit(f"ERROR: ragged TSV. First bad rows: {bad_rows[:10]}")

    allele_idx = []
    dropped_idx = []

    for j in range(1, expected_cols):
        values = [row[j].strip() for row in data]
        non_missing = [v for v in values if v not in MISSING]
        if all(is_int_like(v) for v in non_missing):
            allele_idx.append(j)
        else:
            dropped_idx.append(j)

    if not allele_idx:
        raise SystemExit("ERROR: no numeric allele columns found")

    if dropped_idx:
        print(
            "WARNING: dropping nonnumeric columns after first ID column: "
            + ", ".join(header[j] for j in dropped_idx[:20]),
            file=sys.stderr,
        )

    with open_text(args.profile_out, "wt") as out_fh:
        writer = csv.writer(out_fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["ST_id"] + [header[j] for j in allele_idx])

        for i, row in enumerate(data):
            st_id = args.start_id + i
            allele_values = []
            for j in allele_idx:
                value = row[j].strip()
                if value in MISSING:
                    value = "0"
                if not is_int_like(value):
                    raise SystemExit(
                        f"ERROR: nonnumeric allele after masking at row {i + 2}, "
                        f"column {header[j]}: {value}"
                    )
                allele_values.append(value)

            writer.writerow([st_id] + allele_values)

    with open(args.id_map_out, "w", newline="") as out_fh:
        writer = csv.writer(out_fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["ST_id", "original_id", "clean_id", "original_id_column"])

        for i, row in enumerate(data):
            st_id = args.start_id + i
            original_id = row[0]
            writer.writerow([st_id, original_id, clean_isolate_id(original_id), header[0]])

    print("Prepared pHierCC profile")
    print(f"Input:           {args.input}")
    print(f"Profile output:  {args.profile_out}")
    print(f"ID map output:   {args.id_map_out}")
    print(f"ST_id range:     {args.start_id}..{args.start_id + len(data) - 1}")
    print(f"Isolates:        {len(data)}")
    print(f"Loci retained:   {len(allele_idx)}")
    print(f"Columns dropped: {len(dropped_idx)}")


if __name__ == "__main__":
    main()
