#!/usr/bin/env python3
"""
Remap pHierCC output from numeric ST_id values back to original sample IDs.
"""

import argparse
import csv
import gzip
import sys

DEFAULT_LEVELS = [
    "HC0", "HC2", "HC5", "HC10", "HC20", "HC50", "HC100",
    "HC200", "HC400", "HC800", "HC1100", "HC1500", "HC1734",
    "HC1745", "HC2000", "HC2206", "HC2217", "HC2350",
    "HC2443", "HC2447", "HC2500", "HC2750"
]


def open_text(path, mode="rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, newline="")
    return open(path, mode, newline="")


def read_dicts(path):
    with open_text(path, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"ERROR: no header found in {path}")
        return list(reader), reader.fieldnames


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hiercc", required=True, help="pHierCC .HierCC.gz or TSV")
    ap.add_argument("--id-map", required=True, help="ID map from prep script")
    ap.add_argument("--out", required=True, help="Full remapped TSV")
    ap.add_argument("--selected-out", default=None, help="Optional selected HC-level TSV")
    ap.add_argument("--levels", default=",".join(DEFAULT_LEVELS), help="Comma-separated HC levels")
    args = ap.parse_args()

    id_rows, id_header = read_dicts(args.id_map)

    if not id_rows:
        raise SystemExit("ERROR: ID map is empty")
    if "ST_id" not in id_header or "original_id" not in id_header:
        raise SystemExit(f"ERROR: ID map must contain ST_id and original_id. Found: {id_header}")

    id_map = {row["ST_id"]: row for row in id_rows}

    hc_rows, hc_header = read_dicts(args.hiercc)

    if not hc_rows:
        raise SystemExit("ERROR: pHierCC output is empty")

    hc_id_col = hc_header[0]
    hc_cols = [c for c in hc_header if c != hc_id_col]

    extra_map_cols = [c for c in id_header if c not in {"ST_id", "original_id", "clean_id"}]
    out_header = ["original_id", "clean_id", "ST_id"] + extra_map_cols + hc_cols

    out_rows = []
    missing = []

    for row in hc_rows:
        st_id = row[hc_id_col]
        map_row = id_map.get(st_id)
        if map_row is None:
            missing.append(st_id)
            continue

        out_row = {
            "original_id": map_row["original_id"],
            "clean_id": map_row.get("clean_id", map_row["original_id"]),
            "ST_id": st_id,
        }

        for c in extra_map_cols:
            out_row[c] = map_row.get(c, "")

        for c in hc_cols:
            out_row[c] = row.get(c, "")

        out_rows.append(out_row)

    if missing:
        raise SystemExit(f"ERROR: {len(missing)} IDs missing from map. First: {missing[:10]}")

    with open(args.out, "w", newline="") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=out_header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"Wrote full remapped output: {args.out}")
    print(f"Rows written: {len(out_rows)}")

    if args.selected_out:
        requested = [x.strip() for x in args.levels.split(",") if x.strip()]
        present = [x for x in requested if x in hc_cols]
        absent = [x for x in requested if x not in hc_cols]

        selected_header = ["original_id", "clean_id", "ST_id"] + present

        with open(args.selected_out, "w", newline="") as out_fh:
            writer = csv.DictWriter(
                out_fh,
                fieldnames=selected_header,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            writer.writeheader()
            writer.writerows(out_rows)

        print(f"Wrote selected HC-level output: {args.selected_out}")
        print("Selected levels present: " + ", ".join(present))

        if absent:
            print("WARNING: selected levels not found: " + ", ".join(absent), file=sys.stderr)


if __name__ == "__main__":
    main()
