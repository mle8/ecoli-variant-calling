#!/usr/bin/env python3

import argparse
import glob
import os
import re
from collections import Counter

import pandas as pd


VALID_GROUPS = set([
    "A", "B1", "B2", "C", "D", "E", "F",
    "cladeI", "cladeII", "cladeIII", "cladeIV", "cladeV",
    "CladeI", "CladeII", "CladeIII", "CladeIV", "CladeV",
    "unknown", "Unknown", "NA", "N/A",
])


def parse_args():
    parser = argparse.ArgumentParser(
        description="Summarize EzClermont outputs across recursive stop groups."
    )

    parser.add_argument(
        "--variant-dir",
        required=True,
        help="Path to variant_calling directory.",
    )

    parser.add_argument(
        "--metadata",
        required=False,
        default=None,
        help="metadata.tsv with id and full_id columns.",
    )

    parser.add_argument(
        "--stop-categories",
        default=(
            "STOP_PRIMARY,"
            "STOP_EXPLORATORY,"
            "STOP_TERMINAL_SIZE,"
            "STOP_MAX_DEPTH,"
            "STOP_SMALL,"
            "STOP_PAIR_POOR"
        ),
        help="Comma-separated stop categories to summarize.",
    )

    parser.add_argument(
        "--out-isolate",
        required=True,
        help="Output isolate-level TSV.",
    )

    parser.add_argument(
        "--out-summary",
        required=True,
        help="Output summary TSV.",
    )

    return parser.parse_args()


def parse_phylogroup(raw_text):
    text = raw_text.strip()

    if not text:
        return "NA"

    patterns = [
        r"phylo(?:group|type)?\s*[:=]\s*([A-Z0-9a-z]+)",
        r"Clermont(?:\s+phylo\w*)?\s*[:=]\s*([A-Z0-9a-z]+)",
        r"group\s*[:=]\s*([A-Z0-9a-z]+)",
    ]

    for pattern in patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)

        if match:
            candidate = match.group(1).strip()

            if candidate in VALID_GROUPS:
                return candidate

            if candidate.upper() in set(["A", "B1", "B2", "C", "D", "E", "F"]):
                return candidate.upper()

    lines = [line.strip() for line in text.splitlines() if line.strip()]

    for line in reversed(lines):
        tokens = re.split(r"[\t, ]+", line)

        for token in reversed(tokens):
            token = token.strip()

            if token in VALID_GROUPS:
                return token

            if token.upper() in set(["A", "B1", "B2", "C", "D", "E", "F"]):
                return token.upper()

    return "PARSE_FAILED"


def load_metadata(metadata_path):
    if not metadata_path or not os.path.exists(metadata_path):
        print("WARNING: metadata file not provided or not found. Clean ID mapping skipped.")
        return pd.DataFrame()

    meta = pd.read_csv(metadata_path, sep="\t", dtype=str)
    meta.columns = [col.strip() for col in meta.columns]

    if "full_id" not in meta.columns or "id" not in meta.columns:
        print(
            "WARNING: metadata file does not contain both 'full_id' and 'id'. "
            "Clean ID mapping skipped."
        )
        return pd.DataFrame()

    return meta


def main():
    args = parse_args()

    variant_dir = args.variant_dir

    stop_categories = [
        category.strip()
        for category in args.stop_categories.split(",")
        if category.strip()
    ]

    meta = load_metadata(args.metadata)

    rows = []

    for stop_category in stop_categories:
        category_dir = os.path.join(variant_dir, stop_category)

        if not os.path.isdir(category_dir):
            print("Skipping missing category: {}".format(stop_category))
            continue

        group_dirs = sorted(glob.glob(os.path.join(category_dir, "*")))

        for group_dir in group_dirs:
            if not os.path.isdir(group_dir):
                continue

            group_id = os.path.basename(group_dir)
            raw_dir = os.path.join(group_dir, "ezclermont", "raw")

            if not os.path.isdir(raw_dir):
                print("Skipping {}/{}: no ezclermont/raw directory".format(stop_category, group_id))
                continue

            raw_files = sorted(glob.glob(os.path.join(raw_dir, "*.ezclermont.out")))

            if len(raw_files) == 0:
                print("Skipping {}/{}: no EzClermont raw output files".format(stop_category, group_id))
                continue

            for raw_file in raw_files:
                full_id = os.path.basename(raw_file).replace(".ezclermont.out", "")

                with open(raw_file, "r") as handle:
                    raw_text = handle.read()

                phylogroup = parse_phylogroup(raw_text)

                clean_id = full_id

                if not meta.empty:
                    hit = meta.loc[meta["full_id"] == full_id, "id"]

                    if len(hit) > 0:
                        clean_id = hit.iloc[0]

                rows.append(
                    {
                        "stop_category": stop_category,
                        "group_id": group_id,
                        "clean_id": clean_id,
                        "full_id": full_id,
                        "phylogroup": phylogroup,
                        "raw_output_file": raw_file,
                    }
                )

    by_isolate = pd.DataFrame(rows)

    out_iso_dir = os.path.dirname(args.out_isolate)
    if out_iso_dir:
        os.makedirs(out_iso_dir, exist_ok=True)

    by_isolate.to_csv(args.out_isolate, sep="\t", index=False)

    summary_rows = []

    if not by_isolate.empty:
        for key, sub in by_isolate.groupby(["stop_category", "group_id"]):
            stop_category, group_id = key
            counts = Counter(sub["phylogroup"])
            n_isolates = len(sub)

            major_phylogroup, major_n = counts.most_common(1)[0]

            composition = "; ".join(
                "{}:{}".format(phylogroup, count)
                for phylogroup, count in counts.most_common()
            )

            summary_rows.append(
                {
                    "level": "group",
                    "stop_category": stop_category,
                    "group_id": group_id,
                    "n_isolates": n_isolates,
                    "major_phylogroup": major_phylogroup,
                    "major_phylogroup_n": major_n,
                    "major_phylogroup_pct": round(100 * major_n / float(n_isolates), 1),
                    "phylogroup_composition": composition,
                }
            )

        for stop_category, sub in by_isolate.groupby("stop_category"):
            counts = Counter(sub["phylogroup"])
            n_isolates = len(sub)

            major_phylogroup, major_n = counts.most_common(1)[0]

            composition = "; ".join(
                "{}:{}".format(phylogroup, count)
                for phylogroup, count in counts.most_common()
            )

            summary_rows.append(
                {
                    "level": "category",
                    "stop_category": stop_category,
                    "group_id": "ALL_GROUPS_IN_CATEGORY",
                    "n_isolates": n_isolates,
                    "major_phylogroup": major_phylogroup,
                    "major_phylogroup_n": major_n,
                    "major_phylogroup_pct": round(100 * major_n / float(n_isolates), 1),
                    "phylogroup_composition": composition,
                }
            )

        counts = Counter(by_isolate["phylogroup"])
        n_isolates = len(by_isolate)
        major_phylogroup, major_n = counts.most_common(1)[0]

        composition = "; ".join(
            "{}:{}".format(phylogroup, count)
            for phylogroup, count in counts.most_common()
        )

        summary_rows.append(
            {
                "level": "overall",
                "stop_category": "ALL_STOP_CATEGORIES",
                "group_id": "ALL_GROUPS",
                "n_isolates": n_isolates,
                "major_phylogroup": major_phylogroup,
                "major_phylogroup_n": major_n,
                "major_phylogroup_pct": round(100 * major_n / float(n_isolates), 1),
                "phylogroup_composition": composition,
            }
        )

    summary = pd.DataFrame(summary_rows)

    out_sum_dir = os.path.dirname(args.out_summary)
    if out_sum_dir:
        os.makedirs(out_sum_dir, exist_ok=True)

    summary.to_csv(args.out_summary, sep="\t", index=False)

    print("Wrote isolate-level file: {}".format(args.out_isolate))
    print("Wrote summary file:       {}".format(args.out_summary))

    if not summary.empty:
        print("")
        print(summary.to_string(index=False))

    if not by_isolate.empty:
        failed = by_isolate[by_isolate["phylogroup"].isin(["PARSE_FAILED", "NA"])]

        if len(failed) > 0:
            failed_out = os.path.join(
                os.path.dirname(args.out_isolate),
                "phylogroup_parse_failed.tsv",
            )

            failed.to_csv(failed_out, sep="\t", index=False)

            print("")
            print(
                "WARNING: {} isolates had NA/PARSE_FAILED phylogroup calls.".format(
                    len(failed)
                )
            )
            print("Inspect: {}".format(failed_out))


if __name__ == "__main__":
    main()