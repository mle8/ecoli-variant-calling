#!/usr/bin/env python3

import argparse
from pathlib import Path
import pandas as pd


def fasta_stats(fasta_path):
    lengths = []
    current_len = 0
    seen_seq = False

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if seen_seq:
                    lengths.append(current_len)
                current_len = 0
                seen_seq = True
            else:
                current_len += len(line)

        if seen_seq:
            lengths.append(current_len)

    if not lengths:
        return {
            "n_contigs": pd.NA,
            "total_length": pd.NA,
            "largest_contig_length": pd.NA,
            "n50": pd.NA,
        }

    lengths = sorted(lengths, reverse=True)
    total = sum(lengths)

    running = 0
    n50 = 0
    for length in lengths:
        running += length
        if running >= total / 2:
            n50 = length
            break

    return {
        "n_contigs": len(lengths),
        "total_length": total,
        "largest_contig_length": max(lengths),
        "n50": n50,
    }


def find_fasta_for_full_id(fasta_dir, full_id):
    fasta_dir = Path(fasta_dir)

    for ext in ["fasta", "fa", "fna", "fas"]:
        candidate = fasta_dir / f"{full_id}.{ext}"
        if candidate.exists():
            return candidate

    return None


def main():
    parser = argparse.ArgumentParser(
        description="Append FASTA assembly stats to metadata.tsv using full_id column."
    )
    parser.add_argument("--metadata", required=True, help="metadata.tsv")
    parser.add_argument("--fasta-dir", required=True, help="Directory containing FASTA files")
    parser.add_argument("--out", required=True, help="Output metadata TSV with FASTA stats appended")
    parser.add_argument("--full-id-col", default="full_id", help="Column in metadata matching FASTA basename")
    args = parser.parse_args()

    meta = pd.read_csv(args.metadata, sep="\t", dtype=str)

    if args.full_id_col not in meta.columns:
        raise ValueError(f"Column '{args.full_id_col}' not found in metadata")

    rows = []

    for _, row in meta.iterrows():
        full_id = row[args.full_id_col]

        if pd.isna(full_id) or str(full_id).strip() in {"", "NA", "nan"}:
            stats = {
                "fasta_path": pd.NA,
                "fasta_found": "no",
                "n_contigs": pd.NA,
                "total_length": pd.NA,
                "largest_contig_length": pd.NA,
                "n50": pd.NA,
            }
        else:
            full_id = str(full_id).strip()
            fasta = find_fasta_for_full_id(args.fasta_dir, full_id)

            if fasta is None:
                stats = {
                    "fasta_path": pd.NA,
                    "fasta_found": "no",
                    "n_contigs": pd.NA,
                    "total_length": pd.NA,
                    "largest_contig_length": pd.NA,
                    "n50": pd.NA,
                }
            else:
                parsed = fasta_stats(fasta)
                stats = {
                    "fasta_path": str(fasta),
                    "fasta_found": "yes",
                    **parsed,
                }

        rows.append(stats)

    stats_df = pd.DataFrame(rows)

    # Drop old stats columns if rerunning, to avoid duplicates.
    cols_to_replace = [
        "fasta_path",
        "fasta_found",
        "n_contigs",
        "total_length",
        "largest_contig_length",
        "n50",
    ]

    meta = meta.drop(columns=[c for c in cols_to_replace if c in meta.columns], errors="ignore")

    out = pd.concat([meta, stats_df], axis=1)
    out.to_csv(args.out, sep="\t", index=False)

    print(f"Wrote: {args.out}")
    print(f"Rows: {len(out)}")
    print(f"FASTAs found: {(out['fasta_found'] == 'yes').sum()}")
    print(f"FASTAs missing: {(out['fasta_found'] == 'no').sum()}")


if __name__ == "__main__":
    main()