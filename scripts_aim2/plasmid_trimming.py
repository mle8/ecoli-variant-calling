#!/usr/bin/env python3

import argparse
import os
import glob
import shutil


def read_fasta(path):
    records = []
    name = None
    seq_chunks = []

    with open(path, "r") as handle:
        for line in handle:
            line = line.rstrip("\n")

            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq_chunks)))

                name = line[1:].strip()
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())

        if name is not None:
            records.append((name, "".join(seq_chunks)))

    return records


def write_fasta(path, name, seq, line_width=80):
    with open(path, "w") as handle:
        handle.write(">{}\n".format(name))

        for i in range(0, len(seq), line_width):
            handle.write(seq[i:i + line_width] + "\n")


def main():
    parser = argparse.ArgumentParser(
        description="Trim selected group references to the largest contig/chromosome."
    )

    parser.add_argument(
        "--variant-dir",
        required=True,
        help="Path to variant_calling directory."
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
        help="Comma-separated stop categories to scan."
    )

    parser.add_argument(
        "--ref-name",
        default="ref.fasta",
        help="Reference filename inside each group ref directory. Default: ref.fasta"
    )

    parser.add_argument(
        "--backup-name",
        default="ref.full_assembly.fasta",
        help="Backup filename for original full reference."
    )

    parser.add_argument(
        "--min-largest-contig",
        type=int,
        default=4000000,
        help="Warn if largest contig is smaller than this. Default: 4000000"
    )

    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Report what would be done, but do not modify files."
    )

    args = parser.parse_args()

    stop_categories = [
        x.strip()
        for x in args.stop_categories.split(",")
        if x.strip()
    ]

    summary_rows = []

    for stop_category in stop_categories:
        category_dir = os.path.join(args.variant_dir, stop_category)

        if not os.path.isdir(category_dir):
            print("Skipping missing category: {}".format(stop_category))
            continue

        for group_dir in sorted(glob.glob(os.path.join(category_dir, "*"))):
            if not os.path.isdir(group_dir):
                continue

            group_id = os.path.basename(group_dir)
            ref_dir = os.path.join(group_dir, "ref")
            ref_path = os.path.join(ref_dir, args.ref_name)
            backup_path = os.path.join(ref_dir, args.backup_name)

            if not os.path.exists(ref_path):
                print("Skipping {}/{}: no {}".format(stop_category, group_id, ref_path))
                continue

            records = read_fasta(ref_path)

            if len(records) == 0:
                print("ERROR {}/{}: empty FASTA {}".format(stop_category, group_id, ref_path))
                continue

            records_sorted = sorted(records, key=lambda x: len(x[1]), reverse=True)
            largest_name, largest_seq = records_sorted[0]

            n_contigs = len(records)
            total_len = sum(len(seq) for _, seq in records)
            largest_len = len(largest_seq)
            second_len = len(records_sorted[1][1]) if len(records_sorted) > 1 else 0

            status = "OK"

            if largest_len < args.min_largest_contig:
                status = "WARN_LARGEST_CONTIG_SMALL"

            if n_contigs == 1:
                status = "ALREADY_SINGLE_CONTIG"

            print(
                "{}\t{}\tn_contigs={}\ttotal_len={}\tlargest_len={}\tsecond_len={}\tstatus={}".format(
                    stop_category,
                    group_id,
                    n_contigs,
                    total_len,
                    largest_len,
                    second_len,
                    status,
                )
            )

            summary_rows.append({
                "stop_category": stop_category,
                "group_id": group_id,
                "ref_path": ref_path,
                "backup_path": backup_path,
                "n_contigs_original": n_contigs,
                "total_length_original": total_len,
                "largest_contig_name": largest_name,
                "largest_contig_length": largest_len,
                "second_largest_contig_length": second_len,
                "status": status,
            })

            if args.dry_run:
                continue

            if n_contigs > 1:
                if not os.path.exists(backup_path):
                    shutil.copy2(ref_path, backup_path)
                else:
                    print("Backup already exists, not overwriting: {}".format(backup_path))

                write_fasta(ref_path, largest_name, largest_seq)

    out_summary = os.path.join(args.variant_dir, "reference_chromosome_trim_summary.tsv")

    with open(out_summary, "w") as out:
        headers = [
            "stop_category",
            "group_id",
            "ref_path",
            "backup_path",
            "n_contigs_original",
            "total_length_original",
            "largest_contig_name",
            "largest_contig_length",
            "second_largest_contig_length",
            "status",
        ]

        out.write("\t".join(headers) + "\n")

        for row in summary_rows:
            out.write("\t".join(str(row[h]) for h in headers) + "\n")

    print("")
    print("Wrote summary: {}".format(out_summary))

    if args.dry_run:
        print("Dry run only. No reference files were modified.")
    else:
        print("Done. Multi-contig references were backed up and replaced with largest-contig references.")


if __name__ == "__main__":
    main()