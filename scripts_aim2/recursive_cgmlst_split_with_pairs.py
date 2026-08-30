#!/usr/bin/env python3
# recursive_cgmlst_split_with_pairs.py
#
# Run chewBBACA AlleleCall once, then recursively:
#   - subset master results_alleles.tsv by group IDs
#   - run ExtractCgMLST
#   - count subgroup-specific cgMLST loci
#   - optionally check metadata for index/recurrent pair support
#   - split unresolved groups into k=2 with average-linkage clustering
#
# Requires: pandas, numpy, scipy, chewBBACA.py available in PATH.
#
# Metadata assumptions are flexible:
#   --metadata-file: TSV/CSV with isolate IDs and pair/index/recurrent info
#   --metadata-id-col: column matching IDs in results_alleles.tsv / cluster file
#   --pair-id-col: patient/pair/record identifier column
#   --index-col: column indicating index vs recurrent
#   --index-value: value meaning index isolate, default 1
#   --recurrent-value: value meaning recurrent isolate, default 0
#
# Pair count modes:
#   subject: count pair IDs with >=1 index and >=1 recurrent in the group
#   pairwise: count all possible index x recurrent isolate combinations within pair ID

import argparse
import csv
import re
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

MISSING_CLASSES = {
    "", "NA", "N/A", "NaN", "nan", "-", "0",
    "INF-", "LNF", "NIPH", "NIPHEM",
    "PLOT3", "PLOT5", "LOTSC", "ALM", "ASM", "PAMA"
}


def run_cmd(cmd, log_path=None, dry_run=False):
    cmd_str = " ".join(str(x) for x in cmd)
    print(f"[CMD] {cmd_str}", flush=True)
    if dry_run:
        return

    if log_path is None:
        subprocess.run(cmd, check=True)
    else:
        with open(log_path, "w") as log:
            log.write(f"[CMD] {cmd_str}\n\n")
            log.flush()
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)


def find_results_alleles(outdir):
    hits = list(Path(outdir).rglob("results_alleles.tsv"))
    if not hits:
        raise FileNotFoundError(f"No results_alleles.tsv found under {outdir}")
    hits.sort(key=lambda p: p.stat().st_mtime, reverse=True)
    return hits[0]


def threshold_label(threshold):
    return str(int(round(float(threshold) * 100)))


def find_cgmlst_outputs(outdir, threshold):
    outdir = Path(outdir)
    label = threshold_label(threshold)

    schema = outdir / f"cgMLSTschema{label}.txt"
    matrix = outdir / f"cgMLST{label}.tsv"

    if not schema.exists():
        hits = list(outdir.rglob(f"cgMLSTschema*{label}*.txt"))
        schema = hits[0] if hits else None

    if not matrix.exists():
        hits = [
            p for p in outdir.rglob(f"cgMLST*{label}*.tsv")
            if "schema" not in p.name.lower()
        ]
        matrix = hits[0] if hits else None

    if schema is None or matrix is None or not schema.exists() or not matrix.exists():
        raise FileNotFoundError(
            f"Could not find cgMLST outputs for threshold={threshold} under {outdir}"
        )

    return schema, matrix


def count_nonempty_lines(path):
    with open(path) as f:
        return sum(1 for line in f if line.strip())


def read_ids_from_master(master_alleles):
    df = pd.read_csv(master_alleles, sep="\t", dtype=str, usecols=[0])
    return df.iloc[:, 0].astype(str).tolist()


def read_initial_groups(initial_clusters, id_col, cluster_col):
    df = pd.read_csv(initial_clusters, sep="\t", dtype=str)
    if id_col not in df.columns:
        raise ValueError(f"id column '{id_col}' not found in {initial_clusters}")
    if cluster_col not in df.columns:
        raise ValueError(f"cluster column '{cluster_col}' not found in {initial_clusters}")

    groups = {}
    for cl, sub in df.groupby(cluster_col, sort=False):
        groups[f"C{cl}"] = sub[id_col].astype(str).tolist()
    return groups


def subset_results_alleles(master_alleles, ids, output_tsv):
    ids_set = set(ids)
    found = 0

    with open(master_alleles, newline="") as inp, open(output_tsv, "w", newline="") as out:
        reader = csv.reader(inp, delimiter="\t")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")

        header = next(reader)
        writer.writerow(header)

        for row in reader:
            if row and row[0] in ids_set:
                writer.writerow(row)
                found += 1

    missing = len(ids_set) - found
    if missing:
        print(
            f"[WARN] {output_tsv}: expected {len(ids_set)} ids, found {found}, missing {missing}",
            flush=True,
        )

    return found


def clean_allele_value(x):
    if pd.isna(x):
        return -1
    x = str(x).strip()
    if x in MISSING_CLASSES:
        return -1
    if x.startswith("INF-"):
        x = x.replace("INF-", "", 1)
    if re.fullmatch(r"\d+", x):
        return int(x)
    return -1


def allele_distance_matrix(cgmlst_tsv):
    df = pd.read_csv(cgmlst_tsv, sep="\t", dtype=str)
    id_col = df.columns[0]
    ids = df[id_col].astype(str).tolist()
    allele_df = df.drop(columns=[id_col])

    n = len(ids)
    if n < 2:
        return ids, np.zeros((n, n), dtype=np.int32)

    arr = allele_df.map(clean_allele_value).to_numpy(dtype=np.int32)
    dist = np.zeros((n, n), dtype=np.int32)

    for i in range(n):
        xi = arr[i]
        valid_i = xi != -1
        for j in range(i + 1, n):
            xj = arr[j]
            valid = valid_i & (xj != -1)
            d = int(np.count_nonzero(xi[valid] != xj[valid]))
            dist[i, j] = d
            dist[j, i] = d

    return ids, dist


def split_k2_average_linkage(ids, dist):
    if len(ids) < 2:
        return {1: ids}

    try:
        from scipy.cluster.hierarchy import linkage, fcluster
        from scipy.spatial.distance import squareform
    except ImportError as e:
        raise ImportError("scipy is required. Install with: conda install scipy") from e

    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")
    labels = fcluster(Z, t=2, criterion="maxclust")

    groups = defaultdict(list)
    for sample_id, lab in zip(ids, labels):
        groups[int(lab)].append(sample_id)

    sorted_groups = sorted(groups.values(), key=lambda x: len(x), reverse=True)
    return {i + 1: g for i, g in enumerate(sorted_groups)}


def write_id_list(ids, path):
    with open(path, "w") as f:
        for x in ids:
            f.write(f"{x}\n")


def read_metadata(metadata_file, sep, metadata_id_col, pair_id_col, index_col):
    metadata_file = Path(metadata_file)
    if sep == "auto":
        if metadata_file.suffix.lower() == ".csv":
            sep = ","
        else:
            sep = "\t"

    meta = pd.read_csv(metadata_file, sep=sep, dtype=str)
    required = [metadata_id_col, pair_id_col, index_col]
    missing = [c for c in required if c not in meta.columns]
    if missing:
        raise ValueError(f"Metadata file missing required columns: {missing}")

    meta[metadata_id_col] = meta[metadata_id_col].astype(str)
    meta[pair_id_col] = meta[pair_id_col].astype(str)
    meta[index_col] = meta[index_col].astype(str)

    return meta


def count_index_recurrent_support(
    ids,
    meta,
    metadata_id_col,
    pair_id_col,
    index_col,
    index_value,
    recurrent_value,
    pair_count_mode,
):
    if meta is None:
        return {
            "metadata_n": 0,
            "metadata_missing": len(ids),
            "index_n": 0,
            "recurrent_n": 0,
            "pair_count": -1,
            "pair_ids": "",
        }

    ids_set = set(str(x) for x in ids)
    sub = meta[meta[metadata_id_col].isin(ids_set)].copy()

    metadata_n = len(sub)
    metadata_missing = len(ids_set) - len(set(sub[metadata_id_col].astype(str)))

    index_mask = sub[index_col].astype(str) == str(index_value)
    recurrent_mask = sub[index_col].astype(str) == str(recurrent_value)

    index_n = int(index_mask.sum())
    recurrent_n = int(recurrent_mask.sum())

    pair_count = 0
    pair_ids = []

    for pair_id, g in sub.groupby(pair_id_col):
        n_index = int((g[index_col].astype(str) == str(index_value)).sum())
        n_recurrent = int((g[index_col].astype(str) == str(recurrent_value)).sum())

        if n_index > 0 and n_recurrent > 0:
            pair_ids.append(str(pair_id))
            if pair_count_mode == "pairwise":
                pair_count += n_index * n_recurrent
            else:
                pair_count += 1

    return {
        "metadata_n": metadata_n,
        "metadata_missing": metadata_missing,
        "index_n": index_n,
        "recurrent_n": recurrent_n,
        "pair_count": int(pair_count),
        "pair_ids": ",".join(pair_ids),
    }


def classify_terminal_status(
    n,
    loci,
    pair_count,
    metadata_used,
    primary_min_taxa,
    primary_min_pairs,
    exploratory_min_taxa,
    exploratory_min_pairs,
    stop_loci,
):
    if loci < stop_loci:
        return None

    if not metadata_used:
        return "STOP_LOCI"

    if n >= primary_min_taxa and pair_count >= primary_min_pairs:
        return "STOP_PRIMARY"

    if n >= exploratory_min_taxa and pair_count >= exploratory_min_pairs:
        return "STOP_EXPLORATORY"

    return "STOP_PAIR_POOR"


def process_group(
    group_id,
    ids,
    master_alleles,
    out_root,
    threshold,
    min_taxa,
    min_recurse_taxa,
    stop_loci,
    max_depth,
    depth,
    chewbbaca_bin,
    dry_run,
    summary_rows,
    meta,
    metadata_id_col,
    pair_id_col,
    index_col,
    index_value,
    recurrent_value,
    pair_count_mode,
    primary_min_taxa,
    primary_min_pairs,
    exploratory_min_taxa,
    exploratory_min_pairs,
):
    safe_group_id = group_id.replace("/", "_")
    group_dir = out_root / safe_group_id
    group_dir.mkdir(parents=True, exist_ok=True)

    id_list = group_dir / "ids.txt"
    subset_tsv = group_dir / "results_alleles_subset.tsv"
    extract_dir = group_dir / "cgmlst_out"
    extract_log = group_dir / "extract_cgmlst.log"
    decision_file = group_dir / "decision.txt"
    pair_ids_file = group_dir / "index_recurrent_pair_ids.txt"

    n = len(ids)
    write_id_list(ids, id_list)

    pair_stats = count_index_recurrent_support(
        ids=ids,
        meta=meta,
        metadata_id_col=metadata_id_col,
        pair_id_col=pair_id_col,
        index_col=index_col,
        index_value=index_value,
        recurrent_value=recurrent_value,
        pair_count_mode=pair_count_mode,
    )

    if pair_stats["pair_ids"]:
        with open(pair_ids_file, "w") as f:
            for p in pair_stats["pair_ids"].split(","):
                f.write(f"{p}\n")

    if n == 0:
        summary_rows.append([
            group_id, depth, 0, 0, "STOP_EMPTY", "",
            pair_stats["metadata_n"], pair_stats["metadata_missing"],
            pair_stats["index_n"], pair_stats["recurrent_n"], pair_stats["pair_count"]
        ])
        decision_file.write_text("STOP_EMPTY\n")
        return

    found = subset_results_alleles(master_alleles, ids, subset_tsv)
    if found == 0:
        summary_rows.append([
            group_id, depth, n, 0, "STOP_NO_IDS_FOUND", "",
            pair_stats["metadata_n"], pair_stats["metadata_missing"],
            pair_stats["index_n"], pair_stats["recurrent_n"], pair_stats["pair_count"]
        ])
        decision_file.write_text("STOP_NO_IDS_FOUND\n")
        return

    extract_dir.mkdir(exist_ok=True)

    run_cmd(
        [
            chewbbaca_bin, "ExtractCgMLST",
            "-i", str(subset_tsv),
            "-o", str(extract_dir),
            "--t", str(threshold),
        ],
        log_path=extract_log,
        dry_run=dry_run,
    )

    if dry_run:
        summary_rows.append([
            group_id, depth, n, -1, "DRY_RUN", "",
            pair_stats["metadata_n"], pair_stats["metadata_missing"],
            pair_stats["index_n"], pair_stats["recurrent_n"], pair_stats["pair_count"]
        ])
        decision_file.write_text("DRY_RUN\n")
        return

    schema_file, cgmlst_tsv = find_cgmlst_outputs(extract_dir, threshold)
    loci = count_nonempty_lines(schema_file)
    metadata_used = meta is not None
    pair_count = pair_stats["pair_count"]

    terminal_status = classify_terminal_status(
        n=n,
        loci=loci,
        pair_count=pair_count,
        metadata_used=metadata_used,
        primary_min_taxa=primary_min_taxa,
        primary_min_pairs=primary_min_pairs,
        exploratory_min_taxa=exploratory_min_taxa,
        exploratory_min_pairs=exploratory_min_pairs,
        stop_loci=stop_loci,
    )

    if n < min_taxa:
        decision = "STOP_SMALL"
    elif metadata_used and pair_count < exploratory_min_pairs:
        # Total informative pair support is already too low; children cannot exceed the parent total.
        decision = "STOP_PAIR_POOR"
    elif terminal_status is not None:
        decision = terminal_status
    elif depth >= max_depth:
        decision = "STOP_MAX_DEPTH"
    elif n < min_recurse_taxa:
        decision = "STOP_TERMINAL_SIZE"
    else:
        decision = "SPLIT_K2"

    summary_rows.append([
        group_id, depth, n, loci, decision, "",
        pair_stats["metadata_n"], pair_stats["metadata_missing"],
        pair_stats["index_n"], pair_stats["recurrent_n"], pair_count
    ])

    with open(decision_file, "w") as f:
        f.write(f"group_id\t{group_id}\n")
        f.write(f"depth\t{depth}\n")
        f.write(f"n_taxa\t{n}\n")
        f.write(f"threshold\t{threshold}\n")
        f.write(f"cgmlst_loci\t{loci}\n")
        f.write(f"decision\t{decision}\n")
        f.write(f"metadata_n\t{pair_stats['metadata_n']}\n")
        f.write(f"metadata_missing\t{pair_stats['metadata_missing']}\n")
        f.write(f"index_n\t{pair_stats['index_n']}\n")
        f.write(f"recurrent_n\t{pair_stats['recurrent_n']}\n")
        f.write(f"pair_count\t{pair_count}\n")
        f.write(f"pair_count_mode\t{pair_count_mode}\n")
        f.write(f"schema_file\t{schema_file}\n")
        f.write(f"cgmlst_tsv\t{cgmlst_tsv}\n")

    print(
        f"[GROUP] {group_id}: n={n}, loci={loci}, pairs={pair_count}, decision={decision}",
        flush=True,
    )

    if decision != "SPLIT_K2":
        return

    split_ids, dist = allele_distance_matrix(cgmlst_tsv)
    children = split_k2_average_linkage(split_ids, dist)

    child_sizes = ",".join(f"{label}:{len(child_ids)}" for label, child_ids in children.items())
    summary_rows[-1][5] = child_sizes

    with open(group_dir / "children.tsv", "w") as f:
        f.write("child\tid\n")
        for label, child_ids in children.items():
            for x in child_ids:
                f.write(f"{group_id}.{label}\t{x}\n")

    for label, child_ids in children.items():
        process_group(
            group_id=f"{group_id}.{label}",
            ids=child_ids,
            master_alleles=master_alleles,
            out_root=out_root,
            threshold=threshold,
            min_taxa=min_taxa,
            min_recurse_taxa=min_recurse_taxa,
            stop_loci=stop_loci,
            max_depth=max_depth,
            depth=depth + 1,
            chewbbaca_bin=chewbbaca_bin,
            dry_run=dry_run,
            summary_rows=summary_rows,
            meta=meta,
            metadata_id_col=metadata_id_col,
            pair_id_col=pair_id_col,
            index_col=index_col,
            index_value=index_value,
            recurrent_value=recurrent_value,
            pair_count_mode=pair_count_mode,
            primary_min_taxa=primary_min_taxa,
            primary_min_pairs=primary_min_pairs,
            exploratory_min_taxa=exploratory_min_taxa,
            exploratory_min_pairs=exploratory_min_pairs,
        )


def main():
    parser = argparse.ArgumentParser(
        description="Run AlleleCall once and recursively ExtractCgMLST/subcluster groups with optional index-recurrent pair checks."
    )

    parser.add_argument("--fasta-dir", help="Input FASTA directory for AlleleCall.")
    parser.add_argument("--schema-dir", help="chewBBACA schema directory.")
    parser.add_argument("--ptf", help="Prodigal training file.")
    parser.add_argument("--workdir", required=True, help="Output working directory.")
    parser.add_argument("--cpu", type=int, default=16)
    parser.add_argument("--pm", default="single")
    parser.add_argument("--chewbbaca-bin", default="chewBBACA.py")

    parser.add_argument(
        "--master-results-alleles",
        default=None,
        help="Existing full results_alleles.tsv. If provided, skips AlleleCall.",
    )

    parser.add_argument("--initial-clusters", default=None, help="Optional TSV with id and cluster columns.")
    parser.add_argument("--id-col", default="id")
    parser.add_argument("--cluster-col", default="cluster")

    parser.add_argument("--threshold", type=float, default=0.99)
    parser.add_argument("--min-taxa", type=int, default=20)
    parser.add_argument("--min-recurse-taxa", type=int, default=50)
    parser.add_argument("--stop-loci", type=int, default=3000)
    parser.add_argument("--max-depth", type=int, default=4)

    parser.add_argument("--metadata-file", default=None, help="Optional metadata TSV/CSV for index-recurrent pair counts.")
    parser.add_argument("--metadata-sep", default="auto", help="Metadata separator: auto, tab, comma, or literal char.")
    parser.add_argument("--metadata-id-col", default="id", help="Metadata isolate ID column.")
    parser.add_argument("--pair-id-col", default="record_id", help="Metadata patient/pair/record ID column.")
    parser.add_argument("--index-col", default="first_serial", help="Metadata index/recurrent indicator column.")
    parser.add_argument("--index-value", default="1", help="Value in --index-col meaning index isolate.")
    parser.add_argument("--recurrent-value", default="0", help="Value in --index-col meaning recurrent isolate.")
    parser.add_argument("--pair-count-mode", choices=["subject", "pairwise"], default="subject")

    parser.add_argument("--primary-min-taxa", type=int, default=40)
    parser.add_argument("--primary-min-pairs", type=int, default=10)
    parser.add_argument("--exploratory-min-taxa", type=int, default=20)
    parser.add_argument("--exploratory-min-pairs", type=int, default=5)

    parser.add_argument("--dry-run", action="store_true")

    args = parser.parse_args()

    metadata_sep = args.metadata_sep
    if metadata_sep == "tab":
        metadata_sep = "\t"
    elif metadata_sep == "comma":
        metadata_sep = ","

    meta = None
    if args.metadata_file:
        meta = read_metadata(
            metadata_file=args.metadata_file,
            sep=metadata_sep,
            metadata_id_col=args.metadata_id_col,
            pair_id_col=args.pair_id_col,
            index_col=args.index_col,
        )
        print(f"[INFO] Loaded metadata: {args.metadata_file}, rows={len(meta)}", flush=True)

    workdir = Path(args.workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)

    allelecall_dir = workdir / "allelecall"
    recursive_dir = workdir / "recursive_groups"
    recursive_dir.mkdir(exist_ok=True)

    if args.master_results_alleles:
        master_alleles = Path(args.master_results_alleles).resolve()
        if not master_alleles.exists():
            raise FileNotFoundError(master_alleles)
        print(f"[INFO] Using existing master results_alleles.tsv: {master_alleles}", flush=True)
    else:
        if not args.fasta_dir or not args.schema_dir or not args.ptf:
            raise ValueError(
                "If --master-results-alleles is not provided, "
                "--fasta-dir, --schema-dir, and --ptf are required."
            )

        allelecall_dir.mkdir(exist_ok=True)
        allele_log = workdir / "allelecall.log"

        run_cmd(
            [
                args.chewbbaca_bin, "AlleleCall",
                "-i", str(Path(args.fasta_dir).resolve()),
                "-g", str(Path(args.schema_dir).resolve()),
                "-o", str(allelecall_dir),
                "--cpu", str(args.cpu),
                "--pm", args.pm,
                "--ptf", str(Path(args.ptf).resolve()),
                "--no-inferred",
            ],
            log_path=allele_log,
            dry_run=args.dry_run,
        )

        if args.dry_run:
            print("[DRY_RUN] Stopping after planned AlleleCall.", flush=True)
            return

        master_alleles = find_results_alleles(allelecall_dir)
        print(f"[INFO] Found master results_alleles.tsv: {master_alleles}", flush=True)

    if args.initial_clusters:
        groups = read_initial_groups(args.initial_clusters, args.id_col, args.cluster_col)
        print(f"[INFO] Starting from {len(groups)} initial clusters in {args.initial_clusters}", flush=True)
    else:
        all_ids = read_ids_from_master(master_alleles)
        groups = {"ALL": all_ids}
        print(f"[INFO] Starting from all isolates: n={len(all_ids)}", flush=True)

    summary_rows = []
    for group_id, ids in groups.items():
        process_group(
            group_id=group_id,
            ids=ids,
            master_alleles=master_alleles,
            out_root=recursive_dir,
            threshold=args.threshold,
            min_taxa=args.min_taxa,
            min_recurse_taxa=args.min_recurse_taxa,
            stop_loci=args.stop_loci,
            max_depth=args.max_depth,
            depth=0,
            chewbbaca_bin=args.chewbbaca_bin,
            dry_run=args.dry_run,
            summary_rows=summary_rows,
            meta=meta,
            metadata_id_col=args.metadata_id_col,
            pair_id_col=args.pair_id_col,
            index_col=args.index_col,
            index_value=args.index_value,
            recurrent_value=args.recurrent_value,
            pair_count_mode=args.pair_count_mode,
            primary_min_taxa=args.primary_min_taxa,
            primary_min_pairs=args.primary_min_pairs,
            exploratory_min_taxa=args.exploratory_min_taxa,
            exploratory_min_pairs=args.exploratory_min_pairs,
        )

    summary_path = workdir / "recursive_cgmlst_summary.tsv"
    with open(summary_path, "w") as f:
        f.write(
            "group_id\tdepth\tn_taxa\tcgmlst_loci\tdecision\tchild_sizes\t"
            "metadata_n\tmetadata_missing\tindex_n\trecurrent_n\tpair_count\n"
        )
        for row in summary_rows:
            f.write("\t".join(map(str, row)) + "\n")

    print(f"[DONE] Summary written to: {summary_path}", flush=True)


if __name__ == "__main__":
    main()
