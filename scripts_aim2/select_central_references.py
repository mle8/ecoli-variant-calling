#!/usr/bin/env python3
"""
select_central_references.py

General-purpose per-group reference selection for bacterial cohort variant calling.

Expected input layout by default:

variant_calling/
├── STOP_PRIMARY/
│   └── GROUP_ID/
│       ├── fasta_files/
│       └── fastq_files/
├── STOP_EXPLORATORY/
│   └── GROUP_ID/
│       ├── fasta_files/
│       └── fastq_files/
├── STOP_TERMINAL_SIZE/
│   └── GROUP_ID/
│       ├── fasta_files/
│       └── fastq_files/
└── STOP_MAX_DEPTH/
    └── GROUP_ID/
        ├── fasta_files/
        └── fastq_files/

For each group:
  1. Count FASTA/FASTQ inputs and skip underpowered groups.
  2. Run Mash sketch/dist on FASTA assemblies.
  3. Compute Mash centrality per assembly:
       mean distance, median distance, max distance, mean ANI, min ANI.
  4. Merge optional metadata containing assembly quality fields.
  5. Rank references using Mash centrality + assembly-quality penalty.
  6. Select top qualified assembly, requiring quality rank B or above by default.
  7. Create group/ref/ and symlink/copy selected reference there.
  8. Write reference_selection_ready.flag if a reference was selected.

Requires:
  - Python: pandas, numpy
  - External tool: mash in PATH

Example:
  python select_central_references.py \
    --variant-dir /path/to/all_assemblies/variant_calling \
    --metadata /path/to/all_assemblies/metadata.tsv \
    --metadata-id-col full_id \
    --quality-rank-col assembly_quality_rank \
    --quality-score-col assembly_quality_score \
    --min-count 20 \
    --min-count-mode either \
    --threads 8
"""

import argparse
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd


FASTA_EXTS = (".fasta", ".fa", ".fna", ".fas")
FASTQ_EXTS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


def run_cmd(cmd, stdout_path=None, dry_run=False):
    cmd = [str(x) for x in cmd]
    print("[CMD]", " ".join(cmd), flush=True)

    if dry_run:
        return

    if stdout_path is None:
        subprocess.run(cmd, check=True)
    else:
        with open(stdout_path, "w") as out:
            subprocess.run(cmd, check=True, stdout=out)


def sample_name_from_fasta(path):
    name = Path(path).name
    for ext in FASTA_EXTS:
        if name.endswith(ext):
            return name[:-len(ext)]
    return Path(path).stem


def list_files_by_ext(directory, exts, recursive=False):
    directory = Path(directory)
    if not directory.exists():
        return []

    paths = []
    iterator = directory.rglob("*") if recursive else directory.glob("*")
    for p in iterator:
        # Include files and symlinks.
        if not (p.is_file() or p.is_symlink()):
            continue
        name = p.name
        if any(name.endswith(ext) for ext in exts):
            paths.append(p)
    return sorted(paths)


def fasta_stats(fasta_path):
    lengths = []
    current = 0
    seen = False

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if seen:
                    lengths.append(current)
                current = 0
                seen = True
            else:
                current += len(line)
        if seen:
            lengths.append(current)

    if not lengths:
        return {
            "n_contigs_calc": np.nan,
            "total_length_calc": np.nan,
            "largest_contig_length_calc": np.nan,
            "n50_calc": np.nan,
        }

    lengths = sorted(lengths, reverse=True)
    total = sum(lengths)
    half = total / 2
    csum = 0
    n50 = lengths[-1]

    for length in lengths:
        csum += length
        if csum >= half:
            n50 = length
            break

    return {
        "n_contigs_calc": len(lengths),
        "total_length_calc": total,
        "largest_contig_length_calc": max(lengths),
        "n50_calc": n50,
    }


def normalize_quality_rank(value):
    """
    Convert common quality-rank formats to numeric where lower is better.
    A or A_preferred_reference => 1
    B or B_good_reference => 2
    C => 3
    D => 4
    missing/unknown => 99
    numeric strings are returned as numbers.
    """
    if value is None or pd.isna(value):
        return 99

    s = str(value).strip()
    if s == "" or s.upper() == "NA" or s.lower() == "nan":
        return 99

    # Numeric score/rank
    try:
        return float(s)
    except ValueError:
        pass

    first = s.upper()[0]
    if first == "A":
        return 1
    if first == "B":
        return 2
    if first == "C":
        return 3
    if first == "D":
        return 4

    # Some possible strings
    lowered = s.lower()
    if "preferred" in lowered:
        return 1
    if "good" in lowered:
        return 2
    if "usable" in lowered or "cautious" in lowered:
        return 3
    if "avoid" in lowered:
        return 4

    return 99


def parse_bool_yn(value):
    if value is None or pd.isna(value):
        return False
    s = str(value).strip().lower()
    return s in {"y", "yes", "true", "t", "1", "circular", "circularized"}


def read_metadata(metadata_path, sep, metadata_id_col):
    if metadata_path is None:
        return None

    metadata_path = Path(metadata_path)

    if sep == "auto":
        sep = "," if metadata_path.suffix.lower() == ".csv" else "\t"
    elif sep == "tab":
        sep = "\t"
    elif sep == "comma":
        sep = ","

    meta = pd.read_csv(metadata_path, sep=sep, dtype=str)

    if metadata_id_col not in meta.columns:
        raise ValueError(f"Metadata ID column '{metadata_id_col}' not found in {metadata_path}")

    meta[metadata_id_col] = meta[metadata_id_col].astype(str).str.strip()
    meta = meta.drop_duplicates(subset=[metadata_id_col], keep="first")

    return meta


def group_should_skip(n_fasta, n_fastq, min_count, mode):
    if mode == "fasta":
        return n_fasta < min_count
    if mode == "fastq":
        return n_fastq < min_count
    if mode == "both":
        return n_fasta < min_count or n_fastq < min_count
    if mode == "either":
        return max(n_fasta, n_fastq) < min_count
    raise ValueError(f"Unknown min-count-mode: {mode}")


def mash_reference_ranking(group_dir, fasta_files, out_dir, threads, mash_k, mash_s, dry_run=False):
    out_dir.mkdir(parents=True, exist_ok=True)

    list_file = out_dir / "fastas.list"
    sketch_prefix = out_dir / "group"
    sketch_file = out_dir / "group.msh"
    dist_file = out_dir / "mash_dist.tsv"

    with open(list_file, "w") as f:
        for fa in fasta_files:
            f.write(str(Path(fa).resolve()) + "\n")

    run_cmd(
        [
            "mash", "sketch",
            "-p", threads,
            "-k", mash_k,
            "-s", mash_s,
            "-l", list_file,
            "-o", sketch_prefix,
        ],
        dry_run=dry_run,
    )

    run_cmd(
        ["mash", "dist", "-p", threads, sketch_file, sketch_file],
        stdout_path=dist_file,
        dry_run=dry_run,
    )

    if dry_run:
        return pd.DataFrame(), pd.DataFrame()

    rows = []
    with open(dist_file) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue

            q, r, dist, pval, hashes = parts[:5]
            q_sample = sample_name_from_fasta(q)
            r_sample = sample_name_from_fasta(r)
            dist = float(dist)

            rows.append(
                {
                    "query": q_sample,
                    "ref": r_sample,
                    "mash_dist": dist,
                    "approx_ani": 1.0 - dist,
                    "pval": pval,
                    "hashes": hashes,
                }
            )

    pairwise = pd.DataFrame(rows)
    pairwise.to_csv(out_dir / "pairwise_mash_ani.tsv", sep="\t", index=False)

    nonself = pairwise[pairwise["query"] != pairwise["ref"]].copy()

    central = (
        nonself.groupby("query")
        .agg(
            mean_mash_dist=("mash_dist", "mean"),
            median_mash_dist=("mash_dist", "median"),
            max_mash_dist=("mash_dist", "max"),
            mean_ani=("approx_ani", "mean"),
            median_ani=("approx_ani", "median"),
            min_ani=("approx_ani", "min"),
            n_compared=("ref", "count"),
        )
        .reset_index()
        .rename(columns={"query": "sample"})
    )

    return pairwise, central


def select_reference_for_group(
    group_dir,
    decision,
    meta,
    args,
):
    group_dir = Path(group_dir)
    group_id = group_dir.name
    fasta_dir = group_dir / args.fasta-subdir if False else None  # placeholder to avoid syntax issue


def process_group(group_dir, decision, meta, args):
    group_dir = Path(group_dir)
    group_id = group_dir.name

    fasta_dir = group_dir / args.fasta_subdir
    fastq_dir = group_dir / args.fastq_subdir
    ref_dir = group_dir / args.ref_subdir
    sel_dir = group_dir / args.selection_subdir

    fasta_files = list_files_by_ext(fasta_dir, FASTA_EXTS, recursive=False)
    fastq_files = list_files_by_ext(fastq_dir, FASTQ_EXTS, recursive=True)

    n_fasta = len(fasta_files)
    n_fastq = len(fastq_files)

    if group_should_skip(n_fasta, n_fastq, args.min_count, args.min_count_mode):
        return {
            "decision": decision,
            "group_id": group_id,
            "status": "SKIPPED_MIN_COUNT",
            "n_fasta": n_fasta,
            "n_fastq": n_fastq,
            "selected_sample": "",
            "selected_fasta": "",
            "selected_quality_rank": "",
            "selected_quality_rank_num": "",
            "selected_mean_ani": "",
            "selected_min_ani": "",
            "message": f"Below min-count {args.min_count} by mode {args.min_count_mode}",
        }

    if n_fasta < 2:
        return {
            "decision": decision,
            "group_id": group_id,
            "status": "SKIPPED_TOO_FEW_FASTA_FOR_MASH",
            "n_fasta": n_fasta,
            "n_fastq": n_fastq,
            "selected_sample": "",
            "selected_fasta": "",
            "selected_quality_rank": "",
            "selected_quality_rank_num": "",
            "selected_mean_ani": "",
            "selected_min_ani": "",
            "message": "Need at least 2 FASTAs for Mash centrality",
        }

    sel_dir.mkdir(parents=True, exist_ok=True)

    pairwise, central = mash_reference_ranking(
        group_dir=group_dir,
        fasta_files=fasta_files,
        out_dir=sel_dir,
        threads=args.threads,
        mash_k=args.mash_k,
        mash_s=args.mash_s,
        dry_run=args.dry_run,
    )

    if args.dry_run:
        return {
            "decision": decision,
            "group_id": group_id,
            "status": "DRY_RUN",
            "n_fasta": n_fasta,
            "n_fastq": n_fastq,
            "selected_sample": "",
            "selected_fasta": "",
            "selected_quality_rank": "",
            "selected_quality_rank_num": "",
            "selected_mean_ani": "",
            "selected_min_ani": "",
            "message": "Dry run",
        }

    # Add FASTA stats and paths.
    stats_rows = []
    for fa in fasta_files:
        sample = sample_name_from_fasta(fa)
        stats = fasta_stats(fa)
        stats.update({"sample": sample, "fasta": str(Path(fa).resolve())})
        stats_rows.append(stats)

    stats_df = pd.DataFrame(stats_rows)
    candidates = central.merge(stats_df, on="sample", how="left")

    # Merge metadata if available.
    if meta is not None:
        candidates = candidates.merge(
            meta,
            left_on="sample",
            right_on=args.metadata_id_col,
            how="left",
            suffixes=("", "_metadata"),
        )

    # Make normalized quality rank.
    if args.quality_rank_col and args.quality_rank_col in candidates.columns:
        candidates["quality_rank_raw"] = candidates[args.quality_rank_col]
        candidates["quality_rank_num"] = candidates[args.quality_rank_col].map(normalize_quality_rank)
    else:
        candidates["quality_rank_raw"] = ""
        candidates["quality_rank_num"] = 99

    # Optional numeric quality score, lower is better.
    if args.quality_score_col and args.quality_score_col in candidates.columns:
        candidates["quality_score_num"] = pd.to_numeric(candidates[args.quality_score_col], errors="coerce").fillna(99)
    else:
        candidates["quality_score_num"] = candidates["quality_rank_num"]

    # Circularity if available.
    if args.circular_col and args.circular_col in candidates.columns:
        candidates["largest_contig_circular_bool"] = candidates[args.circular_col].map(parse_bool_yn)
    else:
        candidates["largest_contig_circular_bool"] = False

    # If metadata has final assembly stats, prefer those for ranking; otherwise use calculated values.
    largest_col = args.largest_contig_col if args.largest_contig_col in candidates.columns else "largest_contig_length_calc"
    contig_col = args.contig_count_col if args.contig_count_col in candidates.columns else "n_contigs_calc"
    total_col = args.total_length_col if args.total_length_col in candidates.columns else "total_length_calc"

    candidates["rank_largest_contig"] = pd.to_numeric(candidates[largest_col], errors="coerce")
    candidates["rank_contig_count"] = pd.to_numeric(candidates[contig_col], errors="coerce")
    candidates["rank_total_length"] = pd.to_numeric(candidates[total_col], errors="coerce")

    candidates["genome_size_penalty"] = (
        (candidates["rank_total_length"] < args.min_genome_size)
        | (candidates["rank_total_length"] > args.max_genome_size)
        | candidates["rank_total_length"].isna()
    ).astype(int)

    # Qualified = B or better by default, unless --allow-unqualified-fallback.
    candidates["qualified_quality"] = candidates["quality_rank_num"] <= args.max_quality_rank_num

    # Centrality + assembly ranking.
    # Lower score is better.
    #
    # Mean Mash distance dominates centrality. Assembly quality is a penalty large enough to
    # pick B over C/D among similar centrality candidates, but not so large that a peripheral
    # A always wins.
    candidates["reference_rank_score"] = (
        candidates["mean_mash_dist"] * args.centrality_weight
        + candidates["quality_score_num"] * args.quality_weight
        + candidates["genome_size_penalty"] * args.genome_size_penalty_weight
        + np.log10(candidates["rank_contig_count"].fillna(999) + 1) * args.contig_weight
        - np.log10(candidates["rank_largest_contig"].fillna(1)) * args.largest_contig_weight
        - candidates["largest_contig_circular_bool"].astype(int) * args.circular_bonus
    )

    candidates = candidates.sort_values(
        [
            "qualified_quality",
            "reference_rank_score",
            "mean_mash_dist",
            "max_mash_dist",
            "quality_rank_num",
            "rank_contig_count",
            "rank_largest_contig",
        ],
        ascending=[False, True, True, True, True, True, False],
    ).reset_index(drop=True)

    candidates["rank"] = np.arange(1, len(candidates) + 1)
    candidates.insert(0, "decision", decision)
    candidates.insert(1, "group_id", group_id)
    candidates.insert(2, "n_fasta_group", n_fasta)
    candidates.insert(3, "n_fastq_group", n_fastq)

    candidates_out = sel_dir / "reference_candidates.tsv"
    candidates.to_csv(candidates_out, sep="\t", index=False)

    qualified = candidates[candidates["qualified_quality"]].copy()

    if qualified.empty and not args.allow_unqualified_fallback:
        return {
            "decision": decision,
            "group_id": group_id,
            "status": "NO_QUALIFIED_REFERENCE",
            "n_fasta": n_fasta,
            "n_fastq": n_fastq,
            "selected_sample": "",
            "selected_fasta": "",
            "selected_quality_rank": "",
            "selected_quality_rank_num": "",
            "selected_mean_ani": "",
            "selected_min_ani": "",
            "message": f"No candidate with quality rank <= {args.max_quality_rank_num}",
        }

    if qualified.empty and args.allow_unqualified_fallback:
        selected = candidates.iloc[0]
        status = "SELECTED_UNQUALIFIED_FALLBACK"
    else:
        selected = qualified.iloc[0]
        status = "SELECTED_REFERENCE"

    ref_dir.mkdir(parents=True, exist_ok=True)

    selected_fasta = Path(selected["fasta"])
    if args.rename_reference:
        ref_name = "ref" + selected_fasta.suffix
    else:
        ref_name = selected_fasta.name

    dest_ref = ref_dir / ref_name

    if dest_ref.exists() or dest_ref.is_symlink():
        dest_ref.unlink()

    if args.copy_reference:
        shutil.copy2(selected_fasta, dest_ref)
        link_mode = "copy"
    else:
        dest_ref.symlink_to(selected_fasta)
        link_mode = "symlink"

    selected_info = selected.to_frame().T.copy()
    selected_info["reference_path"] = str(dest_ref)
    selected_info["reference_mode"] = link_mode
    selected_info.to_csv(ref_dir / "selected_reference_info.tsv", sep="\t", index=False)

    # Flag files for downstream pipeline.
    ready_flag = ref_dir / "reference_selection_ready.flag"
    ready_flag.write_text(
        f"status={status}\n"
        f"group_id={group_id}\n"
        f"decision={decision}\n"
        f"selected_sample={selected['sample']}\n"
        f"selected_fasta={selected_fasta}\n"
        f"reference_path={dest_ref}\n"
        f"quality_rank={selected.get('quality_rank_raw', '')}\n"
        f"mean_ani={selected.get('mean_ani', '')}\n"
        f"min_ani={selected.get('min_ani', '')}\n"
    )

    return {
        "decision": decision,
        "group_id": group_id,
        "status": status,
        "n_fasta": n_fasta,
        "n_fastq": n_fastq,
        "selected_sample": selected["sample"],
        "selected_fasta": str(selected_fasta),
        "selected_reference_path": str(dest_ref),
        "selected_quality_rank": selected.get("quality_rank_raw", ""),
        "selected_quality_rank_num": selected.get("quality_rank_num", ""),
        "selected_quality_score": selected.get("quality_score_num", ""),
        "selected_mean_ani": selected.get("mean_ani", ""),
        "selected_min_ani": selected.get("min_ani", ""),
        "selected_max_mash_dist": selected.get("max_mash_dist", ""),
        "selected_rank_score": selected.get("reference_rank_score", ""),
        "candidates_tsv": str(candidates_out),
        "message": "OK",
    }


def main():
    parser = argparse.ArgumentParser(
        description="Select central, assembly-quality-filtered references per variant-calling group."
    )

    parser.add_argument("--variant-dir", required=True, help="Root variant_calling directory.")
    parser.add_argument(
        "--include-decisions",
        default="STOP_PRIMARY,STOP_EXPLORATORY,STOP_TERMINAL_SIZE,STOP_MAX_DEPTH",
        help="Comma-separated decision/stop-category folders to process."
    )
    parser.add_argument(
        "--exclude-decisions",
        default="STOP_SMALL",
        help="Comma-separated decision folders to ignore if encountered."
    )

    parser.add_argument("--fasta-subdir", default="fasta_files")
    parser.add_argument("--fastq-subdir", default="fastq_files")
    parser.add_argument("--ref-subdir", default="ref")
    parser.add_argument("--selection-subdir", default="reference_selection")

    parser.add_argument("--min-count", type=int, default=20)
    parser.add_argument(
        "--min-count-mode",
        choices=["fasta", "fastq", "both", "either"],
        default="either",
        help="Skip group if min count is not met. 'either' passes if either FASTA or FASTQ count is >= min-count."
    )

    parser.add_argument("--metadata", default=None, help="Metadata TSV/CSV.")
    parser.add_argument("--metadata-sep", default="auto", help="auto, tab, comma, or literal separator.")
    parser.add_argument("--metadata-id-col", default="full_id", help="Metadata column matching FASTA basename/full_id.")

    parser.add_argument("--quality-rank-col", default="assembly_quality_rank")
    parser.add_argument("--quality-score-col", default="assembly_quality_score")
    parser.add_argument("--circular-col", default="largest_contig_circular")
    parser.add_argument("--largest-contig-col", default="largest_contig_length")
    parser.add_argument("--contig-count-col", default="n_contigs")
    parser.add_argument("--total-length-col", default="total_length")

    parser.add_argument("--max-quality-rank-num", type=float, default=2, help="A/B or numeric <=2 qualifies by default.")
    parser.add_argument("--allow-unqualified-fallback", action="store_true")

    parser.add_argument("--mash-k", type=int, default=21)
    parser.add_argument("--mash-s", type=int, default=10000)
    parser.add_argument("--threads", type=int, default=8)

    parser.add_argument("--min-genome-size", type=int, default=4000000)
    parser.add_argument("--max-genome-size", type=int, default=6500000)

    # Ranking weights. Defaults are reasonable, but configurable for pipeline use.
    parser.add_argument("--centrality-weight", type=float, default=100000.0)
    parser.add_argument("--quality-weight", type=float, default=100.0)
    parser.add_argument("--genome-size-penalty-weight", type=float, default=500.0)
    parser.add_argument("--contig-weight", type=float, default=50.0)
    parser.add_argument("--largest-contig-weight", type=float, default=10.0)
    parser.add_argument("--circular-bonus", type=float, default=50.0)

    parser.add_argument("--copy-reference", action="store_true", help="Copy selected ref instead of symlinking.")
    parser.add_argument("--rename-reference", action="store_true", help="Rename selected ref to ref.<ext> in ref folder.")
    parser.add_argument("--dry-run", action="store_true")

    args = parser.parse_args()

    variant_dir = Path(args.variant_dir)
    if not variant_dir.exists():
        raise FileNotFoundError(f"variant-dir not found: {variant_dir}")

    meta = read_metadata(args.metadata, args.metadata_sep, args.metadata_id_col) if args.metadata else None

    include = [x.strip() for x in args.include_decisions.split(",") if x.strip()]
    exclude = {x.strip() for x in args.exclude_decisions.split(",") if x.strip()}

    summary_rows = []

    for decision in include:
        if decision in exclude:
            continue

        decision_dir = variant_dir / decision
        if not decision_dir.exists():
            print(f"[WARN] Decision folder not found, skipping: {decision_dir}", flush=True)
            continue

        for group_dir in sorted(decision_dir.iterdir()):
            if not group_dir.is_dir():
                continue

            print(f"\n[GROUP] {decision}/{group_dir.name}", flush=True)
            try:
                row = process_group(group_dir, decision, meta, args)
            except Exception as e:
                row = {
                    "decision": decision,
                    "group_id": group_dir.name,
                    "status": "ERROR",
                    "n_fasta": "",
                    "n_fastq": "",
                    "selected_sample": "",
                    "selected_fasta": "",
                    "selected_reference_path": "",
                    "selected_quality_rank": "",
                    "selected_quality_rank_num": "",
                    "selected_quality_score": "",
                    "selected_mean_ani": "",
                    "selected_min_ani": "",
                    "selected_max_mash_dist": "",
                    "selected_rank_score": "",
                    "candidates_tsv": "",
                    "message": str(e),
                }
                print(f"[ERROR] {decision}/{group_dir.name}: {e}", flush=True)

            summary_rows.append(row)

    summary = pd.DataFrame(summary_rows)
    summary_path = variant_dir / "reference_selection_summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)

    # Combine all candidate tables.
    candidate_paths = [x for x in summary.get("candidates_tsv", []) if isinstance(x, str) and x and Path(x).exists()]
    if candidate_paths:
        all_candidates = []
        for p in candidate_paths:
            try:
                all_candidates.append(pd.read_csv(p, sep="\t", dtype=str))
            except Exception:
                pass
        if all_candidates:
            pd.concat(all_candidates, ignore_index=True).to_csv(
                variant_dir / "all_reference_candidates.tsv",
                sep="\t",
                index=False,
            )

    print(f"\n[DONE] Wrote summary: {summary_path}", flush=True)


if __name__ == "__main__":
    main()
