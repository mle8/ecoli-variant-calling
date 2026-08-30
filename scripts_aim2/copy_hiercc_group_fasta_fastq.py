#!/usr/bin/env python3
"""
Copy FASTA and FASTQ files into manually selected HierCC group folders.

Folder layout:
  hiercc_variant/<group_category>/<group_characteristics>/
    fasta_files/
    fastq_files/
    membership.tsv
    README.txt

FASTA matching:
  - Uses metadata full_id as the preferred key.
  - Falls back to original_id / clean_id / extracted MB#### or CR#### if needed.

FASTQ matching:
  - Uses clean_id as the preferred key.
  - Copies all FASTQ files matching that clean_id.
  - Supports .fastq, .fq, .fastq.gz, .fq.gz.

Default group definitions are the manually selected cgMLST95 HierCC groups:
  primary:
    - HC400 cluster 8   B2/ST131-like large group
    - HC400 cluster 20  B2/ST1193-like group
    - HC400 cluster 6   B2/ST131-like secondary group
  secondary:
    - HC1734 cluster 3  broad phylogroup A group
    - HC1500 cluster 1  D/ST405-like group
  exploratory:
    - HC2206 cluster 17 mixed B2 leftover after ST1193 split
    - HC2206 cluster 25 B1/C/A terminal group
    - HC2443 cluster 12 F terminal group
"""

import argparse
import csv
import re
import shutil
from collections import defaultdict
from pathlib import Path


BASE = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies")

DEFAULT_HIERCC = BASE / "phiercc_out" / "cgMLST95" / "cgMLST95_HierCC.with_original_ids.tsv"
DEFAULT_METADATA = BASE / "metadata_with_phylogroup.tsv"
DEFAULT_FASTA_DIR = BASE / "fasta_files"
DEFAULT_FASTQ_DIR = BASE / "fastq_files"
DEFAULT_OUT = BASE / "hiercc_variant"

FASTA_SUFFIXES = {".fa", ".fasta", ".fna"}
FASTQ_SUFFIX_PATTERNS = (".fastq", ".fq", ".fastq.gz", ".fq.gz")

# category, folder_name, HC column, cluster ID, short description
GROUPS = [
    ("primary", "B2_ST131_like_large_HC400_cluster8", "HC400", "8",
     "Primary strict B2/ST131-like group; 143 isolates expected"),
    ("primary", "B2_ST1193_like_HC400_cluster20", "HC400", "20",
     "Primary strict B2/ST1193-like group; 60 isolates expected"),
    ("primary", "B2_ST131_like_secondary_HC400_cluster6", "HC400", "6",
     "Primary/secondary strict B2/ST131-like group; 33 isolates expected"),

    ("secondary", "A_broad_HC1734_cluster3", "HC1734", "3",
     "Broad phylogroup A context group; 68 isolates expected"),
    ("secondary", "D_ST405_like_HC1500_cluster1", "HC1500", "1",
     "D/ST405-like context group; 20 isolates expected"),

    ("exploratory", "mixed_B2_leftover_HC2206_cluster17", "HC2206", "17",
     "Mixed B2 leftover after ST1193-like group split; exploratory because HC>2000"),
    ("exploratory", "B1_C_A_terminal_HC2206_cluster25", "HC2206", "25",
     "Mixed B1/C/A terminal group; exploratory because HC>2000"),
    ("exploratory", "F_terminal_HC2443_cluster12", "HC2443", "12",
     "Phylogroup F terminal group; exploratory because HC>2000"),
]


def read_tsv(path):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"ERROR: no header found in {path}")
        rows = list(reader)
    return rows, reader.fieldnames


def write_tsv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def extract_mb_cr(value):
    if value is None:
        return ""
    m = re.search(r"(MB\d+|CR\d+)", str(value))
    return m.group(1) if m else ""


def strip_known_suffixes(stem):
    cleaned = stem
    for suffix in [
        "_consensus_final_bakta",
        "_consensus_final",
        "_bakta",
        ".consensus_final_bakta",
        ".consensus_final",
        "_final",
    ]:
        if cleaned.endswith(suffix):
            cleaned = cleaned[: -len(suffix)]
    return cleaned


def is_fasta(path):
    return path.is_file() and path.suffix.lower() in FASTA_SUFFIXES


def is_fastq(path):
    name = path.name.lower()
    return path.is_file() and any(name.endswith(suf) for suf in FASTQ_SUFFIX_PATTERNS)


def add_index_keys(index, path, keys):
    for k in keys:
        if k:
            index[k].append(path)


def build_file_index(file_dir, mode):
    """
    Build key -> list[path] index.

    mode='fasta':
      include exact filename/stem/full MBCR style keys.

    mode='fastq':
      include exact filename/stem and MB/CR clean ID keys.
      Since paired FASTQs may share the same clean_id, multiple hits are allowed.
    """
    index = defaultdict(list)
    paths = []

    for p in file_dir.rglob("*"):
        if mode == "fasta" and not is_fasta(p):
            continue
        if mode == "fastq" and not is_fastq(p):
            continue

        paths.append(p)
        keys = set()
        keys.add(p.name)
        keys.add(p.stem)

        # Handle .fastq.gz / .fq.gz: Path.stem of sample.fastq.gz is sample.fastq.
        if p.name.lower().endswith(".gz"):
            keys.add(Path(p.stem).stem)

        mbcr = extract_mb_cr(p.name)
        if mbcr:
            keys.add(mbcr)

        cleaned = strip_known_suffixes(Path(p.stem).stem if p.name.lower().endswith(".gz") else p.stem)
        keys.add(cleaned)

        add_index_keys(index, p, keys)

    return index, sorted(paths)


def load_metadata(metadata_path):
    rows, header = read_tsv(metadata_path)

    # Expected columns: id, full_id, record_id, first_serial, sequence_type, phylogroup.
    by_clean = {}
    by_full = {}

    for r in rows:
        clean = r.get("id", "") or r.get("clean_id", "")
        full = r.get("full_id", "") or r.get("original_id", "")
        if clean:
            by_clean[clean] = r
        if full:
            by_full[full] = r

        mbcr = extract_mb_cr(clean)
        if mbcr:
            by_clean[mbcr] = r
        mbcr = extract_mb_cr(full)
        if mbcr:
            by_clean.setdefault(mbcr, r)

    return rows, header, by_clean, by_full


def enrich_hiercc_rows_with_metadata(hiercc_rows, metadata_by_clean, metadata_by_full):
    enriched = []

    for r in hiercc_rows:
        row = dict(r)

        original_id = row.get("original_id", "")
        clean_id = row.get("clean_id", "")
        mbcr = extract_mb_cr(clean_id) or extract_mb_cr(original_id)

        meta = None
        if original_id and original_id in metadata_by_full:
            meta = metadata_by_full[original_id]
        elif clean_id and clean_id in metadata_by_clean:
            meta = metadata_by_clean[clean_id]
        elif mbcr and mbcr in metadata_by_clean:
            meta = metadata_by_clean[mbcr]

        if meta:
            for key, value in meta.items():
                if key not in row or row.get(key, "") == "":
                    row[key] = value
            # Make these explicit/standardized.
            row["metadata_id"] = meta.get("id", "")
            row["metadata_full_id"] = meta.get("full_id", "")
        else:
            row["metadata_id"] = ""
            row["metadata_full_id"] = ""

        enriched.append(row)

    return enriched


def find_one_fasta(row, fasta_index):
    """
    FASTA preferred matching:
      1. metadata_full_id
      2. full_id
      3. original_id
      4. clean_id / metadata_id / MBCR
    """
    candidates = []

    for col in ["metadata_full_id", "full_id", "original_id", "metadata_id", "clean_id", "id"]:
        v = row.get(col, "")
        if v:
            candidates.extend([v, Path(v).name, Path(v).stem])
            if str(v).lower().endswith(".gz"):
                candidates.append(Path(Path(v).stem).stem)
            mbcr = extract_mb_cr(v)
            if mbcr:
                candidates.append(mbcr)

    seen = set()
    candidates = [x for x in candidates if x and not (x in seen or seen.add(x))]

    for key in candidates:
        hits = fasta_index.get(key, [])
        if len(hits) == 1:
            return hits[0], key, ""
        if len(hits) > 1:
            # Prefer exact full_id/original_id stem/name match.
            full = row.get("metadata_full_id", "") or row.get("full_id", "") or row.get("original_id", "")
            exact = [h for h in hits if h.name == full or h.stem == full or strip_known_suffixes(h.stem) == full]
            if len(exact) == 1:
                return exact[0], key, f"multiple FASTA hits for {key}; selected exact full_id/original_id match"
            return sorted(hits)[0], key, f"multiple FASTA hits for {key}; selected first sorted hit"

    return None, ";".join(candidates), "no FASTA match"


def find_fastqs(row, fastq_index):
    """
    FASTQ preferred matching:
      1. metadata_id / clean_id
      2. extracted MB/CR
      3. original_id/full_id fallback
    Multiple FASTQ hits are expected/allowed.
    """
    candidates = []

    for col in ["metadata_id", "clean_id", "id"]:
        v = row.get(col, "")
        if v:
            candidates.append(v)
            mbcr = extract_mb_cr(v)
            if mbcr:
                candidates.append(mbcr)

    # Fallbacks only.
    for col in ["original_id", "metadata_full_id", "full_id"]:
        v = row.get(col, "")
        if v:
            mbcr = extract_mb_cr(v)
            if mbcr:
                candidates.append(mbcr)
            candidates.append(Path(v).stem)

    seen = set()
    candidates = [x for x in candidates if x and not (x in seen or seen.add(x))]

    for key in candidates:
        hits = sorted(fastq_index.get(key, []))
        if hits:
            return hits, key, ""

    return [], ";".join(candidates), "no FASTQ match"


def copy_or_link(src, dest, mode, overwrite):
    dest.parent.mkdir(parents=True, exist_ok=True)

    if dest.exists() or dest.is_symlink():
        if overwrite:
            dest.unlink()
        else:
            return "exists"

    if mode == "copy":
        shutil.copy2(src, dest)
        return "copied"
    if mode == "symlink":
        dest.symlink_to(src)
        return "symlinked"

    raise ValueError(f"Unknown mode: {mode}")


def main():
    ap = argparse.ArgumentParser(description="Copy FASTA and FASTQ files into manually selected HierCC group folders.")
    ap.add_argument("--hiercc", default=str(DEFAULT_HIERCC), help="cgMLST95_HierCC.with_original_ids.tsv")
    ap.add_argument("--metadata", default=str(DEFAULT_METADATA), help="metadata TSV with id and full_id")
    ap.add_argument("--fasta-dir", default=str(DEFAULT_FASTA_DIR), help="Directory containing FASTA files")
    ap.add_argument("--fastq-dir", default=str(DEFAULT_FASTQ_DIR), help="Directory containing FASTQ files")
    ap.add_argument("--out", default=str(DEFAULT_OUT), help="Output folder, default all_assemblies/hiercc_variant")
    ap.add_argument("--mode", choices=["copy", "symlink"], default="copy", help="Copy or symlink files")
    ap.add_argument("--overwrite", action="store_true", help="Overwrite existing copied/symlinked files")
    ap.add_argument("--dry-run", action="store_true", help="Write logs/membership files but do not copy files")
    args = ap.parse_args()

    hiercc_path = Path(args.hiercc)
    metadata_path = Path(args.metadata)
    fasta_dir = Path(args.fasta_dir)
    fastq_dir = Path(args.fastq_dir)
    outdir = Path(args.out)

    for label, path in [
        ("HierCC", hiercc_path),
        ("metadata", metadata_path),
        ("FASTA dir", fasta_dir),
        ("FASTQ dir", fastq_dir),
    ]:
        if not path.exists():
            raise SystemExit(f"ERROR: {label} not found: {path}")

    hiercc_rows, hiercc_header = read_tsv(hiercc_path)
    _, metadata_header, metadata_by_clean, metadata_by_full = load_metadata(metadata_path)
    rows = enrich_hiercc_rows_with_metadata(hiercc_rows, metadata_by_clean, metadata_by_full)

    print(f"Loaded HierCC rows: {len(rows)}")
    print(f"HierCC file: {hiercc_path}")
    print(f"Metadata file: {metadata_path}")

    fasta_index, fasta_paths = build_file_index(fasta_dir, "fasta")
    fastq_index, fastq_paths = build_file_index(fastq_dir, "fastq")

    print(f"Indexed FASTA files: {len(fasta_paths)}")
    print(f"Indexed FASTQ files: {len(fastq_paths)}")
    print(f"Output dir: {outdir}")
    print(f"Mode: {args.mode}")
    print(f"Dry run: {args.dry_run}")

    copy_summary = []
    missing_fasta_rows = []
    missing_fastq_rows = []

    seen_samples = {}

    for category, folder_name, hc_col, cluster_id, description in GROUPS:
        if hc_col not in hiercc_header:
            raise SystemExit(f"ERROR: {hc_col} not found in {hiercc_path}")

        group_rows = [r for r in rows if str(r.get(hc_col, "")) == str(cluster_id)]

        group_dir = outdir / category / folder_name
        fasta_out = group_dir / "fasta_files"
        fastq_out = group_dir / "fastq_files"
        fasta_out.mkdir(parents=True, exist_ok=True)
        fastq_out.mkdir(parents=True, exist_ok=True)

        member_fields = [
            "original_id", "clean_id", "ST_id",
            "metadata_id", "metadata_full_id",
            "record_id", "first_serial",
            "sequence_type", "phylogroup", hc_col
        ]
        member_fields = [f for f in member_fields if any(f in r for r in group_rows) or f in hiercc_header]
        write_tsv(group_dir / "membership.tsv", group_rows, member_fields)

        with open(group_dir / "README.txt", "w") as fh:
            fh.write(f"{folder_name}\n")
            fh.write(f"Category: {category}\n")
            fh.write(f"HierCC source: {hiercc_path}\n")
            fh.write(f"Metadata source: {metadata_path}\n")
            fh.write(f"HC column: {hc_col}\n")
            fh.write(f"Cluster ID: {cluster_id}\n")
            fh.write(f"Description: {description}\n")
            fh.write(f"Observed isolates in this run: {len(group_rows)}\n")
            fh.write("Subfolders:\n")
            fh.write("  fasta_files/ = FASTAs matched mainly by metadata full_id\n")
            fh.write("  fastq_files/ = FASTQs matched mainly by clean_id\n")

        fasta_copied = 0
        fastq_copied = 0
        fasta_missing = 0
        fastq_missing = 0
        file_exists = 0

        for r in group_rows:
            sample_key = r.get("clean_id") or r.get("metadata_id") or r.get("original_id") or r.get("ST_id")

            if sample_key in seen_samples:
                print(
                    f"WARNING: sample appears in multiple chosen groups: {sample_key} "
                    f"previous={seen_samples[sample_key]} current={category}/{folder_name}"
                )
            else:
                seen_samples[sample_key] = f"{category}/{folder_name}"

            # FASTA copy.
            fasta_src, fasta_match_key, fasta_note = find_one_fasta(r, fasta_index)
            if fasta_src is None:
                fasta_missing += 1
                missing_fasta_rows.append({
                    "category": category,
                    "group": folder_name,
                    "hc_level": hc_col,
                    "cluster_id": cluster_id,
                    "original_id": r.get("original_id", ""),
                    "clean_id": r.get("clean_id", ""),
                    "metadata_id": r.get("metadata_id", ""),
                    "metadata_full_id": r.get("metadata_full_id", ""),
                    "matched_key_attempts": fasta_match_key,
                    "note": fasta_note,
                })
            else:
                fasta_dest = fasta_out / fasta_src.name
                if args.dry_run:
                    status = "dry_run"
                else:
                    status = copy_or_link(fasta_src, fasta_dest, args.mode, args.overwrite)

                if status in {"copied", "symlinked", "dry_run"}:
                    fasta_copied += 1
                elif status == "exists":
                    file_exists += 1

                copy_summary.append({
                    "file_type": "fasta",
                    "category": category,
                    "group": folder_name,
                    "hc_level": hc_col,
                    "cluster_id": cluster_id,
                    "original_id": r.get("original_id", ""),
                    "clean_id": r.get("clean_id", ""),
                    "metadata_id": r.get("metadata_id", ""),
                    "metadata_full_id": r.get("metadata_full_id", ""),
                    "source_file": str(fasta_src),
                    "dest_file": str(fasta_dest),
                    "matched_key": fasta_match_key,
                    "status": status,
                    "note": fasta_note,
                })

            # FASTQ copy.
            fastq_srcs, fastq_match_key, fastq_note = find_fastqs(r, fastq_index)
            if not fastq_srcs:
                fastq_missing += 1
                missing_fastq_rows.append({
                    "category": category,
                    "group": folder_name,
                    "hc_level": hc_col,
                    "cluster_id": cluster_id,
                    "original_id": r.get("original_id", ""),
                    "clean_id": r.get("clean_id", ""),
                    "metadata_id": r.get("metadata_id", ""),
                    "metadata_full_id": r.get("metadata_full_id", ""),
                    "matched_key_attempts": fastq_match_key,
                    "note": fastq_note,
                })
            else:
                for fastq_src in fastq_srcs:
                    fastq_dest = fastq_out / fastq_src.name
                    if args.dry_run:
                        status = "dry_run"
                    else:
                        status = copy_or_link(fastq_src, fastq_dest, args.mode, args.overwrite)

                    if status in {"copied", "symlinked", "dry_run"}:
                        fastq_copied += 1
                    elif status == "exists":
                        file_exists += 1

                    copy_summary.append({
                        "file_type": "fastq",
                        "category": category,
                        "group": folder_name,
                        "hc_level": hc_col,
                        "cluster_id": cluster_id,
                        "original_id": r.get("original_id", ""),
                        "clean_id": r.get("clean_id", ""),
                        "metadata_id": r.get("metadata_id", ""),
                        "metadata_full_id": r.get("metadata_full_id", ""),
                        "source_file": str(fastq_src),
                        "dest_file": str(fastq_dest),
                        "matched_key": fastq_match_key,
                        "status": status,
                        "note": fastq_note,
                    })

        print(
            f"{category}/{folder_name}: members={len(group_rows)} "
            f"fasta_copied_or_linked={fasta_copied} "
            f"fastq_copied_or_linked={fastq_copied} "
            f"fasta_missing={fasta_missing} "
            f"fastq_missing={fastq_missing} "
            f"exists={file_exists}"
        )

    summary_fields = [
        "file_type", "category", "group", "hc_level", "cluster_id",
        "original_id", "clean_id", "metadata_id", "metadata_full_id",
        "source_file", "dest_file", "matched_key", "status", "note"
    ]
    write_tsv(outdir / "copy_summary.tsv", copy_summary, summary_fields)

    missing_fields = [
        "category", "group", "hc_level", "cluster_id",
        "original_id", "clean_id", "metadata_id", "metadata_full_id",
        "matched_key_attempts", "note"
    ]
    write_tsv(outdir / "missing_fastas.tsv", missing_fasta_rows, missing_fields)
    write_tsv(outdir / "missing_fastqs.tsv", missing_fastq_rows, missing_fields)

    print("Done.")
    print(f"Copy summary: {outdir / 'copy_summary.tsv'}")
    print(f"Missing FASTAs: {outdir / 'missing_fastas.tsv'}")
    print(f"Missing FASTQs: {outdir / 'missing_fastqs.tsv'}")
    print(f"Directory layout created under: {outdir}")


if __name__ == "__main__":
    main()
