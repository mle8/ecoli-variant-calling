#!/usr/bin/env python3
"""
Build HierCC variant-analysis folders and symlink FASTA/FASTQ files.

Default input:
  BASE/hiercc_group_support/cgMLST99_hcceval_selected/clusters_at_selected_hc_levels.tsv
  BASE/hiercc_group_support/cgMLST99_hcceval_selected/selected_hc_membership_long.tsv

Default output:
  BASE/hiercc_variant/HC*/group_category/group_stats/fasta_files
  BASE/hiercc_variant/HC*/group_category/group_stats/fastq_files

Matching:
  FASTA files are matched primarily by metadata full_id.
  FASTQ files are matched primarily by metadata id / clean_id.

Default HC levels exported:
  HC400, HC1500, HC1700, HC2000, HC2200

Default behavior:
  Only clusters with threshold_evaluable == YES are exported.
  Use --include-underpowered to export all clusters from those HC levels.
"""

import argparse
import re
import shutil
from collections import defaultdict
from pathlib import Path

import pandas as pd


BASE_DEFAULT = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies")
DEFAULT_HC_LEVELS = "HC400,HC1500,HC1700,HC2000,HC2200"
FASTA_SUFFIXES = {".fa", ".fasta", ".fna"}
FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")


def s(x):
    return "" if pd.isna(x) else str(x).strip()


def hc_int(hc):
    m = re.search(r"(\d+)", str(hc))
    return int(m.group(1)) if m else -1


def mbcr(x):
    m = re.search(r"(MB\d+|CR\d+)", str(x))
    return m.group(1) if m else ""


def safe(x):
    x = re.sub(r"[^\w.\-]+", "_", str(x))
    x = re.sub(r"_+", "_", x)
    return x.strip("_")


def is_fasta(p):
    return p.is_file() and p.suffix.lower() in FASTA_SUFFIXES


def is_fastq(p):
    n = p.name.lower()
    return p.is_file() and any(n.endswith(z) for z in FASTQ_SUFFIXES)


def strip_fastq(name):
    low = name.lower()
    for suf in [".fastq.gz", ".fq.gz", ".fastq", ".fq"]:
        if low.endswith(suf):
            return name[:-len(suf)]
    return Path(name).stem


def strip_fasta(name):
    low = name.lower()
    for suf in [".fasta", ".fna", ".fa"]:
        if low.endswith(suf):
            return name[:-len(suf)]
    return Path(name).stem


def add(index, key, path):
    if key:
        index[key].append(path)


def build_index(directory, kind):
    index = defaultdict(list)
    paths = []
    for p in Path(directory).rglob("*"):
        if kind == "fasta":
            if not is_fasta(p):
                continue
            stem = strip_fasta(p.name)
        else:
            if not is_fastq(p):
                continue
            stem = strip_fastq(p.name)

        paths.append(p)
        keys = {p.name, stem, Path(stem).stem}
        x = mbcr(p.name)
        if x:
            keys.add(x)

        for suffix in [
            "_consensus_final_bakta",
            "_consensus_final",
            "_consensus_flyer",
            "_dorado130_consensus_flyer",
            "_dorado101_consensus_flyer",
            "_bakta",
            "_final",
        ]:
            if stem.endswith(suffix):
                keys.add(stem[: -len(suffix)])

        for k in keys:
            add(index, k, p)

    return {k: sorted(set(v)) for k, v in index.items()}, sorted(paths)


def find_support_files(base, panel, support_dir, clusters, membership):
    if support_dir:
        support_dir = Path(support_dir)
    else:
        support_dir = Path(base) / "hiercc_group_support" / f"{panel}_hcceval_selected"

    cluster_path = Path(clusters) if clusters else support_dir / "clusters_at_selected_hc_levels.tsv"
    member_path = Path(membership) if membership else support_dir / "selected_hc_membership_long.tsv"

    if not cluster_path.exists():
        raise SystemExit(f"ERROR: clusters file not found: {cluster_path}")
    if not member_path.exists():
        raise SystemExit(f"ERROR: membership file not found: {member_path}")

    return cluster_path, member_path


def load_metadata(path):
    meta = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    if "id" not in meta.columns:
        raise SystemExit("ERROR: metadata must have column 'id' for clean_id/FASTQ matching")
    if "full_id" not in meta.columns:
        raise SystemExit("ERROR: metadata must have column 'full_id' for FASTA matching")

    by_clean, by_full = {}, {}
    for _, r in meta.iterrows():
        d = r.to_dict()
        cid = s(d.get("id", ""))
        fid = s(d.get("full_id", ""))

        if cid:
            by_clean[cid] = d
            x = mbcr(cid)
            if x:
                by_clean[x] = d

        if fid:
            by_full[fid] = d
            x = mbcr(fid)
            if x:
                by_clean.setdefault(x, d)

    return by_clean, by_full


def enrich_membership(membership, by_clean, by_full):
    out = []
    for _, r in membership.fillna("").iterrows():
        d = r.to_dict()
        cid = s(d.get("clean_id", "")) or s(d.get("id", ""))
        fid = s(d.get("full_id", "")) or s(d.get("original_id", ""))
        oid = s(d.get("original_id", ""))

        meta = None
        if cid in by_clean:
            meta = by_clean[cid]
        elif fid in by_full:
            meta = by_full[fid]
        elif oid in by_full:
            meta = by_full[oid]
        else:
            x = mbcr(cid) or mbcr(fid) or mbcr(oid)
            if x in by_clean:
                meta = by_clean[x]

        if meta:
            d["metadata_id"] = meta.get("id", "")
            d["metadata_full_id"] = meta.get("full_id", "")
            for col in ["record_id", "first_serial", "sequence_type", "phylogroup"]:
                if not s(d.get(col, "")):
                    d[col] = meta.get(col, "")
        else:
            d["metadata_id"] = cid
            d["metadata_full_id"] = fid or oid

        if not s(d.get("clean_id", "")):
            d["clean_id"] = d["metadata_id"]
        if not s(d.get("full_id", "")):
            d["full_id"] = d["metadata_full_id"]

        out.append(d)

    return pd.DataFrame(out)


def category(row):
    hc = hc_int(row["selected_hc_level"])
    sil = float(row.get("selected_hc_silhouette", 0) or 0)
    if hc <= 600 and sil >= 0.75:
        return "primary"
    if hc < 2000 and sil >= 0.75:
        return "secondary"
    if hc >= 2000:
        return "expanded_coverage"
    return "exploratory"


def folder_name(row):
    cluster = s(row.get("cluster_id", "cluster"))
    n = int(float(row.get("n_isolates", 0) or 0))
    pairs = int(float(row.get("n_retained_index_recurrent_pairs", 0) or 0))

    phy = s(row.get("dominant_phylogroup", "NA")) or "NA"
    phy_pct = float(row.get("dominant_phylogroup_pct", 0) or 0)
    st = s(row.get("dominant_ST", "NA")) or "NA"
    st_pct = float(row.get("dominant_ST_pct", 0) or 0)

    if st != "NA" and st_pct >= 80:
        label = f"{phy}_ST{st}_like"
    elif phy != "NA" and phy_pct >= 90:
        label = f"{phy}_mixedST"
    else:
        label = f"mixed_phylogroup_ST{st}"

    return safe(f"{label}_cluster{cluster}_n{n}_pairs{pairs}")


def find_fasta(row, index):
    candidates = []
    for col in ["metadata_full_id", "full_id", "original_id"]:
        v = s(row.get(col, ""))
        if v:
            candidates += [v, Path(v).name, Path(v).stem, strip_fasta(Path(v).name)]
            x = mbcr(v)
            if x:
                candidates.append(x)

    # fallback
    cid = s(row.get("metadata_id", "")) or s(row.get("clean_id", ""))
    if cid:
        candidates.append(cid)
        x = mbcr(cid)
        if x:
            candidates.append(x)

    seen = set()
    candidates = [x for x in candidates if x and not (x in seen or seen.add(x))]

    for key in candidates:
        hits = index.get(key, [])
        if len(hits) == 1:
            return hits[0], key, ""
        if len(hits) > 1:
            full = s(row.get("metadata_full_id", "")) or s(row.get("full_id", "")) or s(row.get("original_id", ""))
            exact = [h for h in hits if h.name == full or h.stem == full or strip_fasta(h.name) == full]
            if len(exact) == 1:
                return exact[0], key, f"multiple FASTA hits for {key}; selected exact full_id"
            return hits[0], key, f"multiple FASTA hits for {key}; selected first sorted"

    return None, ";".join(candidates), "no FASTA match"


def find_fastqs(row, index):
    candidates = []
    for col in ["metadata_id", "clean_id", "id"]:
        v = s(row.get(col, ""))
        if v:
            candidates.append(v)
            x = mbcr(v)
            if x:
                candidates.append(x)

    for col in ["metadata_full_id", "full_id", "original_id"]:
        v = s(row.get(col, ""))
        x = mbcr(v)
        if x:
            candidates.append(x)

    seen = set()
    candidates = [x for x in candidates if x and not (x in seen or seen.add(x))]

    for key in candidates:
        hits = index.get(key, [])
        if hits:
            return hits, key, ""

    return [], ";".join(candidates), "no FASTQ match"


def link_or_copy(src, dest, mode, overwrite):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() or dest.is_symlink():
        if overwrite:
            dest.unlink()
        else:
            return "exists"

    if mode == "symlink":
        dest.symlink_to(src)
        return "symlinked"

    shutil.copy2(src, dest)
    return "copied"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=str(BASE_DEFAULT))
    ap.add_argument("--panel", default="cgMLST99")
    ap.add_argument("--support-dir", default=None)
    ap.add_argument("--clusters", default=None)
    ap.add_argument("--membership", default=None)
    ap.add_argument("--metadata", default=None)
    ap.add_argument("--fasta-dir", default=None)
    ap.add_argument("--fastq-dir", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--hc-levels", default=DEFAULT_HC_LEVELS)
    ap.add_argument("--include-underpowered", action="store_true")
    ap.add_argument("--mode", choices=["symlink", "copy"], default="symlink")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    base = Path(args.base)
    metadata_path = Path(args.metadata) if args.metadata else base / "metadata.tsv"
    fasta_dir = Path(args.fasta_dir) if args.fasta_dir else base / "fasta_files"
    fastq_dir = Path(args.fastq_dir) if args.fastq_dir else base / "fastq_files"
    outdir = Path(args.out) if args.out else base / "hiercc_variant"

    cluster_path, member_path = find_support_files(base, args.panel, args.support_dir, args.clusters, args.membership)

    for label, path in [
        ("metadata", metadata_path), ("FASTA dir", fasta_dir), ("FASTQ dir", fastq_dir),
        ("clusters", cluster_path), ("membership", member_path)
    ]:
        if not Path(path).exists():
            raise SystemExit(f"ERROR: {label} not found: {path}")

    hc_levels = [x.strip() for x in args.hc_levels.split(",") if x.strip()]

    print(f"panel:      {args.panel}")
    print(f"clusters:   {cluster_path}")
    print(f"membership: {member_path}")
    print(f"metadata:   {metadata_path}")
    print(f"out:        {outdir}")
    print(f"hc_levels:  {', '.join(hc_levels)}")
    print(f"mode:       {args.mode}")
    print(f"dry_run:    {args.dry_run}")

    clusters = pd.read_csv(cluster_path, sep="\t", dtype=str).fillna("")
    membership = pd.read_csv(member_path, sep="\t", dtype=str).fillna("")
    by_clean, by_full = load_metadata(metadata_path)
    membership = enrich_membership(membership, by_clean, by_full)

    fasta_index, fasta_paths = build_index(fasta_dir, "fasta")
    fastq_index, fastq_paths = build_index(fastq_dir, "fastq")
    print(f"Indexed FASTA files: {len(fasta_paths)}")
    print(f"Indexed FASTQ files: {len(fastq_paths)}")

    clusters = clusters[clusters["selected_hc_level"].isin(hc_levels)].copy()
    if not args.include_underpowered and "threshold_evaluable" in clusters.columns:
        clusters = clusters[clusters["threshold_evaluable"] == "YES"].copy()
    if clusters.empty:
        raise SystemExit("ERROR: no clusters left after filtering")

    plan, actions, missing_fasta, missing_fastq = [], [], [], []

    for _, c in clusters.iterrows():
        hc = s(c["selected_hc_level"])
        cid = s(c["cluster_id"])
        cat = category(c)
        fname = folder_name(c)

        group_dir = outdir / hc / cat / fname
        fasta_out = group_dir / "fasta_files"
        fastq_out = group_dir / "fastq_files"

        g = membership[(membership["selected_hc_level"].astype(str) == hc) &
                       (membership["cluster_id"].astype(str) == cid)].copy()
        if g.empty:
            print(f"WARNING: no membership rows for {hc} cluster {cid}")
            continue

        stats = c.to_dict()
        stats.update({"panel": args.panel, "folder_category": cat, "folder_name": fname, "group_dir": str(group_dir)})
        plan.append(stats)

        if not args.dry_run:
            fasta_out.mkdir(parents=True, exist_ok=True)
            fastq_out.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([stats]).to_csv(group_dir / "group_stats.tsv", sep="\t", index=False)
            g.to_csv(group_dir / "group_membership.tsv", sep="\t", index=False)
            with open(group_dir / "README.txt", "w") as fh:
                fh.write(f"{args.panel} {hc} cluster {cid}\n")
                fh.write(f"Category: {cat}\n")
                fh.write(f"Folder: {fname}\n")
                fh.write(f"n_isolates: {stats.get('n_isolates','')}\n")
                fh.write(f"retained_pairs: {stats.get('n_retained_index_recurrent_pairs','')}\n")
                fh.write(f"silhouette: {stats.get('selected_hc_silhouette','')}\n")
                fh.write("FASTA matched primarily by metadata full_id.\n")
                fh.write("FASTQ matched primarily by metadata id / clean_id.\n")

        fasta_count = fastq_count = fasta_miss = fastq_miss = 0

        for _, sample in g.iterrows():
            sd = sample.to_dict()
            sample_clean = s(sd.get("metadata_id", "")) or s(sd.get("clean_id", ""))
            sample_full = s(sd.get("metadata_full_id", "")) or s(sd.get("full_id", ""))

            fs, fkey, fnote = find_fasta(sd, fasta_index)
            if fs is None:
                fasta_miss += 1
                missing_fasta.append({
                    "panel": args.panel, "hc_level": hc, "category": cat, "group": fname,
                    "cluster_id": cid, "clean_id": sample_clean, "full_id": sample_full,
                    "matched_key_attempts": fkey, "note": fnote
                })
            else:
                fdest = fasta_out / fs.name
                status = "dry_run" if args.dry_run else link_or_copy(fs, fdest, args.mode, args.overwrite)
                fasta_count += 1
                actions.append({
                    "file_type": "fasta", "panel": args.panel, "hc_level": hc, "category": cat,
                    "group": fname, "cluster_id": cid, "clean_id": sample_clean, "full_id": sample_full,
                    "source_file": str(fs), "dest_file": str(fdest), "matched_key": fkey,
                    "status": status, "note": fnote
                })

            fqs, qkey, qnote = find_fastqs(sd, fastq_index)
            if not fqs:
                fastq_miss += 1
                missing_fastq.append({
                    "panel": args.panel, "hc_level": hc, "category": cat, "group": fname,
                    "cluster_id": cid, "clean_id": sample_clean, "full_id": sample_full,
                    "matched_key_attempts": qkey, "note": qnote
                })
            else:
                for fq in fqs:
                    qdest = fastq_out / fq.name
                    status = "dry_run" if args.dry_run else link_or_copy(fq, qdest, args.mode, args.overwrite)
                    fastq_count += 1
                    actions.append({
                        "file_type": "fastq", "panel": args.panel, "hc_level": hc, "category": cat,
                        "group": fname, "cluster_id": cid, "clean_id": sample_clean, "full_id": sample_full,
                        "source_file": str(fq), "dest_file": str(qdest), "matched_key": qkey,
                        "status": status, "note": qnote
                    })

        print(f"{hc}/{cat}/{fname}: samples={len(g)} fasta={fasta_count} fastq_files={fastq_count} "
              f"missing_fasta={fasta_miss} missing_fastq_samples={fastq_miss}")

    outdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(plan).to_csv(outdir / f"{args.panel}_group_plan.tsv", sep="\t", index=False)
    pd.DataFrame(actions).to_csv(outdir / f"{args.panel}_symlink_summary.tsv", sep="\t", index=False)
    pd.DataFrame(missing_fasta).to_csv(outdir / f"{args.panel}_missing_fastas.tsv", sep="\t", index=False)
    pd.DataFrame(missing_fastq).to_csv(outdir / f"{args.panel}_missing_fastqs.tsv", sep="\t", index=False)

    print("Done.")
    print(outdir / f"{args.panel}_group_plan.tsv")
    print(outdir / f"{args.panel}_symlink_summary.tsv")
    print(outdir / f"{args.panel}_missing_fastas.tsv")
    print(outdir / f"{args.panel}_missing_fastqs.tsv")


if __name__ == "__main__":
    main()
