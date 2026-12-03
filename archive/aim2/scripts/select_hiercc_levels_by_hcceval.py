#!/usr/bin/env python3
"""
Select HierCC levels using HCCeval stable NMI blocks, then summarize clusters
at those selected levels. This avoids hand-picking individual groups.

Method:
  1. Parse HCCeval TSV for silhouette scores and NMI matrix.
  2. Define stable HC blocks using NMI >= threshold.
     Default block mode = complete:
       every HC level inside a block must have pairwise NMI >= threshold.
  3. Within each stable block, select the HC level with max silhouette.
  4. At selected HC levels, summarize all clusters and mark whether each is
     powered for downstream SNP-threshold analysis by n isolates and retained
     index-recurrent pair count.

ST and Clermont phylogroup are NOT used to define groups. They are only
post hoc biological validation/description columns.
"""

import argparse
import csv
import re
from pathlib import Path
import pandas as pd


def hc_to_int(x):
    m = re.search(r"(\d+)", str(x))
    return int(m.group(1)) if m else None


def sort_hcs(hcs):
    return sorted([h for h in hcs if hc_to_int(h) is not None], key=lambda x: hc_to_int(x))


def parse_hcceval(eval_tsv):
    sil_rows = []
    nmi_header = None
    nmi_rows = []
    in_nmi = False

    with open(eval_tsv, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if not row or all(str(x).strip() == "" for x in row):
                continue

            first = row[0].strip()

            if first == "#Silhouette":
                if len(row) >= 3:
                    try:
                        sil_rows.append({
                            "hc_level": row[1].strip(),
                            "hc_distance": hc_to_int(row[1]),
                            "silhouette": float(row[2]),
                        })
                    except ValueError:
                        pass
                continue

            if first == "#NMI":
                nmi_header = [x.strip() for x in row[1:] if x.strip()]
                in_nmi = True
                continue

            if in_nmi and nmi_header is not None:
                rec = {"hc_level": first}
                vals = row[1:1 + len(nmi_header)]
                for to_hc, val in zip(nmi_header, vals):
                    try:
                        rec[to_hc] = float(val)
                    except ValueError:
                        rec[to_hc] = pd.NA
                nmi_rows.append(rec)

    if not sil_rows:
        raise SystemExit(f"ERROR: no #Silhouette rows parsed from {eval_tsv}")

    silhouette = pd.DataFrame(sil_rows).sort_values("hc_distance").reset_index(drop=True)
    nmi_wide = pd.DataFrame(nmi_rows)

    if nmi_wide.empty:
        nmi_long = pd.DataFrame(columns=["hc_from", "hc_to", "nmi"])
    else:
        nmi_long = nmi_wide.melt(id_vars="hc_level", var_name="hc_to", value_name="nmi")
        nmi_long = nmi_long.rename(columns={"hc_level": "hc_from"})

    return silhouette, nmi_wide, nmi_long


def get_nmi(nmi_wide, a, b):
    if nmi_wide.empty:
        return None

    if a in set(nmi_wide["hc_level"]) and b in nmi_wide.columns:
        val = nmi_wide.loc[nmi_wide["hc_level"] == a, b]
        if not val.empty and not pd.isna(val.iloc[0]):
            return float(val.iloc[0])

    if b in set(nmi_wide["hc_level"]) and a in nmi_wide.columns:
        val = nmi_wide.loc[nmi_wide["hc_level"] == b, a]
        if not val.empty and not pd.isna(val.iloc[0]):
            return float(val.iloc[0])

    return None


def min_pairwise_nmi(block, nmi_wide):
    vals = []
    for i, a in enumerate(block):
        for b in block[i + 1:]:
            v = get_nmi(nmi_wide, a, b)
            if v is not None:
                vals.append(v)
    return min(vals) if vals else 1.0


def mean_pairwise_nmi(block, nmi_wide):
    vals = []
    for i, a in enumerate(block):
        for b in block[i + 1:]:
            v = get_nmi(nmi_wide, a, b)
            if v is not None:
                vals.append(v)
    return sum(vals) / len(vals) if vals else 1.0


def can_add(candidate_hc, block, nmi_wide, threshold, mode):
    if not block:
        return True

    if mode == "adjacent":
        v = get_nmi(nmi_wide, block[-1], candidate_hc)
        return v is not None and v >= threshold

    # complete mode
    vals = []
    for existing in block:
        v = get_nmi(nmi_wide, existing, candidate_hc)
        if v is None:
            return False
        vals.append(v)
    return min(vals) >= threshold


def find_stable_blocks(silhouette, nmi_wide, threshold, mode, min_levels):
    eval_hcs = sort_hcs(silhouette["hc_level"].tolist())
    blocks = []
    current = []

    for hc in eval_hcs:
        if not current:
            current = [hc]
        elif can_add(hc, current, nmi_wide, threshold, mode):
            current.append(hc)
        else:
            blocks.append(current)
            current = [hc]

    if current:
        blocks.append(current)

    rows = []
    for i, block in enumerate(blocks, start=1):
        if len(block) < min_levels:
            continue

        block_sil = silhouette[silhouette["hc_level"].isin(block)].copy()
        block_sil = block_sil.sort_values(["silhouette", "hc_distance"], ascending=[False, True])
        selected = block_sil.iloc[0]
        hci = [hc_to_int(x) for x in block]

        rows.append({
            "stable_block_id": f"BLOCK_{i:03d}",
            "n_hc_levels": len(block),
            "hc_start": block[0],
            "hc_end": block[-1],
            "hc_start_distance": min(hci),
            "hc_end_distance": max(hci),
            "hc_levels": ";".join(block),
            "min_pairwise_nmi_in_block": round(min_pairwise_nmi(block, nmi_wide), 6),
            "mean_pairwise_nmi_in_block": round(mean_pairwise_nmi(block, nmi_wide), 6),
            "selected_hc_level": selected["hc_level"],
            "selected_hc_distance": int(selected["hc_distance"]),
            "selected_silhouette": float(selected["silhouette"]),
            "max_silhouette_in_block": float(block_sil["silhouette"].max()),
            "min_silhouette_in_block": float(block_sil["silhouette"].min()),
            "mean_silhouette_in_block": float(block_sil["silhouette"].mean()),
        })

    return pd.DataFrame(rows)


def counts_string(series):
    vals = series.dropna().astype(str)
    vals = vals[(vals != "") & (vals.str.lower() != "nan")]
    if vals.empty:
        return ""
    vc = vals.value_counts()
    return "; ".join(f"{k}:{v}" for k, v in vc.items())


def dominant(series, denom):
    vals = series.dropna().astype(str)
    vals = vals[(vals != "") & (vals.str.lower() != "nan")]
    if vals.empty or denom == 0:
        return "", 0, 0.0
    vc = vals.value_counts()
    return vc.index[0], int(vc.iloc[0]), round(float(vc.iloc[0]) / denom * 100, 1)


def retained_pair_count(df):
    if "record_id" not in df.columns or "first_serial" not in df.columns:
        return 0

    temp = df[["record_id", "first_serial"]].dropna().copy()
    temp = temp[(temp["record_id"].astype(str) != "") & (temp["first_serial"].astype(str) != "")]
    if temp.empty:
        return 0

    count = 0
    for _, g in temp.groupby("record_id"):
        vals = set(g["first_serial"].astype(str))
        if (vals & {"0", "0.0"}) and (vals & {"1", "1.0"}):
            count += 1
    return count


def merge_metadata(hiercc, metadata):
    if metadata is None:
        return hiercc

    df = hiercc.copy()
    meta = metadata.copy()

    for col in ["id", "full_id", "record_id", "first_serial", "sequence_type", "phylogroup"]:
        if col not in meta.columns:
            meta[col] = ""

    merged = df.merge(meta, left_on="original_id", right_on="full_id", how="left", suffixes=("", "_meta"))

    missing_col = "id_meta" if "id_meta" in merged.columns else "id"
    missing = merged[missing_col].isna() if missing_col in merged.columns else pd.Series([True] * len(merged))

    if missing.any() and "clean_id" in df.columns:
        fallback = df.loc[missing, ["clean_id"]].merge(meta, left_on="clean_id", right_on="id", how="left")
        for col in ["id", "full_id", "record_id", "first_serial", "sequence_type", "phylogroup"]:
            target_col = f"{col}_meta" if f"{col}_meta" in merged.columns else col
            if target_col in merged.columns and col in fallback.columns:
                merged.loc[missing, target_col] = fallback[col].values

    for col in ["id", "full_id", "record_id", "first_serial", "sequence_type", "phylogroup"]:
        meta_col = f"{col}_meta"
        if meta_col in merged.columns:
            if col in merged.columns:
                merged[col] = merged[col].where(
                    merged[col].notna() & (merged[col].astype(str) != ""),
                    merged[meta_col],
                )
            else:
                merged[col] = merged[meta_col]

    return merged.drop(columns=[c for c in merged.columns if c.endswith("_meta")], errors="ignore")


def summarize_clusters(df, blocks, min_isolates, min_pairs):
    rows = []
    membership_parts = []

    for _, block in blocks.iterrows():
        hc = block["selected_hc_level"]
        if hc not in df.columns:
            print(f"WARNING: selected HC {hc} not found in HierCC columns; skipping")
            continue

        for cluster_id, g in df.groupby(hc, dropna=False):
            n = len(g)
            pairs = retained_pair_count(g)

            dom_st, dom_st_n, dom_st_pct = dominant(
                g["sequence_type"] if "sequence_type" in g.columns else pd.Series(dtype=str), n
            )
            dom_phy, dom_phy_n, dom_phy_pct = dominant(
                g["phylogroup"] if "phylogroup" in g.columns else pd.Series(dtype=str), n
            )

            eligible = (n >= min_isolates) and (pairs >= min_pairs)

            rows.append({
                "stable_block_id": block["stable_block_id"],
                "block_hc_start": block["hc_start"],
                "block_hc_end": block["hc_end"],
                "selected_hc_level": hc,
                "selected_hc_distance": block["selected_hc_distance"],
                "selected_hc_silhouette": block["selected_silhouette"],
                "block_min_pairwise_nmi": block["min_pairwise_nmi_in_block"],
                "block_mean_pairwise_nmi": block["mean_pairwise_nmi_in_block"],
                "cluster_id": str(cluster_id),
                "n_isolates": n,
                "n_retained_index_recurrent_pairs": pairs,
                "threshold_evaluable": "YES" if eligible else "NO",
                "eligibility_reason": (
                    f"n>={min_isolates} and pairs>={min_pairs}"
                    if eligible else
                    f"underpowered: n={n}, pairs={pairs}; requires n>={min_isolates} and pairs>={min_pairs}"
                ),
                "dominant_ST": dom_st,
                "dominant_ST_n": dom_st_n,
                "dominant_ST_pct": dom_st_pct,
                "ST_counts": counts_string(g["sequence_type"] if "sequence_type" in g.columns else pd.Series(dtype=str)),
                "dominant_phylogroup": dom_phy,
                "dominant_phylogroup_n": dom_phy_n,
                "dominant_phylogroup_pct": dom_phy_pct,
                "phylogroup_counts": counts_string(g["phylogroup"] if "phylogroup" in g.columns else pd.Series(dtype=str)),
                "clean_ids": ";".join(g["clean_id"].dropna().astype(str).tolist()) if "clean_id" in g.columns else "",
                "original_ids": ";".join(g["original_id"].dropna().astype(str).tolist()) if "original_id" in g.columns else "",
            })

            keep_cols = [
                "original_id", "clean_id", "ST_id", "id", "full_id",
                "record_id", "first_serial", "sequence_type", "phylogroup",
            ]
            keep_cols = [c for c in keep_cols if c in g.columns]
            mem = g[keep_cols].copy()
            mem.insert(0, "stable_block_id", block["stable_block_id"])
            mem.insert(1, "selected_hc_level", hc)
            mem.insert(2, "cluster_id", str(cluster_id))
            mem.insert(3, "threshold_evaluable_cluster", "YES" if eligible else "NO")
            membership_parts.append(mem)

    cluster_df = pd.DataFrame(rows)
    if not cluster_df.empty:
        cluster_df = cluster_df.sort_values(
            ["stable_block_id", "threshold_evaluable", "n_retained_index_recurrent_pairs", "n_isolates"],
            ascending=[True, False, False, False],
        )

    membership_df = pd.concat(membership_parts, ignore_index=True) if membership_parts else pd.DataFrame()
    return cluster_df, membership_df


def write_report(path, panel, args, blocks, clusters):
    lines = []
    lines.append(f"# HCCeval-selected HierCC levels: {panel}")
    lines.append("")
    lines.append("## Selection method")
    lines.append("")
    lines.append(
        f"Stable HC blocks were defined from the HCCeval NMI matrix using "
        f"NMI >= {args.nmi_threshold} with `{args.block_mode}` block construction. "
        "Within each stable block, the HC level with the maximum silhouette score was selected. "
        "All clusters at the selected HC levels were then evaluated for downstream SNP-threshold eligibility."
    )
    lines.append("")
    lines.append(
        f"A cluster was considered threshold-evaluable only if it contained at least "
        f"{args.min_isolates} isolates and at least {args.min_pairs} retained index-recurrent pairs. "
        "ST and Clermont phylogroup composition were used only as post hoc biological validation/description."
    )
    lines.append("")
    lines.append("## Stable blocks and selected HC levels")
    lines.append("")
    lines.append("| Block | HC start | HC end | selected HC | silhouette | min NMI | mean NMI |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|")
    for _, r in blocks.iterrows():
        lines.append(
            f"| {r['stable_block_id']} | {r['hc_start']} | {r['hc_end']} | "
            f"{r['selected_hc_level']} | {float(r['selected_silhouette']):.3f} | "
            f"{float(r['min_pairwise_nmi_in_block']):.3f} | {float(r['mean_pairwise_nmi_in_block']):.3f} |"
        )
    lines.append("")
    lines.append("## Threshold-evaluable clusters")
    lines.append("")
    eligible = clusters[clusters["threshold_evaluable"] == "YES"].copy() if not clusters.empty else pd.DataFrame()
    if eligible.empty:
        lines.append("No clusters met the threshold-evaluable criteria.")
    else:
        lines.append("| Block | HC | cluster | n | pairs | silhouette | dominant ST | dominant phylogroup |")
        lines.append("|---|---:|---:|---:|---:|---:|---|---|")
        for _, r in eligible.iterrows():
            lines.append(
                f"| {r['stable_block_id']} | {r['selected_hc_level']} | {r['cluster_id']} | "
                f"{r['n_isolates']} | {r['n_retained_index_recurrent_pairs']} | "
                f"{float(r['selected_hc_silhouette']):.3f} | "
                f"{r['dominant_ST']} ({r['dominant_ST_pct']}%) | "
                f"{r['dominant_phylogroup']} ({r['dominant_phylogroup_pct']}%) |"
            )
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description="Select HierCC levels using HCCeval stable NMI blocks and silhouette.")
    ap.add_argument("--hiercc", required=True, help="Remapped pHierCC output with original IDs")
    ap.add_argument("--eval", required=True, help="HCCeval TSV output")
    ap.add_argument("--metadata", default=None, help="Metadata TSV; optional if HierCC already has metadata")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--panel", default=None, help="Panel label, e.g. cgMLST95")
    ap.add_argument("--nmi-threshold", type=float, default=0.90, help="NMI threshold for stable blocks")
    ap.add_argument("--block-mode", choices=["complete", "adjacent"], default="complete")
    ap.add_argument("--min-block-levels", type=int, default=1)
    ap.add_argument("--min-isolates", type=int, default=20)
    ap.add_argument("--min-pairs", type=int, default=5)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    panel = args.panel or Path(args.hiercc).stem

    silhouette, nmi_wide, nmi_long = parse_hcceval(args.eval)
    silhouette.to_csv(outdir / "hcc_silhouette.tsv", sep="\t", index=False)
    nmi_wide.to_csv(outdir / "hcc_nmi_matrix.tsv", sep="\t", index=False)
    nmi_long.to_csv(outdir / "hcc_nmi_long.tsv", sep="\t", index=False)

    blocks = find_stable_blocks(
        silhouette=silhouette,
        nmi_wide=nmi_wide,
        threshold=args.nmi_threshold,
        mode=args.block_mode,
        min_levels=args.min_block_levels,
    )
    blocks.to_csv(outdir / "stable_nmi_blocks.tsv", sep="\t", index=False)

    if not blocks.empty:
        blocks[[
            "stable_block_id", "hc_start", "hc_end", "selected_hc_level",
            "selected_silhouette", "min_pairwise_nmi_in_block", "mean_pairwise_nmi_in_block",
        ]].to_csv(outdir / "selected_hc_levels.tsv", sep="\t", index=False)

    hiercc = pd.read_csv(args.hiercc, sep="\t", dtype=str)
    metadata = pd.read_csv(args.metadata, sep="\t", dtype=str) if args.metadata else None
    df = merge_metadata(hiercc, metadata)

    clusters, membership = summarize_clusters(
        df=df,
        blocks=blocks,
        min_isolates=args.min_isolates,
        min_pairs=args.min_pairs,
    )

    clusters.to_csv(outdir / "clusters_at_selected_hc_levels.tsv", sep="\t", index=False)

    if not clusters.empty:
        clusters[clusters["threshold_evaluable"] == "YES"].to_csv(
            outdir / "threshold_evaluable_clusters.tsv", sep="\t", index=False
        )
        clusters[clusters["threshold_evaluable"] == "NO"].to_csv(
            outdir / "descriptive_or_underpowered_clusters.tsv", sep="\t", index=False
        )

    membership.to_csv(outdir / "selected_hc_membership_long.tsv", sep="\t", index=False)
    write_report(outdir / "hiercc_hcceval_selection_report.md", panel, args, blocks, clusters)

    print("Done.")
    print(f"Panel: {panel}")
    print(f"Stable blocks: {len(blocks)}")
    print(f"Clusters at selected HC levels: {len(clusters)}")
    print(f"Threshold-evaluable clusters: {(clusters['threshold_evaluable'] == 'YES').sum() if not clusters.empty else 0}")
    print(f"Output directory: {outdir}")
    print("Main outputs:")
    print(outdir / "stable_nmi_blocks.tsv")
    print(outdir / "selected_hc_levels.tsv")
    print(outdir / "threshold_evaluable_clusters.tsv")
    print(outdir / "hiercc_hcceval_selection_report.md")


if __name__ == "__main__":
    main()
