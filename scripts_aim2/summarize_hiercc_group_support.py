#!/usr/bin/env python3
"""
Summarize HierCC group support for selected analysis groups.

This script is meant to justify manually selected HierCC groups using:
  1) HCCeval silhouette score at/near the selected HC level
  2) HCCeval NMI stability between selected HC level and reference levels
  3) metadata-based biological coherence: ST and Clermont phylogroup composition
  4) retained index-recurrent pair support

Inputs:
  --hiercc    pHierCC output remapped to original IDs, e.g.
              cgMLST95_HierCC.with_original_ids.tsv
  --eval      HCCeval TSV output, e.g.
              cgMLST95_HierCC_eval.tsv
  --metadata  metadata TSV with id/full_id/record_id/first_serial/sequence_type/phylogroup
              optional if these columns are already present in --hiercc

Outputs:
  outdir/
    hcc_silhouette.tsv
    hcc_nmi_matrix.tsv
    hcc_nmi_long.tsv
    selected_group_definitions.tsv
    selected_group_support_summary.tsv
    selected_group_membership.tsv
    all_group_summary_at_selected_levels.tsv
    hiercc_grouping_justification_report.md

Default selected groups are the cgMLST95 HierCC groups discussed for this project:
  - HC400 cluster 8:  B2/ST131-like large primary
  - HC400 cluster 20: B2/ST1193-like primary
  - HC400 cluster 6:  B2/ST131-like secondary
  - HC1734 cluster 3: broad phylogroup A context
  - HC1500 cluster 1: D/ST405-like context
  - HC2206 cluster 17: mixed B2 leftover exploratory
  - HC2206 cluster 25: B1/C/A terminal exploratory
  - HC2443 cluster 12: F terminal exploratory

You can override these with --groups-tsv.
Expected --groups-tsv columns:
  group_name,group_tier,hc_level,cluster_id,expected_description,recommended_use
"""

import argparse
import csv
import re
from pathlib import Path

import pandas as pd


DEFAULT_BASE = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies")

DEFAULT_GROUPS = [
    {
        "group_name": "B2_ST131_like_large",
        "group_tier": "primary",
        "hc_level": "HC400",
        "cluster_id": "8",
        "expected_description": "Strict B2/ST131-like large group",
        "recommended_use": "main SNP-threshold derivation",
    },
    {
        "group_name": "B2_ST1193_like",
        "group_tier": "primary",
        "hc_level": "HC400",
        "cluster_id": "20",
        "expected_description": "Strict B2/ST1193-like group",
        "recommended_use": "main SNP-threshold derivation",
    },
    {
        "group_name": "B2_ST131_like_secondary",
        "group_tier": "primary_or_secondary",
        "hc_level": "HC400",
        "cluster_id": "6",
        "expected_description": "Strict B2/ST131-like smaller group",
        "recommended_use": "secondary SNP-threshold derivation / sensitivity",
    },
    {
        "group_name": "A_broad",
        "group_tier": "secondary_context",
        "hc_level": "HC1734",
        "cluster_id": "3",
        "expected_description": "Broad phylogroup A context group",
        "recommended_use": "broader context / exploratory threshold evaluation",
    },
    {
        "group_name": "D_ST405_like",
        "group_tier": "secondary_context",
        "hc_level": "HC1500",
        "cluster_id": "1",
        "expected_description": "D/ST405-like context group",
        "recommended_use": "secondary/context evaluation",
    },
    {
        "group_name": "mixed_B2_leftover",
        "group_tier": "exploratory",
        "hc_level": "HC2206",
        "cluster_id": "17",
        "expected_description": "Mixed B2 leftover after ST1193-like split",
        "recommended_use": "exploratory context only; HC > 2000",
    },
    {
        "group_name": "B1_C_A_terminal",
        "group_tier": "exploratory",
        "hc_level": "HC2206",
        "cluster_id": "25",
        "expected_description": "Mixed B1/C/A terminal group",
        "recommended_use": "exploratory context only; HC > 2000",
    },
    {
        "group_name": "F_terminal",
        "group_tier": "exploratory",
        "hc_level": "HC2443",
        "cluster_id": "12",
        "expected_description": "Phylogroup F terminal group",
        "recommended_use": "exploratory context only; HC > 2000",
    },
]


def hc_to_int(hc):
    m = re.search(r"(\d+)", str(hc))
    return int(m.group(1)) if m else None


def clean_id_from_text(value):
    m = re.search(r"(MB\d+|CR\d+)", str(value))
    return m.group(1) if m else str(value)


def parse_hcceval(eval_tsv):
    """
    Parse HCCeval's mixed-format TSV:
      #Silhouette HC400 value
      ...
      blank line
      #NMI HC0 HC100 ...
      HC0 value value ...
    """
    eval_tsv = Path(eval_tsv)
    sil_rows = []
    nmi_header = None
    nmi_rows = []

    with open(eval_tsv, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        mode = "silhouette"
        for row in reader:
            if not row or all(str(x).strip() == "" for x in row):
                continue

            first = row[0].strip()

            if first == "#Silhouette":
                if len(row) < 3:
                    continue
                sil_rows.append({
                    "hc_level": row[1].strip(),
                    "hc_distance": hc_to_int(row[1]),
                    "silhouette": float(row[2]),
                })
                continue

            if first == "#NMI":
                nmi_header = [x.strip() for x in row[1:]]
                mode = "nmi"
                continue

            if mode == "nmi" and nmi_header is not None:
                from_hc = first
                values = row[1:]
                nmi_rows.append((from_hc, values))

    if not sil_rows:
        raise SystemExit(f"ERROR: no #Silhouette rows parsed from {eval_tsv}")

    silhouette = pd.DataFrame(sil_rows).sort_values("hc_distance")

    if nmi_header is None or not nmi_rows:
        nmi_wide = pd.DataFrame()
        nmi_long = pd.DataFrame()
    else:
        records = []
        for from_hc, values in nmi_rows:
            rec = {"hc_level": from_hc}
            for to_hc, value in zip(nmi_header, values):
                rec[to_hc] = float(value)
            records.append(rec)

        nmi_wide = pd.DataFrame(records)
        nmi_long_rows = []
        for _, r in nmi_wide.iterrows():
            from_hc = r["hc_level"]
            for to_hc in nmi_header:
                nmi_long_rows.append({
                    "hc_from": from_hc,
                    "hc_to": to_hc,
                    "nmi": r[to_hc],
                })
        nmi_long = pd.DataFrame(nmi_long_rows)

    return silhouette, nmi_wide, nmi_long


def nearest_hc_level(target_hc, available_hcs):
    target = hc_to_int(target_hc)
    if target is None or not available_hcs:
        return None
    return min(available_hcs, key=lambda x: abs(hc_to_int(x) - target))


def get_silhouette_for_level(level, silhouette):
    available = silhouette["hc_level"].tolist()
    nearest = nearest_hc_level(level, available)
    if nearest is None:
        return "", "", ""
    row = silhouette[silhouette["hc_level"] == nearest].iloc[0]
    return nearest, int(abs(hc_to_int(level) - hc_to_int(nearest))), float(row["silhouette"])


def get_nmi(nmi_wide, from_level, to_level):
    if nmi_wide.empty:
        return ""
    if from_level not in set(nmi_wide["hc_level"]):
        return ""
    if to_level not in nmi_wide.columns:
        return ""
    value = nmi_wide.loc[nmi_wide["hc_level"] == from_level, to_level]
    if value.empty:
        return ""
    return float(value.iloc[0])


def silhouette_label(value):
    if value == "" or pd.isna(value):
        return "not_available"
    value = float(value)
    if value >= 0.75:
        return "high"
    if value >= 0.60:
        return "moderate"
    if value > 0:
        return "low"
    return "collapsed_or_single_cluster"


def nmi_label(value):
    if value == "" or pd.isna(value):
        return "not_available"
    value = float(value)
    if value >= 0.90:
        return "very_stable"
    if value >= 0.75:
        return "stable_related"
    if value >= 0.50:
        return "moderately_related"
    return "weakly_related"


def counts_string(series):
    vals = series.dropna().astype(str)
    vals = vals[(vals != "") & (vals.str.lower() != "nan")]
    if vals.empty:
        return ""
    vc = vals.value_counts()
    return "; ".join(f"{k}:{v}" for k, v in vc.items())


def dominant_stats(series, n_total):
    vals = series.dropna().astype(str)
    vals = vals[(vals != "") & (vals.str.lower() != "nan")]
    if vals.empty or n_total == 0:
        return "", 0, 0.0
    vc = vals.value_counts()
    return vc.index[0], int(vc.iloc[0]), round(float(vc.iloc[0]) / n_total * 100, 1)


def is_index(value):
    value = str(value)
    return value in {"0", "0.0"}


def is_recurrent(value):
    value = str(value)
    return value in {"1", "1.0"}


def retained_pair_count(df):
    if "record_id" not in df.columns or "first_serial" not in df.columns:
        return 0

    temp = df[["record_id", "first_serial"]].dropna()
    temp = temp[(temp["record_id"].astype(str) != "") & (temp["first_serial"].astype(str) != "")]
    if temp.empty:
        return 0

    count = 0
    for _, g in temp.groupby("record_id"):
        values = set(g["first_serial"].astype(str))
        if any(is_index(x) for x in values) and any(is_recurrent(x) for x in values):
            count += 1
    return count


def merge_metadata(hiercc, metadata):
    """
    Merge metadata into remapped HierCC output. If HierCC already contains metadata
    columns, this still fills missing values when possible.
    """
    df = hiercc.copy()

    if metadata is None:
        return df

    meta = metadata.copy()

    # Standardize missing columns.
    for col in ["id", "full_id", "record_id", "first_serial", "sequence_type", "phylogroup"]:
        if col not in meta.columns:
            meta[col] = ""

    # First merge original_id -> full_id.
    merged = df.merge(
        meta,
        left_on="original_id",
        right_on="full_id",
        how="left",
        suffixes=("", "_meta"),
    )

    # Fallback clean_id -> id for rows not matched by full_id.
    if "id_meta" in merged.columns:
        missing = merged["id_meta"].isna()
    else:
        missing = merged["id"].isna() if "id" in merged.columns else pd.Series([True] * len(merged))

    if missing.any() and "clean_id" in df.columns:
        fallback = df.loc[missing, ["clean_id"]].merge(
            meta,
            left_on="clean_id",
            right_on="id",
            how="left",
        )
        meta_cols = ["id", "full_id", "record_id", "first_serial", "sequence_type", "phylogroup"]
        for col in meta_cols:
            meta_col = f"{col}_meta" if f"{col}_meta" in merged.columns else col
            if meta_col in merged.columns and col in fallback.columns:
                merged.loc[missing, meta_col] = fallback[col].values

    # Fill/standardize desired metadata columns.
    for col in ["id", "full_id", "record_id", "first_serial", "sequence_type", "phylogroup"]:
        meta_col = f"{col}_meta"
        if meta_col in merged.columns:
            if col in merged.columns:
                merged[col] = merged[col].where(merged[col].notna() & (merged[col].astype(str) != ""), merged[meta_col])
            else:
                merged[col] = merged[meta_col]

    # Remove merge duplicate columns where convenient.
    drop_cols = [c for c in merged.columns if c.endswith("_meta")]
    merged = merged.drop(columns=drop_cols, errors="ignore")

    return merged


def load_groups(groups_tsv):
    if groups_tsv is None:
        return pd.DataFrame(DEFAULT_GROUPS)

    groups = pd.read_csv(groups_tsv, sep="\t", dtype=str)
    required = {"group_name", "group_tier", "hc_level", "cluster_id"}
    missing = required - set(groups.columns)
    if missing:
        raise SystemExit(f"ERROR: --groups-tsv missing required columns: {sorted(missing)}")

    for col in ["expected_description", "recommended_use"]:
        if col not in groups.columns:
            groups[col] = ""

    return groups


def summarize_group(df, group_row, silhouette, nmi_wide):
    level = group_row["hc_level"]
    cluster_id = str(group_row["cluster_id"])

    if level not in df.columns:
        raise SystemExit(f"ERROR: selected HC level {level} not found in HierCC file")

    g = df[df[level].astype(str) == cluster_id].copy()
    n = len(g)

    eval_level, eval_delta, sil_value = get_silhouette_for_level(level, silhouette)

    # Use nearest HCCeval level for NMI lookups.
    nmi_levels = nmi_wide["hc_level"].tolist() if not nmi_wide.empty else []
    nmi_eval_level = nearest_hc_level(level, nmi_levels) if nmi_levels else ""

    nmi_to_hc400 = get_nmi(nmi_wide, nmi_eval_level, "HC400") if nmi_eval_level else ""
    nmi_to_hc1500 = get_nmi(nmi_wide, nmi_eval_level, "HC1500") if nmi_eval_level else ""
    nmi_to_hc2000 = get_nmi(nmi_wide, nmi_eval_level, "HC2000") if nmi_eval_level else ""

    dom_st, dom_st_n, dom_st_pct = dominant_stats(g["sequence_type"] if "sequence_type" in g.columns else pd.Series(dtype=str), n)
    dom_phy, dom_phy_n, dom_phy_pct = dominant_stats(g["phylogroup"] if "phylogroup" in g.columns else pd.Series(dtype=str), n)

    retained_pairs = retained_pair_count(g)

    hc_int = hc_to_int(level)
    if group_row["group_tier"] == "primary":
        final_use = "primary_threshold_group"
    elif hc_int is not None and hc_int > 2000:
        final_use = "exploratory_context_group"
    elif group_row["group_tier"] in {"secondary_context", "primary_or_secondary"}:
        final_use = "secondary_or_context_group"
    else:
        final_use = "context_group"

    return {
        "group_name": group_row["group_name"],
        "group_tier": group_row["group_tier"],
        "recommended_use": group_row.get("recommended_use", ""),
        "final_use_class": final_use,
        "hc_level": level,
        "cluster_id": cluster_id,
        "expected_description": group_row.get("expected_description", ""),
        "n_isolates": n,
        "n_retained_index_recurrent_pairs": retained_pairs,
        "hcc_eval_level_used": eval_level,
        "hcc_eval_distance_from_selected_hc": eval_delta,
        "silhouette": sil_value,
        "silhouette_support": silhouette_label(sil_value),
        "nmi_eval_level_used": nmi_eval_level,
        "nmi_to_HC400": nmi_to_hc400,
        "nmi_to_HC400_support": nmi_label(nmi_to_hc400),
        "nmi_to_HC1500": nmi_to_hc1500,
        "nmi_to_HC1500_support": nmi_label(nmi_to_hc1500),
        "nmi_to_HC2000": nmi_to_hc2000,
        "nmi_to_HC2000_support": nmi_label(nmi_to_hc2000),
        "dominant_ST": dom_st,
        "dominant_ST_n": dom_st_n,
        "dominant_ST_pct": dom_st_pct,
        "ST_counts": counts_string(g["sequence_type"] if "sequence_type" in g.columns else pd.Series(dtype=str)),
        "dominant_phylogroup": dom_phy,
        "dominant_phylogroup_n": dom_phy_n,
        "dominant_phylogroup_pct": dom_phy_pct,
        "phylogroup_counts": counts_string(g["phylogroup"] if "phylogroup" in g.columns else pd.Series(dtype=str)),
    }, g


def summarize_all_groups_at_levels(df, levels, silhouette, nmi_wide, min_size):
    rows = []
    for level in levels:
        if level not in df.columns:
            continue

        eval_level, eval_delta, sil_value = get_silhouette_for_level(level, silhouette)
        for cluster_id, g in df.groupby(level, dropna=False):
            n = len(g)
            if n < min_size:
                continue
            dom_st, dom_st_n, dom_st_pct = dominant_stats(g["sequence_type"] if "sequence_type" in g.columns else pd.Series(dtype=str), n)
            dom_phy, dom_phy_n, dom_phy_pct = dominant_stats(g["phylogroup"] if "phylogroup" in g.columns else pd.Series(dtype=str), n)
            rows.append({
                "hc_level": level,
                "cluster_id": str(cluster_id),
                "n_isolates": n,
                "n_retained_index_recurrent_pairs": retained_pair_count(g),
                "hcc_eval_level_used": eval_level,
                "silhouette": sil_value,
                "silhouette_support": silhouette_label(sil_value),
                "dominant_ST": dom_st,
                "dominant_ST_n": dom_st_n,
                "dominant_ST_pct": dom_st_pct,
                "ST_counts": counts_string(g["sequence_type"] if "sequence_type" in g.columns else pd.Series(dtype=str)),
                "dominant_phylogroup": dom_phy,
                "dominant_phylogroup_n": dom_phy_n,
                "dominant_phylogroup_pct": dom_phy_pct,
                "phylogroup_counts": counts_string(g["phylogroup"] if "phylogroup" in g.columns else pd.Series(dtype=str)),
            })

    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(["hc_level", "n_isolates"], ascending=[True, False])
    return out


def write_report(path, panel, summary, silhouette):
    best = silhouette.sort_values("silhouette", ascending=False).head(5)

    def fmt_float(x):
        if x == "" or pd.isna(x):
            return "NA"
        return f"{float(x):.3f}"

    lines = []
    lines.append(f"# HierCC group support summary: {panel}")
    lines.append("")
    lines.append("## HCCeval overview")
    lines.append("")
    lines.append("Top HCCeval silhouette levels:")
    lines.append("")
    lines.append("| HC level | Silhouette |")
    lines.append("|---|---:|")
    for _, r in best.iterrows():
        lines.append(f"| {r['hc_level']} | {float(r['silhouette']):.3f} |")

    lines.append("")
    lines.append("## Selected group support")
    lines.append("")
    lines.append("| Group | Tier | HC | Cluster | n | pairs | silhouette | support | dominant ST | dominant phylogroup | Use |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---|---|---|---|")

    for _, r in summary.iterrows():
        lines.append(
            f"| {r['group_name']} | {r['group_tier']} | {r['hc_level']} | {r['cluster_id']} | "
            f"{r['n_isolates']} | {r['n_retained_index_recurrent_pairs']} | "
            f"{fmt_float(r['silhouette'])} | {r['silhouette_support']} | "
            f"{r['dominant_ST']} ({r['dominant_ST_pct']}%) | "
            f"{r['dominant_phylogroup']} ({r['dominant_phylogroup_pct']}%) | "
            f"{r['final_use_class']} |"
        )

    lines.append("")
    lines.append("## Interpretation")
    lines.append("")
    lines.append(
        "Primary groups are selected from strict, high-support HierCC levels and should be used for the "
        "main SNP-threshold derivation. Secondary/context groups are retained because they provide useful "
        "lineage-aware structure when ST-level analysis is underpowered. Exploratory groups, especially those "
        "above HC2000 or with moderate silhouette support, should be plotted and described but not overused for "
        "definitive threshold claims."
    )
    lines.append("")
    lines.append(
        "This report documents the actual selection criteria used for each group: HC level, cluster ID, "
        "HCCeval silhouette support, NMI stability to reference levels, phylogroup/ST coherence, and retained "
        "index-recurrent pair support."
    )

    path.write_text("\n".join(lines), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description="Summarize HierCC selected-group support using HCCeval and metadata.")
    ap.add_argument("--hiercc", required=True, help="Remapped pHierCC output with original IDs")
    ap.add_argument("--eval", required=True, help="HCCeval TSV output")
    ap.add_argument("--metadata", default=None, help="Metadata TSV; optional if HierCC already contains metadata columns")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--panel", default=None, help="Panel label, e.g. cgMLST95")
    ap.add_argument("--groups-tsv", default=None, help="Optional selected group definitions TSV")
    ap.add_argument("--min-size", type=int, default=2, help="Minimum group size for all-group summary")
    args = ap.parse_args()

    hiercc_path = Path(args.hiercc)
    eval_path = Path(args.eval)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    panel = args.panel
    if panel is None:
        if "95" in hiercc_path.name:
            panel = "cgMLST95"
        elif "99" in hiercc_path.name:
            panel = "cgMLST99"
        else:
            panel = hiercc_path.stem

    silhouette, nmi_wide, nmi_long = parse_hcceval(eval_path)

    hiercc = pd.read_csv(hiercc_path, sep="\t", dtype=str)
    metadata = pd.read_csv(args.metadata, sep="\t", dtype=str) if args.metadata else None
    merged = merge_metadata(hiercc, metadata)

    groups = load_groups(args.groups_tsv)

    # Save parsed HCCeval tables.
    silhouette.to_csv(outdir / "hcc_silhouette.tsv", sep="\t", index=False)
    if not nmi_wide.empty:
        nmi_wide.to_csv(outdir / "hcc_nmi_matrix.tsv", sep="\t", index=False)
    if not nmi_long.empty:
        nmi_long.to_csv(outdir / "hcc_nmi_long.tsv", sep="\t", index=False)

    groups.to_csv(outdir / "selected_group_definitions.tsv", sep="\t", index=False)

    summary_rows = []
    membership_rows = []

    for _, group in groups.iterrows():
        summary, members = summarize_group(merged, group, silhouette, nmi_wide)
        summary_rows.append(summary)

        members = members.copy()
        members.insert(0, "group_name", group["group_name"])
        members.insert(1, "group_tier", group["group_tier"])
        members.insert(2, "selected_hc_level", group["hc_level"])
        members.insert(3, "selected_cluster_id", str(group["cluster_id"]))
        membership_rows.append(members)

    summary_df = pd.DataFrame(summary_rows)
    members_df = pd.concat(membership_rows, ignore_index=True) if membership_rows else pd.DataFrame()

    summary_df.to_csv(outdir / "selected_group_support_summary.tsv", sep="\t", index=False)
    members_df.to_csv(outdir / "selected_group_membership.tsv", sep="\t", index=False)

    levels = sorted(set(groups["hc_level"].tolist() + silhouette["hc_level"].tolist()), key=lambda x: hc_to_int(x) or 0)
    all_summary = summarize_all_groups_at_levels(merged, levels, silhouette, nmi_wide, args.min_size)
    all_summary.to_csv(outdir / "all_group_summary_at_selected_levels.tsv", sep="\t", index=False)

    write_report(outdir / "hiercc_grouping_justification_report.md", panel, summary_df, silhouette)

    print("Done.")
    print(f"Panel: {panel}")
    print(f"Rows in HierCC file: {len(hiercc)}")
    print(f"Selected groups summarized: {len(summary_df)}")
    print(f"Output directory: {outdir}")
    print("Main output:")
    print(outdir / "selected_group_support_summary.tsv")
    print(outdir / "hiercc_grouping_justification_report.md")


if __name__ == "__main__":
    main()
