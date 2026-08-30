#!/usr/bin/env python3
"""
Collapse and rank HierCC candidate groups for manual selection.

Input:
  group_summary_all_hc_levels.tsv
    Produced by summarize_all_hiercc_groups.py.

What this script does:
  1. Filters to potentially useful groups:
       n_isolates >= --min-size OR retained pairs >= --min-pairs
  2. Collapses repeated groups across HC levels by exact sample membership.
       Same clean_id set = same collapsed candidate group.
  3. Summarizes each collapsed candidate:
       HC range, HC levels, silhouette range, best/representative HC,
       pair support, ST composition, phylogroup composition.
  4. Flags candidates by evidence strength.
  5. Detects nested/overlapping candidates so you can avoid selecting
     both a strict child group and a broad parent group unless intentional.

Outputs:
  outdir/
    collapsed_candidate_groups.tsv
    candidate_groups_ranked.tsv
    candidate_nested_relationships.tsv
    candidate_overlap_relationships.tsv
    candidate_membership_long.tsv
    low_priority_or_excluded_groups.tsv
    README.md

This script does NOT choose final groups. It creates a defensible evidence table
for manual selection.
"""

import argparse
import hashlib
import math
import re
from pathlib import Path

import pandas as pd


def hc_to_int(x):
    m = re.search(r"(\d+)", str(x))
    return int(m.group(1)) if m else None


def parse_ids(value):
    if pd.isna(value):
        return tuple()
    parts = [x.strip() for x in str(value).split(";") if x.strip() and x.strip().lower() != "nan"]
    return tuple(sorted(set(parts)))


def fingerprint(ids):
    text = "\n".join(ids)
    return hashlib.md5(text.encode("utf-8")).hexdigest()


def to_num(series, default=0):
    return pd.to_numeric(series, errors="coerce").fillna(default)


def safe_float(x, default=math.nan):
    try:
        if pd.isna(x) or x == "":
            return default
        return float(x)
    except Exception:
        return default


def safe_int(x, default=0):
    try:
        if pd.isna(x) or x == "":
            return default
        return int(float(x))
    except Exception:
        return default


def support_label(sil):
    if pd.isna(sil):
        return "not_available"
    if sil >= 0.75:
        return "high"
    if sil >= 0.60:
        return "moderate"
    if sil > 0:
        return "low"
    return "collapsed_or_single_cluster"


def classify_candidate(row, args):
    n = row["n_isolates"]
    pairs = row["n_retained_index_recurrent_pairs"]
    sil = row["best_silhouette"]
    hc = row["representative_hc_distance"]
    phy_pct = row["dominant_phylogroup_pct"]
    st_pct = row["dominant_ST_pct"]

    reasons = []

    if n >= args.min_size:
        reasons.append(f"size_ok(n={n})")
    else:
        reasons.append(f"small(n={n})")

    if pairs >= args.min_pairs:
        reasons.append(f"pair_support_ok(pairs={pairs})")
    else:
        reasons.append(f"pair_poor(pairs={pairs})")

    if sil >= args.strong_silhouette:
        reasons.append(f"high_silhouette({sil:.3f})")
    elif sil >= args.moderate_silhouette:
        reasons.append(f"moderate_silhouette({sil:.3f})")
    else:
        reasons.append(f"low_silhouette({sil:.3f})")

    if hc is not None and args.primary_hc_min <= hc <= args.primary_hc_max:
        reasons.append(f"intermediate_HC({hc})")
        hc_zone = "intermediate"
    elif hc is not None and hc > args.primary_hc_max:
        reasons.append(f"broad_HC_gt_{args.primary_hc_max}({hc})")
        hc_zone = "broad_gt_primary_window"
    else:
        reasons.append(f"strict_or_low_HC({hc})")
        hc_zone = "strict_or_low"

    if phy_pct >= args.phylogroup_pct:
        reasons.append(f"phylogroup_coherent({phy_pct:.1f}%)")
        phy_ok = True
    else:
        reasons.append(f"phylogroup_mixed({phy_pct:.1f}%)")
        phy_ok = False

    if st_pct >= args.st_pct:
        reasons.append(f"ST_coherent({st_pct:.1f}%)")
        st_ok = True
    else:
        reasons.append(f"ST_mixed({st_pct:.1f}%)")
        st_ok = False

    bio_ok = phy_ok or st_ok

    if (
        n >= args.min_size
        and pairs >= args.min_pairs
        and sil >= args.strong_silhouette
        and hc_zone == "intermediate"
        and bio_ok
    ):
        tier = "HIGH_CONFIDENCE_THRESHOLD_CANDIDATE"
    elif (
        n >= args.min_size
        and pairs >= args.min_pairs
        and sil >= args.moderate_silhouette
        and bio_ok
        and hc_zone == "intermediate"
    ):
        tier = "SECONDARY_CONTEXT_CANDIDATE"
    elif (
        n >= args.min_size
        and pairs >= args.min_pairs
        and sil >= args.moderate_silhouette
        and bio_ok
        and hc_zone == "broad_gt_primary_window"
    ):
        tier = "EXPLORATORY_BROAD_CONTEXT_CANDIDATE"
    elif pairs >= args.min_pairs and n < args.min_size:
        tier = "PAIR_SUPPORTED_BUT_SMALL"
    elif n >= args.min_size and pairs < args.min_pairs:
        tier = "LARGE_BUT_PAIR_POOR"
    else:
        tier = "LOW_PRIORITY_REVIEW"

    return tier, "; ".join(reasons)


def pick_representative(group):
    """
    Pick one row to represent the collapsed candidate.
    Preference:
      1. highest silhouette
      2. most retained pairs
      3. highest phylogroup coherence
      4. highest ST coherence
      5. HC closest to 1500 within interpretable range
    """
    temp = group.copy()
    temp["sil_num"] = pd.to_numeric(temp["silhouette"], errors="coerce").fillna(-1)
    temp["pairs_num"] = pd.to_numeric(temp["n_retained_index_recurrent_pairs"], errors="coerce").fillna(0)
    temp["phy_pct_num"] = pd.to_numeric(temp["dominant_phylogroup_pct"], errors="coerce").fillna(0)
    temp["st_pct_num"] = pd.to_numeric(temp["dominant_ST_pct"], errors="coerce").fillna(0)
    temp["hc_num"] = temp["hc_distance"].apply(lambda x: safe_int(x, 0))
    temp["hc_dist_to_1500"] = (temp["hc_num"] - 1500).abs()

    temp = temp.sort_values(
        ["sil_num", "pairs_num", "phy_pct_num", "st_pct_num", "hc_dist_to_1500"],
        ascending=[False, False, False, False, True],
    )

    return temp.iloc[0]


def collapse_candidates(df, args):
    rows = []

    # Required columns.
    required = {"hc_level", "cluster_id", "n_isolates", "n_retained_index_recurrent_pairs"}
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"ERROR: input summary missing required columns: {sorted(missing)}")

    if "clean_ids" not in df.columns and "original_ids" not in df.columns:
        raise SystemExit("ERROR: input summary must contain clean_ids or original_ids column")

    id_col = "clean_ids" if "clean_ids" in df.columns else "original_ids"

    df = df.copy()
    df["n_isolates"] = to_num(df["n_isolates"]).astype(int)
    df["n_retained_index_recurrent_pairs"] = to_num(df["n_retained_index_recurrent_pairs"]).astype(int)
    df["silhouette"] = to_num(df.get("silhouette", pd.Series([math.nan] * len(df))), default=math.nan)
    df["hc_distance"] = df["hc_level"].apply(hc_to_int)
    df["dominant_phylogroup_pct"] = to_num(df.get("dominant_phylogroup_pct", pd.Series([0] * len(df))))
    df["dominant_ST_pct"] = to_num(df.get("dominant_ST_pct", pd.Series([0] * len(df))))

    # Only groups worth considering. Keep low priority separately later.
    useful_mask = (df["n_isolates"] >= args.min_size) | (df["n_retained_index_recurrent_pairs"] >= args.min_pairs)
    useful = df[useful_mask].copy()
    low_priority = df[~useful_mask].copy()

    if useful.empty:
        raise SystemExit("ERROR: no useful groups passed min-size/min-pairs filter")

    useful["member_ids_tuple"] = useful[id_col].apply(parse_ids)
    useful["member_fingerprint"] = useful["member_ids_tuple"].apply(fingerprint)

    for idx, (fp, g) in enumerate(useful.groupby("member_fingerprint", sort=False), start=1):
        rep = pick_representative(g)
        ids = rep["member_ids_tuple"]
        n = len(ids)

        hc_nums = sorted([safe_int(x, None) for x in g["hc_distance"].tolist() if x is not None and not pd.isna(x)])
        hc_levels = sorted(g["hc_level"].astype(str).unique(), key=lambda x: hc_to_int(x) or 0)

        best_sil = float(pd.to_numeric(g["silhouette"], errors="coerce").max())
        mean_sil = float(pd.to_numeric(g["silhouette"], errors="coerce").mean())
        min_sil = float(pd.to_numeric(g["silhouette"], errors="coerce").min())

        row = {
            "candidate_id": f"CAND_{idx:05d}",
            "panel": rep.get("panel", ""),
            "member_fingerprint": fp,
            "n_isolates": n,
            "n_retained_index_recurrent_pairs": safe_int(rep.get("n_retained_index_recurrent_pairs", 0)),
            "hc_min": min(hc_nums) if hc_nums else "",
            "hc_max": max(hc_nums) if hc_nums else "",
            "hc_span": (max(hc_nums) - min(hc_nums)) if len(hc_nums) >= 2 else 0,
            "n_hc_levels_with_same_membership": len(hc_levels),
            "hc_levels_with_same_membership": ";".join(hc_levels),
            "representative_hc_level": rep["hc_level"],
            "representative_hc_distance": safe_int(rep["hc_distance"], None),
            "representative_cluster_id": str(rep["cluster_id"]),
            "best_silhouette": round(best_sil, 6) if not pd.isna(best_sil) else "",
            "mean_silhouette": round(mean_sil, 6) if not pd.isna(mean_sil) else "",
            "min_silhouette": round(min_sil, 6) if not pd.isna(min_sil) else "",
            "silhouette_support": support_label(best_sil),
            "dominant_ST": rep.get("dominant_ST", ""),
            "dominant_ST_n": safe_int(rep.get("dominant_ST_n", 0)),
            "dominant_ST_pct": safe_float(rep.get("dominant_ST_pct", 0), 0),
            "ST_counts": rep.get("ST_counts", ""),
            "dominant_phylogroup": rep.get("dominant_phylogroup", ""),
            "dominant_phylogroup_n": safe_int(rep.get("dominant_phylogroup_n", 0)),
            "dominant_phylogroup_pct": safe_float(rep.get("dominant_phylogroup_pct", 0), 0),
            "phylogroup_counts": rep.get("phylogroup_counts", ""),
            "clean_ids": ";".join(ids),
            "source_rows_collapsed": len(g),
        }

        # Copy NMI fields from representative row.
        for col in rep.index:
            if col.startswith("nmi_to_"):
                row[col] = rep[col]

        tier, reasons = classify_candidate(row, args)
        row["suggested_review_tier"] = tier
        row["selection_evidence_flags"] = reasons

        rows.append(row)

    collapsed = pd.DataFrame(rows)

    if collapsed.empty:
        return collapsed, low_priority

    # Rank for manual inspection.
    collapsed["sort_tier"] = collapsed["suggested_review_tier"].map({
        "HIGH_CONFIDENCE_THRESHOLD_CANDIDATE": 1,
        "SECONDARY_CONTEXT_CANDIDATE": 2,
        "EXPLORATORY_BROAD_CONTEXT_CANDIDATE": 3,
        "PAIR_SUPPORTED_BUT_SMALL": 4,
        "LARGE_BUT_PAIR_POOR": 5,
        "LOW_PRIORITY_REVIEW": 6,
    }).fillna(9)

    collapsed["sort_pairs"] = pd.to_numeric(collapsed["n_retained_index_recurrent_pairs"], errors="coerce").fillna(0)
    collapsed["sort_sil"] = pd.to_numeric(collapsed["best_silhouette"], errors="coerce").fillna(-1)
    collapsed["sort_phy"] = pd.to_numeric(collapsed["dominant_phylogroup_pct"], errors="coerce").fillna(0)

    collapsed = collapsed.sort_values(
        ["sort_tier", "sort_pairs", "sort_sil", "sort_phy", "n_isolates"],
        ascending=[True, False, False, False, False],
    ).drop(columns=["sort_tier", "sort_pairs", "sort_sil", "sort_phy"])

    return collapsed, low_priority


def build_relationships(collapsed, args):
    """
    Build subset/nesting and high-overlap relationship tables.
    """
    if collapsed.empty:
        return pd.DataFrame(), pd.DataFrame(), collapsed

    member_sets = {
        row["candidate_id"]: set(parse_ids(row["clean_ids"]))
        for _, row in collapsed.iterrows()
    }

    rows_nested = []
    rows_overlap = []

    ids = list(member_sets.keys())

    for i, a in enumerate(ids):
        A = member_sets[a]
        for b in ids:
            if a == b:
                continue
            B = member_sets[b]

            if not A or not B:
                continue

            inter = len(A & B)
            if inter == 0:
                continue

            smaller = min(len(A), len(B))
            larger = max(len(A), len(B))
            jaccard = inter / len(A | B)
            containment_a_in_b = inter / len(A)
            containment_b_in_a = inter / len(B)

            if A < B:
                rows_nested.append({
                    "child_candidate_id": a,
                    "parent_candidate_id": b,
                    "child_n": len(A),
                    "parent_n": len(B),
                    "overlap_n": inter,
                    "child_contained_pct": round(containment_a_in_b * 100, 1),
                    "jaccard": round(jaccard, 4),
                })

            if jaccard >= args.overlap_jaccard:
                rows_overlap.append({
                    "candidate_a": a,
                    "candidate_b": b,
                    "candidate_a_n": len(A),
                    "candidate_b_n": len(B),
                    "overlap_n": inter,
                    "jaccard": round(jaccard, 4),
                    "a_contained_pct": round(containment_a_in_b * 100, 1),
                    "b_contained_pct": round(containment_b_in_a * 100, 1),
                })

    nested = pd.DataFrame(rows_nested)
    overlap = pd.DataFrame(rows_overlap)

    collapsed = collapsed.copy()
    collapsed["is_subset_of_larger_candidate"] = False
    collapsed["contains_smaller_candidate"] = False
    collapsed["parent_candidate_ids"] = ""
    collapsed["child_candidate_ids"] = ""

    if not nested.empty:
        parents = nested.groupby("child_candidate_id")["parent_candidate_id"].apply(lambda x: ";".join(sorted(set(x)))).to_dict()
        children = nested.groupby("parent_candidate_id")["child_candidate_id"].apply(lambda x: ";".join(sorted(set(x)))).to_dict()

        collapsed["is_subset_of_larger_candidate"] = collapsed["candidate_id"].map(lambda x: x in parents)
        collapsed["contains_smaller_candidate"] = collapsed["candidate_id"].map(lambda x: x in children)
        collapsed["parent_candidate_ids"] = collapsed["candidate_id"].map(lambda x: parents.get(x, ""))
        collapsed["child_candidate_ids"] = collapsed["candidate_id"].map(lambda x: children.get(x, ""))

    return nested, overlap, collapsed


def write_membership(collapsed, outpath):
    rows = []
    for _, row in collapsed.iterrows():
        ids = parse_ids(row["clean_ids"])
        for sample_id in ids:
            rows.append({
                "candidate_id": row["candidate_id"],
                "suggested_review_tier": row["suggested_review_tier"],
                "representative_hc_level": row["representative_hc_level"],
                "representative_cluster_id": row["representative_cluster_id"],
                "sample_id": sample_id,
            })
    pd.DataFrame(rows).to_csv(outpath, sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser(description="Collapse and rank HierCC candidate groups for manual selection.")
    ap.add_argument("--summary", required=True, help="group_summary_all_hc_levels.tsv from summarize_all_hiercc_groups.py")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--min-size", type=int, default=20, help="Candidate size threshold")
    ap.add_argument("--min-pairs", type=int, default=5, help="Candidate retained-pair threshold")
    ap.add_argument("--strong-silhouette", type=float, default=0.75)
    ap.add_argument("--moderate-silhouette", type=float, default=0.60)
    ap.add_argument("--phylogroup-pct", type=float, default=90.0, help="Dominant phylogroup percent for coherence")
    ap.add_argument("--st-pct", type=float, default=80.0, help="Dominant ST percent for coherence")
    ap.add_argument("--primary-hc-min", type=int, default=400)
    ap.add_argument("--primary-hc-max", type=int, default=2000)
    ap.add_argument("--overlap-jaccard", type=float, default=0.95, help="High-overlap flag threshold")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.summary, sep="\t", dtype=str)
    collapsed, low_priority = collapse_candidates(df, args)
    nested, overlap, collapsed = build_relationships(collapsed, args)

    collapsed.to_csv(outdir / "collapsed_candidate_groups.tsv", sep="\t", index=False)
    collapsed.to_csv(outdir / "candidate_groups_ranked.tsv", sep="\t", index=False)
    nested.to_csv(outdir / "candidate_nested_relationships.tsv", sep="\t", index=False)
    overlap.to_csv(outdir / "candidate_overlap_relationships.tsv", sep="\t", index=False)
    low_priority.to_csv(outdir / "low_priority_or_excluded_groups.tsv", sep="\t", index=False)
    write_membership(collapsed, outdir / "candidate_membership_long.tsv")

    # Small top-review file with the most inspectable candidates.
    top = collapsed[
        collapsed["suggested_review_tier"].isin([
            "HIGH_CONFIDENCE_THRESHOLD_CANDIDATE",
            "SECONDARY_CONTEXT_CANDIDATE",
            "EXPLORATORY_BROAD_CONTEXT_CANDIDATE",
            "PAIR_SUPPORTED_BUT_SMALL",
            "LARGE_BUT_PAIR_POOR",
        ])
    ].copy()
    top.to_csv(outdir / "manual_review_shortlist.tsv", sep="\t", index=False)

    readme = f"""# HierCC collapsed candidate group review

Input summary:
{args.summary}

Filtering:
- candidate if n_isolates >= {args.min_size} OR retained pairs >= {args.min_pairs}
- exact duplicate groups across HC levels collapsed by identical sample membership

Evidence flags:
- strong silhouette >= {args.strong_silhouette}
- moderate silhouette >= {args.moderate_silhouette}
- interpretable HC window = HC{args.primary_hc_min} to HC{args.primary_hc_max}
- phylogroup coherent if dominant phylogroup >= {args.phylogroup_pct}%
- ST coherent if dominant ST >= {args.st_pct}%

Main files:
- manual_review_shortlist.tsv: start here.
- collapsed_candidate_groups.tsv: all collapsed candidates.
- candidate_nested_relationships.tsv: strict child vs broad parent relationships.
- candidate_overlap_relationships.tsv: near-duplicate overlapping groups.
- candidate_membership_long.tsv: sample IDs per candidate.
- low_priority_or_excluded_groups.tsv: groups below size/pair threshold before collapsing.

Suggested interpretation:
- HIGH_CONFIDENCE_THRESHOLD_CANDIDATE: strongest candidates for SNP-threshold derivation.
- SECONDARY_CONTEXT_CANDIDATE: useful context/secondary groups.
- EXPLORATORY_BROAD_CONTEXT_CANDIDATE: plot and describe, but avoid overclaiming thresholds.
- LARGE_BUT_PAIR_POOR or PAIR_SUPPORTED_BUT_SMALL: inspect manually.
"""
    (outdir / "README.md").write_text(readme, encoding="utf-8")

    print("Done.")
    print(f"Input rows: {len(df)}")
    print(f"Collapsed candidates: {len(collapsed)}")
    print(f"Nested relationships: {len(nested)}")
    print(f"Overlap relationships: {len(overlap)}")
    print(f"Output directory: {outdir}")
    print("Start with:")
    print(outdir / "manual_review_shortlist.tsv")


if __name__ == "__main__":
    main()
