#!/usr/bin/env python3
"""
Reproduce concordance statistics between PopPUNK query-cluster assignments
and cgMLST99 pHierCC HC400 assignments for the 492-isolate E. coli cohort.

The asymmetric homogeneity/completeness metrics treat PopPUNK assignments as
the reference labels and HC400 as the comparison partition. Thus:
- homogeneity asks whether each HC400 cluster contains isolates from only one
  PopPUNK cluster;
- completeness asks whether isolates from a PopPUNK cluster remain together
  in a single HC400 cluster.

Usage:
    python poppunk_hc400_concordance_v3.4.4.py \
        --poppunk-clusters ecvc_poppunk_assign_clusters.csv \
        --overlay poppunk_hiercc_overlay.with_evaluable.csv \
        --output poppunk_hc400_concordance_v3.4.4.tsv
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd
from sklearn.metrics import (
    adjusted_mutual_info_score,
    adjusted_rand_score,
    completeness_score,
    homogeneity_score,
    normalized_mutual_info_score,
)


def clean_id(value: object) -> str:
    """Extract an MB/CR isolate ID when present; otherwise return the basename stem."""
    text = str(value).strip()
    match = re.search(r"(MB\d+|CR\d+|OONT\d+)", text)
    if match:
        return match.group(1)
    return Path(text).name.split(".")[0]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--poppunk-clusters",
        default="/mnt/data/ecvc_poppunk_assign_clusters.csv",
        help="PopPUNK query cluster CSV containing Taxon and Cluster columns.",
    )
    parser.add_argument(
        "--overlay",
        default="/mnt/data/poppunk_hiercc_overlay.with_evaluable.csv",
        help="Metadata overlay CSV containing sample, HC400, and PopPUNK_cluster.",
    )
    parser.add_argument(
        "--output",
        default="/mnt/data/poppunk_hc400_concordance_v3.4.4.tsv",
        help="Output one-row TSV summary.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    pop_path = Path(args.poppunk_clusters)
    overlay_path = Path(args.overlay)
    output_path = Path(args.output)

    if not pop_path.exists():
        raise FileNotFoundError(f"PopPUNK cluster file not found: {pop_path}")
    if not overlay_path.exists():
        raise FileNotFoundError(f"Overlay file not found: {overlay_path}")

    pop = pd.read_csv(pop_path, dtype=str)
    overlay = pd.read_csv(overlay_path, dtype=str)

    required_pop = {"Taxon", "Cluster"}
    required_overlay = {"sample", "HC400"}
    if not required_pop.issubset(pop.columns):
        raise ValueError(
            f"{pop_path} is missing required columns: "
            f"{sorted(required_pop - set(pop.columns))}"
        )
    if not required_overlay.issubset(overlay.columns):
        raise ValueError(
            f"{overlay_path} is missing required columns: "
            f"{sorted(required_overlay - set(overlay.columns))}"
        )

    pop = pop[["Taxon", "Cluster"]].copy()
    pop["clean_id"] = pop["Taxon"].map(clean_id)
    pop = pop.rename(columns={"Cluster": "PopPUNK_cluster_file"})

    overlay = overlay.copy()
    overlay["clean_id"] = overlay.get("clean_id", overlay["sample"].map(clean_id))
    overlay["clean_id"] = overlay["clean_id"].map(clean_id)

    # Use the independently generated PopPUNK cluster file as the source of
    # PopPUNK labels and the overlay as the source of HC400 assignments.
    merged = overlay[["sample", "clean_id", "HC400"]].merge(
        pop[["clean_id", "PopPUNK_cluster_file"]],
        on="clean_id",
        how="inner",
        validate="one_to_one",
    )
    merged = merged.dropna(subset=["HC400", "PopPUNK_cluster_file"]).copy()
    merged["HC400"] = merged["HC400"].astype(str)
    merged["PopPUNK_cluster"] = merged["PopPUNK_cluster_file"].astype(str)

    if len(merged) != 492:
        raise ValueError(
            f"Expected 492 matched study isolates, but found {len(merged)}. "
            "Check identifier harmonization and input files."
        )

    # Symmetric partition-agreement metrics.
    ari = adjusted_rand_score(merged["PopPUNK_cluster"], merged["HC400"])
    nmi = normalized_mutual_info_score(
        merged["PopPUNK_cluster"], merged["HC400"]
    )
    ami = adjusted_mutual_info_score(
        merged["PopPUNK_cluster"], merged["HC400"]
    )

    # Asymmetric metrics: PopPUNK is the reference label set; HC400 is compared.
    homogeneity = homogeneity_score(
        merged["PopPUNK_cluster"], merged["HC400"]
    )
    completeness = completeness_score(
        merged["PopPUNK_cluster"], merged["HC400"]
    )

    contingency = pd.crosstab(
        merged["HC400"], merged["PopPUNK_cluster"], dropna=False
    )
    hc400_nonzero = contingency.gt(0).sum(axis=1)
    poppunk_nonzero = contingency.gt(0).sum(axis=0)

    mixed_hc400 = contingency.loc[hc400_nonzero > 1]
    split_poppunk = contingency.loc[:, poppunk_nonzero > 1]

    dominant_counts = contingency.max(axis=1)
    dominant_match_count = int(dominant_counts.sum())
    purity = dominant_match_count / len(merged)

    def membership_string(series: pd.Series) -> str:
        members = series[series > 0].sort_values(ascending=False)
        return ";".join(f"{idx}:{int(value)}" for idx, value in members.items())

    mixed_hc400_details = "|".join(
        f"HC400_{idx}={membership_string(row)}"
        for idx, row in mixed_hc400.iterrows()
    )
    split_poppunk_details = "|".join(
        f"PopPUNK_{col}={membership_string(split_poppunk[col])}"
        for col in split_poppunk.columns
    )

    summary = pd.DataFrame(
        [
            {
                "n_isolates": len(merged),
                "n_hc400_clusters": merged["HC400"].nunique(),
                "n_poppunk_clusters": merged["PopPUNK_cluster"].nunique(),
                "adjusted_rand_index": ari,
                "normalized_mutual_information": nmi,
                "adjusted_mutual_information": ami,
                "homogeneity_hc400_wrt_poppunk": homogeneity,
                "completeness_hc400_wrt_poppunk": completeness,
                "n_mixed_hc400_clusters": len(mixed_hc400),
                "n_homogeneous_hc400_clusters": int(
                    merged["HC400"].nunique() - len(mixed_hc400)
                ),
                "n_poppunk_clusters_split_across_hc400": len(
                    split_poppunk.columns
                ),
                "dominant_assignment_matches": dominant_match_count,
                "dominant_assignment_purity": purity,
                "mixed_hc400_details": mixed_hc400_details,
                "split_poppunk_details": split_poppunk_details,
            }
        ]
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(output_path, sep="\t", index=False)

    print(f"Compared isolates: {len(merged)}")
    print(f"HC400 clusters: {merged['HC400'].nunique()}")
    print(f"PopPUNK clusters: {merged['PopPUNK_cluster'].nunique()}")
    print(f"Adjusted Rand index: {ari:.6f}")
    print(f"Normalized mutual information: {nmi:.6f}")
    print(f"Adjusted mutual information: {ami:.6f}")
    print(
        "Homogeneity (HC400 with respect to PopPUNK): "
        f"{homogeneity:.6f}"
    )
    print(
        "Completeness (HC400 with respect to PopPUNK): "
        f"{completeness:.6f}"
    )
    print(
        f"HC400 dominant-assignment purity: "
        f"{dominant_match_count}/{len(merged)} ({purity:.4%})"
    )

    print("\nMixed HC400 clusters:")
    if mixed_hc400.empty:
        print("  None")
    else:
        for idx, row in mixed_hc400.iterrows():
            members = row[row > 0].sort_values(ascending=False)
            print(f"  HC400 {idx}: {membership_string(members)}")
            isolates = merged[merged["HC400"] == str(idx)][
                ["clean_id", "PopPUNK_cluster"]
            ].sort_values(["PopPUNK_cluster", "clean_id"])
            print(isolates.to_string(index=False))

    print("\nPopPUNK clusters subdivided across multiple HC400 clusters:")
    if len(split_poppunk.columns) == 0:
        print("  None")
    else:
        for col in split_poppunk.columns:
            print(f"  PopPUNK {col}: {membership_string(split_poppunk[col])}")

    print(f"\nWrote summary: {output_path}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
