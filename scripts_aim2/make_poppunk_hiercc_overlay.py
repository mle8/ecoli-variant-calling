#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

# -----------------------------
# Input files
# -----------------------------
POPPUNK_CLUSTERS = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/ecvc_poppunk_assign/ecvc_poppunk_assign_clusters.csv")

METADATA = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/metadata.tsv")

HIERCC = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/phiercc_out/cgMLST99/cgMLST99_HierCC.with_original_ids.tsv")

THRESHOLD_EVAL = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/hiercc_group_support/cgMLST99_hcceval_selected/threshold_evaluable_clusters.tsv")

OUT = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/ecvc_poppunk_assign/poppunk_hiercc_overlay.csv")


# -----------------------------
# Settings
# -----------------------------
HC_LEVELS = ["HC400", "HC1500", "HC1700", "HC2000", "HC2200"]


# -----------------------------
# Load files
# -----------------------------
pop = pd.read_csv(POPPUNK_CLUSTERS)
meta = pd.read_csv(METADATA, sep="\t")
hc = pd.read_csv(HIERCC, sep="\t", low_memory=False)
te = pd.read_csv(THRESHOLD_EVAL, sep="\t")


# -----------------------------
# Basic checks
# -----------------------------
required_pop = {"Taxon", "Cluster"}
required_meta = {"id", "full_id", "sequence_type", "phylogroup"}
required_hc = {"original_id", "clean_id", *HC_LEVELS}

missing_pop = required_pop - set(pop.columns)
missing_meta = required_meta - set(meta.columns)
missing_hc = required_hc - set(hc.columns)

if missing_pop:
    raise ValueError(f"Missing columns in PopPUNK file: {missing_pop}")
if missing_meta:
    raise ValueError(f"Missing columns in metadata file: {missing_meta}")
if missing_hc:
    raise ValueError(f"Missing columns in HierCC file: {missing_hc}")


# -----------------------------
# Merge PopPUNK with metadata
# PopPUNK Taxon = full assembly ID
# metadata full_id = full assembly ID
# metadata id = clean isolate ID
# -----------------------------
merged = pop.merge(
    meta[["id", "full_id", "sequence_type", "phylogroup", "record_id", "first_serial"]],
    left_on="Taxon",
    right_on="full_id",
    how="left"
)

if merged["id"].isna().any():
    print("WARNING: These PopPUNK taxa did not match metadata full_id:")
    print(merged.loc[merged["id"].isna(), "Taxon"].to_string(index=False))


# -----------------------------
# Merge HierCC by clean isolate ID first
# -----------------------------
hc_keep = hc[["original_id", "clean_id", *HC_LEVELS]].copy()

merged = merged.merge(
    hc_keep,
    left_on="id",
    right_on="clean_id",
    how="left"
)


# -----------------------------
# Rescue rows where HierCC clean_id differs,
# using exact full assembly/original_id match
# -----------------------------
missing_hc = merged["HC400"].isna()

if missing_hc.any():
    rescue = merged.loc[missing_hc, ["Taxon"]].merge(
        hc_keep,
        left_on="Taxon",
        right_on="original_id",
        how="left"
    )

    for col in ["original_id", "clean_id", *HC_LEVELS]:
        merged.loc[missing_hc, col] = rescue[col].values


# -----------------------------
# Add threshold-evaluable labels
# This makes a clean metadata column showing only selected evaluable clusters.
# Example: HC400_8, HC1500_6, etc.
# Non-evaluable clusters become NA.
# -----------------------------
# Try to infer column names from threshold_evaluable_clusters.tsv
level_col_candidates = ["hc_level", "HC_level", "level", "hiercc_level", "HC"]
cluster_col_candidates = ["cluster", "Cluster", "cluster_id", "hc_cluster"]

level_col = next((c for c in level_col_candidates if c in te.columns), None)
cluster_col = next((c for c in cluster_col_candidates if c in te.columns), None)

if level_col is None or cluster_col is None:
    print("WARNING: Could not infer level/cluster columns in threshold_evaluable_clusters.tsv.")
    print("Available columns:", list(te.columns))
    print("Skipping threshold-evaluable overlay labels.")
else:
    te = te.copy()
    te[level_col] = te[level_col].astype(str)
    te[cluster_col] = te[cluster_col].astype(str)

    # Drop HC2300 or anything not in chosen levels
    te = te[te[level_col].isin(HC_LEVELS)]

    evaluable_pairs = set(zip(te[level_col], te[cluster_col]))

    for hc_level in HC_LEVELS:
        out_col = f"{hc_level}_evaluable"
        merged[out_col] = merged[hc_level].apply(
            lambda x: f"{hc_level}_{int(x)}"
            if pd.notna(x) and (hc_level, str(int(x))) in evaluable_pairs
            else pd.NA
        )


# -----------------------------
# Final output for PopPUNK visualisation
# IMPORTANT:
# The sample column should match PopPUNK Taxon names exactly.
# -----------------------------
out_cols = [
    "Taxon",
    "Cluster",
    "id",
    "sequence_type",
    "phylogroup",
    "record_id",
    "first_serial",
    *HC_LEVELS,
]

# Add evaluable columns if generated
for hc_level in HC_LEVELS:
    c = f"{hc_level}_evaluable"
    if c in merged.columns:
        out_cols.append(c)

overlay = merged[out_cols].copy()

overlay = overlay.rename(columns={
    "Taxon": "sample",
    "Cluster": "PopPUNK_cluster",
    "id": "clean_id",
    "sequence_type": "ST"
})

# Make labels strings so visualization tools treat them as categories
cat_cols = ["PopPUNK_cluster", "ST", "phylogroup", *HC_LEVELS]
cat_cols += [f"{x}_evaluable" for x in HC_LEVELS if f"{x}_evaluable" in overlay.columns]

for col in cat_cols:
    if col in overlay.columns:
        overlay[col] = overlay[col].astype("Int64").astype(str) if col not in ["phylogroup"] and overlay[col].dropna().astype(str).str.fullmatch(r"\d+").all() else overlay[col].astype(str)

# Replace bad missing strings
overlay = overlay.replace({"<NA>": "", "nan": "", "None": ""})

overlay.to_csv(OUT, index=False)

print(f"Wrote: {OUT}")
print(f"Rows: {len(overlay)}")
print(f"Missing HC400: {(overlay['HC400'] == '').sum() if 'HC400' in overlay.columns else 'NA'}")
print()
print(overlay.head().to_string(index=False))