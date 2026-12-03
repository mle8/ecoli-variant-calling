#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

OVERLAY = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/ecvc_poppunk_assign/poppunk_hiercc_overlay.csv")
THRESHOLD_EVAL = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/hiercc_group_support/cgMLST99_hcceval_selected/threshold_evaluable_clusters.tsv")
OUT = Path("/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/ecvc_poppunk_assign/poppunk_hiercc_overlay.with_evaluable.csv")

HC_LEVELS = ["HC400", "HC1500", "HC1700", "HC2000", "HC2200"]

overlay = pd.read_csv(OVERLAY, dtype=str)
te = pd.read_csv(THRESHOLD_EVAL, sep="\t", dtype=str)

# Keep only selected HC levels and threshold-evaluable clusters.
# This automatically excludes HC2300 / whole-cohort cluster.
te = te[
    (te["selected_hc_level"].isin(HC_LEVELS)) &
    (te["threshold_evaluable"].str.upper() == "YES")
].copy()

evaluable_pairs = set(zip(te["selected_hc_level"], te["cluster_id"]))

for hc in HC_LEVELS:
    out_col = f"{hc}_evaluable"

    overlay[out_col] = overlay[hc].apply(
        lambda x: f"{hc}_{int(float(x))}"
        if pd.notna(x) and (hc, str(int(float(x)))) in evaluable_pairs
        else ""
    )

# Single combined label for final analysis clusters
def pick_any(row):
    labels = [row[f"{hc}_evaluable"] for hc in HC_LEVELS if row[f"{hc}_evaluable"]]
    return ";".join(labels)

overlay["selected_cluster_any"] = overlay.apply(pick_any, axis=1)

# Clean numeric-looking HC labels: "8.0" -> "8"
for hc in HC_LEVELS:
    overlay[hc] = overlay[hc].apply(
        lambda x: str(int(float(x))) if pd.notna(x) and str(x).strip() != "" else ""
    )

overlay.to_csv(OUT, index=False)

print(f"Wrote: {OUT}")
print(f"Rows: {len(overlay)}")
print("\nNon-empty evaluable label counts:")
for hc in HC_LEVELS:
    col = f"{hc}_evaluable"
    print(col, (overlay[col] != "").sum())

print("selected_cluster_any", (overlay["selected_cluster_any"] != "").sum())
print("\nPreview:")
print(overlay.head().to_string(index=False))