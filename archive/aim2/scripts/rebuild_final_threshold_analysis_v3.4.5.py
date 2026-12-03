#!/usr/bin/env python3
"""Rebuild the final nonredundant HierCC SNP-threshold analyses.

The source plotted-point table contains exploratory nested groups. This script
filters the exact seven final groups before any pooling, validates membership and
comparison counts, regenerates cluster-specific and pooled threshold-performance
tables, and compares them with the archived final outputs.
"""
from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

FINAL_GROUPS = [
    ("HC400", "B2_ST131_like_cluster8_n143_pairs52", "HC400 ST131-like cluster 8", "MB10992"),
    ("HC400", "B2_ST131_like_cluster6_n33_pairs11", "HC400 ST131-like cluster 6", "MB16654"),
    ("HC400", "B2_ST1193_like_cluster20_n60_pairs19", "HC400 ST1193-like cluster 20", "MB3918"),
    ("HC1500", "A_mixedST_cluster3_n68_pairs20", "HC1500 phylogroup A cluster 3", "MB17004"),
    ("HC1500", "D_ST405_like_cluster1_n20_pairs6", "HC1500 D/ST405-like cluster 1", "MB6650"),
    ("HC1700", "B1_mixedST_cluster25_n29_pairs8", "HC1700 B1-dominant cluster 25", "MB18477"),
    ("HC2200", "F_mixedST_cluster12_n24_pairs7", "HC2200 phylogroup F cluster 12", "MB14940"),
]

EXPECTED_COUNTS = {
    ("HC400", "B2_ST131_like_cluster8_n143_pairs52"): (52, 2028),
    ("HC400", "B2_ST131_like_cluster6_n33_pairs11"): (11, 121),
    ("HC400", "B2_ST1193_like_cluster20_n60_pairs19"): (19, 418),
    ("HC1500", "A_mixedST_cluster3_n68_pairs20"): (21, 500),
    ("HC1500", "D_ST405_like_cluster1_n20_pairs6"): (6, 36),
    ("HC1700", "B1_mixedST_cluster25_n29_pairs8"): (8, 104),
    ("HC2200", "F_mixedST_cluster12_n24_pairs7"): (7, 70),
}

METRIC_COLUMNS = [
    "TP", "FP", "FN", "TN", "sensitivity", "specificity", "precision",
    "F1", "YoudenJ", "balanced_accuracy", "accuracy", "n_within", "n_between",
]


def cluster_number(group_id: str) -> str:
    m = re.search(r"cluster(\d+)", group_id)
    if not m:
        raise ValueError(f"Could not parse cluster number from {group_id}")
    return m.group(1)


def read_points(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str)
    required = {
        "hc_level", "group_id", "matrix_type", "comparison_id", "pair_type",
        "sample1", "sample2", "sample1_role", "sample2_role", "snp_distance",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Plotted-point table is missing columns: {sorted(missing)}")
    df["snp_distance"] = pd.to_numeric(df["snp_distance"], errors="raise").astype(int)
    return df


def select_final_points(df: pd.DataFrame) -> pd.DataFrame:
    parts = []
    for hc, group_id, _, _ in FINAL_GROUPS:
        part = df[(df["hc_level"] == hc) & (df["group_id"] == group_id)].copy()
        if part.empty:
            raise ValueError(f"Final group missing from plotted points: {hc}/{group_id}")
        parts.append(part)
    out = pd.concat(parts, ignore_index=True)

    allowed = {(h, g) for h, g, _, _ in FINAL_GROUPS}
    present = set(map(tuple, out[["hc_level", "group_id"]].drop_duplicates().to_numpy()))
    if present != allowed:
        raise AssertionError(f"Final-group filter mismatch. Present={present}; expected={allowed}")

    key = ["hc_level", "group_id", "matrix_type", "pair_type", "comparison_id"]
    dup_n = int(out.duplicated(key).sum())
    if dup_n:
        out = out.drop_duplicates(key, keep="first").copy()
    out.attrs["duplicates_removed"] = dup_n
    return out


def validate_pair_classes(df: pd.DataFrame) -> None:
    within = df[df["pair_type"] == "Within patient"]
    between = df[df["pair_type"] == "Between patients"]
    unexpected = set(df["pair_type"]) - {"Within patient", "Between patients"}
    if unexpected:
        raise AssertionError(f"Unexpected pair_type values: {sorted(unexpected)}")
    if not ((within["sample1_role"] == "index") & (within["sample2_role"] == "recurrent")).all():
        bad = within.loc[~((within["sample1_role"] == "index") & (within["sample2_role"] == "recurrent"))]
        raise AssertionError(f"Positive-class role validation failed for {len(bad)} rows")
    if not ((between["sample1_role"] == "recurrent_pair_index") & (between["sample2_role"] == "nonrecurrent_index")).all():
        bad = between.loc[~((between["sample1_role"] == "recurrent_pair_index") & (between["sample2_role"] == "nonrecurrent_index"))]
        raise AssertionError(f"Negative-class role validation failed for {len(bad)} rows")


def load_memberships(path: Path) -> dict[tuple[str, str], set[str]]:
    clusters = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    required = {"selected_hc_level", "cluster_id", "n_isolates", "n_retained_index_recurrent_pairs", "clean_ids"}
    missing = required - set(clusters.columns)
    if missing:
        raise ValueError(f"Cluster summary missing columns: {sorted(missing)}")
    memberships: dict[tuple[str, str], set[str]] = {}
    for hc, group_id, _, _ in FINAL_GROUPS:
        cid = cluster_number(group_id)
        hit = clusters[(clusters["selected_hc_level"] == hc) & (clusters["cluster_id"] == cid)]
        if len(hit) != 1:
            raise AssertionError(f"Expected one cluster-summary row for {hc}/{group_id}; found {len(hit)}")
        ids = {x for x in hit.iloc[0]["clean_ids"].split(";") if x}
        expected_n = int(hit.iloc[0]["n_isolates"])
        if len(ids) != expected_n:
            raise AssertionError(f"Membership count mismatch for {hc}/{group_id}: {len(ids)} != {expected_n}")
        memberships[(hc, group_id)] = ids

    keys = list(memberships)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            overlap = memberships[a] & memberships[b]
            if overlap:
                raise AssertionError(f"Final groups overlap: {a} and {b}: {sorted(overlap)[:10]}")
    return memberships


def validate_counts(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for hc, group_id, label, _ in FINAL_GROUPS:
        expected_pos, expected_neg = EXPECTED_COUNTS[(hc, group_id)]
        for matrix_type in ["Unmasked", "Gubbins-masked"]:
            sub = df[(df["hc_level"] == hc) & (df["group_id"] == group_id) & (df["matrix_type"] == matrix_type)]
            pos = int((sub["pair_type"] == "Within patient").sum())
            neg = int((sub["pair_type"] == "Between patients").sum())
            ok = pos == expected_pos and neg == expected_neg
            rows.append({
                "check_type": "group_comparison_count",
                "hc_level": hc,
                "group_id": group_id,
                "label": label,
                "matrix_type": matrix_type,
                "observed_positive": pos,
                "expected_positive": expected_pos,
                "observed_negative": neg,
                "expected_negative": expected_neg,
                "pass": ok,
                "details": "",
            })
            if not ok:
                raise AssertionError(f"Comparison-count mismatch for {hc}/{group_id}/{matrix_type}: {(pos, neg)} != {(expected_pos, expected_neg)}")
    return pd.DataFrame(rows)


def metric_rows(distances: np.ndarray, labels: np.ndarray) -> pd.DataFrame:
    if len(distances) == 0:
        raise ValueError("Cannot evaluate an empty dataset")
    max_t = int(distances.max())
    n_pos = int(labels.sum())
    n_neg = int((~labels).sum())
    rows = []
    for threshold in range(max_t + 1):
        pred = distances <= threshold
        tp = int(np.sum(pred & labels))
        fp = int(np.sum(pred & ~labels))
        fn = n_pos - tp
        tn = n_neg - fp
        sensitivity = tp / (tp + fn) if (tp + fn) else np.nan
        specificity = tn / (tn + fp) if (tn + fp) else np.nan
        precision = tp / (tp + fp) if (tp + fp) else np.nan
        f1 = (2 * tp / (2 * tp + fp + fn)) if (2 * tp + fp + fn) else np.nan
        youden = sensitivity + specificity - 1 if not (np.isnan(sensitivity) or np.isnan(specificity)) else np.nan
        bal = (sensitivity + specificity) / 2 if not (np.isnan(sensitivity) or np.isnan(specificity)) else np.nan
        accuracy = (tp + tn) / (n_pos + n_neg)
        rows.append({
            "threshold": threshold, "TP": tp, "FP": fp, "FN": fn, "TN": tn,
            "sensitivity": sensitivity, "specificity": specificity,
            "precision": precision, "F1": f1, "YoudenJ": youden,
            "balanced_accuracy": bal, "accuracy": accuracy,
            "n_within": n_pos, "n_between": n_neg,
        })
    return pd.DataFrame(rows)


def rebuild_cluster_specific(df: pd.DataFrame) -> pd.DataFrame:
    parts = []
    for hc, group_id, _, _ in FINAL_GROUPS:
        for matrix_type in ["Gubbins-masked", "Unmasked"]:
            sub = df[(df["hc_level"] == hc) & (df["group_id"] == group_id) & (df["matrix_type"] == matrix_type)].copy()
            perf = metric_rows(sub["snp_distance"].to_numpy(), (sub["pair_type"] == "Within patient").to_numpy())
            perf.insert(0, "matrix_type", matrix_type)
            perf.insert(0, "group_id", group_id)
            category = sub["group_category"].iloc[0]
            perf.insert(0, "group_category", category)
            perf.insert(0, "hc_level", hc)
            parts.append(perf)
    return pd.concat(parts, ignore_index=True)


def rebuild_global(df: pd.DataFrame) -> pd.DataFrame:
    parts = []
    scopes = {
        "selected_with_F": {(h, g) for h, g, _, _ in FINAL_GROUPS},
        "selected_without_F": {(h, g) for h, g, _, _ in FINAL_GROUPS if not (h == "HC2200" and g.startswith("F_mixedST"))},
    }
    for scope, groups in scopes.items():
        group_mask = pd.Series(False, index=df.index)
        for h, g in groups:
            group_mask |= (df["hc_level"] == h) & (df["group_id"] == g)
        for matrix_type in ["Gubbins-masked", "Unmasked"]:
            sub = df[group_mask & (df["matrix_type"] == matrix_type)].copy()
            perf = metric_rows(sub["snp_distance"].to_numpy(), (sub["pair_type"] == "Within patient").to_numpy())
            perf.insert(0, "matrix_type", matrix_type)
            perf.insert(0, "scope", scope)
            parts.append(perf)
    return pd.concat(parts, ignore_index=True)


def compare_frames(regenerated: pd.DataFrame, archived: pd.DataFrame, keys: list[str], label: str, atol: float = 1e-12) -> pd.DataFrame:
    regen = regenerated.copy()
    old = archived.copy()
    for c in keys:
        regen[c] = regen[c].astype(str)
        old[c] = old[c].astype(str)
    merged = old.merge(regen, on=keys, how="outer", suffixes=("_archived", "_regenerated"), indicator=True)
    checks = []
    if not (merged["_merge"] == "both").all():
        missing = merged[merged["_merge"] != "both"]
        raise AssertionError(f"{label}: key mismatch for {len(missing)} rows")
    for col in METRIC_COLUMNS:
        a = pd.to_numeric(merged[f"{col}_archived"], errors="coerce")
        b = pd.to_numeric(merged[f"{col}_regenerated"], errors="coerce")
        equal = np.isclose(a, b, rtol=0, atol=atol, equal_nan=True)
        max_diff = float(np.nanmax(np.abs(a - b))) if np.any(~(a.isna() & b.isna())) else 0.0
        checks.append({
            "check_type": "archived_metric_comparison",
            "dataset": label,
            "metric": col,
            "pass": bool(equal.all()),
            "n_rows": len(merged),
            "n_mismatch": int((~equal).sum()),
            "max_absolute_difference": max_diff,
            "details": "",
        })
        if not equal.all():
            raise AssertionError(f"{label}: metric {col} differs in {(~equal).sum()} rows; max diff={max_diff}")
    return pd.DataFrame(checks)


def optimal_threshold(perf: pd.DataFrame, metric: str) -> pd.Series:
    max_val = perf[metric].max(skipna=True)
    return perf[np.isclose(perf[metric], max_val, rtol=0, atol=1e-12, equal_nan=False)].sort_values("threshold").iloc[0]


def build_manifest(points: pd.DataFrame, memberships: dict[tuple[str, str], set[str]], clusters_path: Path, refs_path: Path) -> pd.DataFrame:
    clusters = pd.read_csv(clusters_path, sep="\t", dtype=str).fillna("")
    refs = pd.read_csv(refs_path, sep="\t", dtype=str).fillna("")
    rows = []
    for hc, group_id, label, expected_ref in FINAL_GROUPS:
        cid = cluster_number(group_id)
        crow = clusters[(clusters["selected_hc_level"] == hc) & (clusters["cluster_id"] == cid)].iloc[0]
        rrow = refs[(refs["hc_level"] == hc) & (refs["group_id"] == group_id)]
        if len(rrow) != 1:
            raise AssertionError(f"Expected one reference row for {hc}/{group_id}; found {len(rrow)}")
        rrow = rrow.iloc[0]
        ref_clean = re.search(r"(MB\d+|CR\d+)", rrow["selected_sample"])
        ref_clean = ref_clean.group(1) if ref_clean else rrow["selected_sample"]
        if ref_clean != expected_ref:
            raise AssertionError(f"Reference mismatch for {hc}/{group_id}: {ref_clean} != {expected_ref}")
        masked = points[(points["hc_level"] == hc) & (points["group_id"] == group_id) & (points["matrix_type"] == "Gubbins-masked")]
        pos = int((masked["pair_type"] == "Within patient").sum())
        neg = int((masked["pair_type"] == "Between patients").sum())
        rows.append({
            "hc_level": hc,
            "group_id": group_id,
            "clean_group_label": label,
            "cluster_id": cid,
            "n_isolates": int(crow["n_isolates"]),
            "n_retained_patient_records": int(crow["n_retained_index_recurrent_pairs"]),
            "n_positive_comparisons": pos,
            "n_negative_comparisons": neg,
            "selected_reference": ref_clean,
            "assembly_rank": rrow["selected_quality_rank"],
            "included_selected_with_F": "YES",
            "included_selected_without_F": "NO" if hc == "HC2200" and group_id.startswith("F_mixedST") else "YES",
        })
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--points", default="/mnt/data/all_hiercc_groups_all_plotted_points.tsv")
    ap.add_argument("--clusters", default="/mnt/data/clusters_at_selected_hc_levels.tsv")
    ap.add_argument("--references", default="/mnt/data/hiercc_reference_selection_summary_all_HC.tsv")
    ap.add_argument("--archived-global", default="/mnt/data/final_selected_global_threshold_evaluation_all_thresholds.tsv")
    ap.add_argument("--archived-cluster", default="/mnt/data/final_selected_cluster_specific_threshold_evaluation_all_thresholds.tsv")
    ap.add_argument("--outdir", default="/mnt/data")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    checks = []

    raw = read_points(Path(args.points))
    selected = select_final_points(raw)
    validate_pair_classes(selected)
    memberships = load_memberships(Path(args.clusters))
    count_checks = validate_counts(selected)
    checks.append(count_checks)

    checks.append(pd.DataFrame([{
        "check_type": "group_membership_overlap",
        "pass": True,
        "details": "The seven final groups were mutually exclusive in clusters_at_selected_hc_levels.tsv.",
    }, {
        "check_type": "duplicate_pair_rows",
        "pass": True,
        "details": f"Duplicate rows removed from the selected plotted-point table: {selected.attrs.get('duplicates_removed', 0)}.",
    }, {
        "check_type": "pair_class_roles",
        "pass": True,
        "details": "Within-patient rows were index/recurrent; between-patient rows were recurrent-pair-index/nonrecurrent-isolate comparisons.",
    }]))

    regenerated_cluster = rebuild_cluster_specific(selected)
    regenerated_global = rebuild_global(selected)
    regenerated_cluster.to_csv(outdir / "regenerated_cluster_specific_threshold_evaluation_v3.4.5.tsv", sep="\t", index=False)
    regenerated_global.to_csv(outdir / "regenerated_global_threshold_evaluation_v3.4.5.tsv", sep="\t", index=False)

    archived_global = pd.read_csv(args.archived_global, sep="\t")
    archived_cluster = pd.read_csv(args.archived_cluster, sep="\t")
    checks.append(compare_frames(regenerated_global, archived_global, ["scope", "matrix_type", "threshold"], "global"))

    # The archived cluster table contains exploratory nested groups; compare only the seven final groups.
    keep = pd.Series(False, index=archived_cluster.index)
    for h, gid, _, _ in FINAL_GROUPS:
        keep |= (archived_cluster["hc_level"] == h) & (archived_cluster["group_id"] == gid)
    archived_cluster_final = archived_cluster[keep].copy()
    checks.append(compare_frames(regenerated_cluster, archived_cluster_final, ["hc_level", "group_category", "group_id", "matrix_type", "threshold"], "cluster_specific_final_seven"))

    manifest = build_manifest(selected, memberships, Path(args.clusters), Path(args.references))
    manifest.to_csv(outdir / "final_nonredundant_group_manifest_v3.4.5.tsv", sep="\t", index=False)

    # Key expected pooled counts and masked optima.
    for scope, expected_pos, expected_neg in [("selected_with_F", 124, 3277), ("selected_without_F", 117, 3207)]:
        perf = regenerated_global[(regenerated_global["scope"] == scope) & (regenerated_global["matrix_type"] == "Gubbins-masked")]
        f = optimal_threshold(perf, "F1")
        y = optimal_threshold(perf, "YoudenJ")
        ok = int(f["n_within"]) == expected_pos and int(f["n_between"]) == expected_neg and int(f["threshold"]) == 36 and int(y["threshold"]) == 48
        checks.append(pd.DataFrame([{
            "check_type": "global_masked_optimum",
            "scope": scope,
            "observed_positive": int(f["n_within"]),
            "expected_positive": expected_pos,
            "observed_negative": int(f["n_between"]),
            "expected_negative": expected_neg,
            "f1_optimal_threshold": int(f["threshold"]),
            "youden_optimal_threshold": int(y["threshold"]),
            "pass": ok,
            "details": "Lowest-threshold tie rule applied.",
        }]))
        if not ok:
            raise AssertionError(f"Unexpected global optimum/counts for {scope}")

    check_df = pd.concat(checks, ignore_index=True, sort=False)
    check_df.to_csv(outdir / "threshold_reproducibility_check_v3.4.5.tsv", sep="\t", index=False)

    print("PASS: final seven groups filtered before pooling")
    print("PASS: final group memberships are mutually exclusive")
    print("PASS: positive/negative comparison classes and counts verified")
    print("PASS: regenerated global and cluster-specific outputs match archived files")
    print(outdir / "final_nonredundant_group_manifest_v3.4.5.tsv")
    print(outdir / "threshold_reproducibility_check_v3.4.5.tsv")


if __name__ == "__main__":
    main()
