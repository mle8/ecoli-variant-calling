#!/usr/bin/env python3
"""
Summarize ALL HierCC groups so you can inspect/select groups yourself.

Inputs:
  --hiercc    remapped pHierCC output, e.g. cgMLST95_HierCC.with_original_ids.tsv
  --eval      HCCeval TSV output, e.g. cgMLST95_HierCC_eval.tsv
  --metadata  metadata TSV with id/full_id/record_id/first_serial/sequence_type/phylogroup

What it exports:
  1) hcc_silhouette.tsv
  2) hcc_nmi_matrix.tsv
  3) hcc_nmi_long.tsv
  4) group_summary_all_hc_levels.tsv
     - one row per HC level per cluster
     - includes nearest silhouette, NMI support, ST/phylogroup composition, pair support
  5) group_summary_n_ge_10.tsv
  6) group_summary_n_ge_20.tsv
  7) group_membership_long.tsv
     - one row per sample per HC level
     - optional; can be large
  8) inspect_candidate_groups.tsv
     - groups ranked for manual inspection, not selected automatically

Notes:
  - HCCeval often outputs silhouette/NMI at 100-allele increments only.
  - For HC levels not directly evaluated by HCCeval, nearest evaluated HC level is used.
  - The script does NOT choose final groups. It only summarizes evidence.
"""

import argparse
import csv
import re
from pathlib import Path

import pandas as pd


def hc_to_int(x):
    m = re.search(r"(\d+)", str(x))
    return int(m.group(1)) if m else None


def sort_hc_cols(cols):
    return sorted(cols, key=lambda c: hc_to_int(c) if hc_to_int(c) is not None else -1)


def parse_hcceval(eval_tsv):
    """
    Parse HCCeval's mixed-format TSV:
      #Silhouette HC0 value
      #Silhouette HC100 value
      ...
      #NMI HC0 HC100 ...
      HC0 value value ...
      HC100 value value ...
    """
    sil_rows = []
    nmi_header = None
    nmi_rows = []

    with open(eval_tsv, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        in_nmi = False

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
                            "silhouette": float(row[2])
                        })
                    except ValueError:
                        pass
                continue

            if first == "#NMI":
                nmi_header = [x.strip() for x in row[1:] if x.strip()]
                in_nmi = True
                continue

            if in_nmi and nmi_header is not None:
                from_hc = first
                values = row[1:1 + len(nmi_header)]
                rec = {"hc_level": from_hc}
                for to_hc, value in zip(nmi_header, values):
                    try:
                        rec[to_hc] = float(value)
                    except ValueError:
                        rec[to_hc] = pd.NA
                nmi_rows.append(rec)

    if not sil_rows:
        raise SystemExit(f"ERROR: no #Silhouette rows found in {eval_tsv}")

    silhouette = pd.DataFrame(sil_rows).sort_values("hc_distance").reset_index(drop=True)
    nmi_wide = pd.DataFrame(nmi_rows)

    if not nmi_wide.empty:
        nmi_long = nmi_wide.melt(id_vars="hc_level", var_name="hc_to", value_name="nmi")
        nmi_long = nmi_long.rename(columns={"hc_level": "hc_from"})
    else:
        nmi_long = pd.DataFrame(columns=["hc_from", "hc_to", "nmi"])

    return silhouette, nmi_wide, nmi_long


def nearest_eval_hc(hc_level, eval_levels):
    target = hc_to_int(hc_level)
    if target is None or not eval_levels:
        return None
    return min(eval_levels, key=lambda x: abs((hc_to_int(x) or 0) - target))


def silhouette_for_hc(hc_level, silhouette):
    eval_levels = silhouette["hc_level"].tolist()
    nearest = nearest_eval_hc(hc_level, eval_levels)
    if nearest is None:
        return "", "", ""
    row = silhouette.loc[silhouette["hc_level"] == nearest].iloc[0]
    delta = abs((hc_to_int(hc_level) or 0) - (hc_to_int(nearest) or 0))
    return nearest, delta, float(row["silhouette"])


def nmi_lookup(nmi_wide, hc_from, hc_to):
    if nmi_wide.empty or not hc_from or not hc_to:
        return ""
    if "hc_level" not in nmi_wide.columns:
        return ""
    if hc_to not in nmi_wide.columns:
        return ""
    hit = nmi_wide.loc[nmi_wide["hc_level"] == hc_from, hc_to]
    if hit.empty:
        return ""
    value = hit.iloc[0]
    if pd.isna(value):
        return ""
    return float(value)


def label_silhouette(v):
    if v == "" or pd.isna(v):
        return "not_available"
    v = float(v)
    if v >= 0.75:
        return "high"
    if v >= 0.60:
        return "moderate"
    if v > 0:
        return "low"
    return "collapsed_or_single_cluster"


def label_nmi(v):
    if v == "" or pd.isna(v):
        return "not_available"
    v = float(v)
    if v >= 0.90:
        return "very_high"
    if v >= 0.75:
        return "high"
    if v >= 0.50:
        return "moderate"
    return "low"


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

    temp = df[["record_id", "first_serial"]].copy()
    temp = temp.dropna()
    temp = temp[(temp["record_id"].astype(str) != "") & (temp["first_serial"].astype(str) != "")]

    if temp.empty:
        return 0

    n = 0
    for _, g in temp.groupby("record_id"):
        vals = set(g["first_serial"].astype(str))
        has_index = bool(vals & {"0", "0.0"})
        has_recur = bool(vals & {"1", "1.0"})
        if has_index and has_recur:
            n += 1
    return n


def merge_metadata(hiercc, metadata):
    """
    Merge metadata if needed. Works with:
      HierCC original_id -> metadata full_id
      HierCC clean_id    -> metadata id
    """
    if metadata is None:
        return hiercc

    df = hiercc.copy()
    meta = metadata.copy()

    for col in ["id", "full_id", "record_id", "first_serial", "sequence_type", "phylogroup"]:
        if col not in meta.columns:
            meta[col] = ""

    merged = df.merge(meta, left_on="original_id", right_on="full_id", how="left", suffixes=("", "_meta"))

    # Determine rows where metadata merge failed.
    id_meta_col = "id_meta" if "id_meta" in merged.columns else "id"
    missing = merged[id_meta_col].isna() if id_meta_col in merged.columns else pd.Series([True] * len(merged))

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
                merged[col] = merged[col].where(merged[col].notna() & (merged[col].astype(str) != ""), merged[meta_col])
            else:
                merged[col] = merged[meta_col]

    drop_cols = [c for c in merged.columns if c.endswith("_meta")]
    return merged.drop(columns=drop_cols, errors="ignore")


def summarize_all_groups(df, hc_levels, silhouette, nmi_wide, min_size, nmi_refs):
    rows = []
    eval_levels = silhouette["hc_level"].tolist()

    for hc in hc_levels:
        if hc not in df.columns:
            continue

        eval_hc, eval_delta, sil = silhouette_for_hc(hc, silhouette)
        nmi_eval_hc = nearest_eval_hc(hc, nmi_wide["hc_level"].tolist()) if not nmi_wide.empty else ""

        for cluster_id, g in df.groupby(hc, dropna=False):
            n = len(g)
            if n < min_size:
                continue

            dom_st, dom_st_n, dom_st_pct = dominant(g["sequence_type"] if "sequence_type" in g.columns else pd.Series(dtype=str), n)
            dom_phy, dom_phy_n, dom_phy_pct = dominant(g["phylogroup"] if "phylogroup" in g.columns else pd.Series(dtype=str), n)

            rec = {
                "hc_level": hc,
                "hc_distance": hc_to_int(hc),
                "cluster_id": str(cluster_id),
                "n_isolates": n,
                "n_retained_index_recurrent_pairs": retained_pair_count(g),
                "hcc_eval_level_used": eval_hc,
                "hcc_eval_distance_from_hc": eval_delta,
                "silhouette": sil,
                "silhouette_support": label_silhouette(sil),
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
            }

            for ref in nmi_refs:
                val = nmi_lookup(nmi_wide, nmi_eval_hc, ref)
                rec[f"nmi_to_{ref}"] = val
                rec[f"nmi_to_{ref}_support"] = label_nmi(val)

            rows.append(rec)

    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(["hc_distance", "n_isolates"], ascending=[True, False])
    return out


def make_membership_long(df, hc_levels):
    keep_meta = [
        "original_id", "clean_id", "ST_id", "id", "full_id",
        "record_id", "first_serial", "sequence_type", "phylogroup"
    ]
    keep_meta = [c for c in keep_meta if c in df.columns]

    parts = []
    for hc in hc_levels:
        if hc not in df.columns:
            continue
        tmp = df[keep_meta + [hc]].copy()
        tmp.insert(0, "hc_level", hc)
        tmp.insert(1, "hc_distance", hc_to_int(hc))
        tmp = tmp.rename(columns={hc: "cluster_id"})
        parts.append(tmp)

    if not parts:
        return pd.DataFrame()
    return pd.concat(parts, ignore_index=True)


def main():
    ap = argparse.ArgumentParser(description="Export summaries for ALL HierCC groups for manual inspection.")
    ap.add_argument("--hiercc", required=True, help="Remapped pHierCC output with original IDs")
    ap.add_argument("--eval", required=True, help="HCCeval TSV")
    ap.add_argument("--metadata", default=None, help="Metadata TSV; optional if HierCC already has metadata")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--panel", default=None, help="Panel label, e.g. cgMLST95")
    ap.add_argument("--min-size", type=int, default=1, help="Minimum group size for full summary; default 1")
    ap.add_argument("--membership-long", action="store_true", help="Also write one-row-per-sample-per-HC-level file")
    ap.add_argument(
        "--hc-mode",
        choices=["all", "eval_only", "every100", "selected"],
        default="all",
        help=(
            "Which HC levels to summarize. all=all HC columns in HierCC; "
            "eval_only=HCCeval levels only; every100=HC0,HC100,...; "
            "selected=common levels plus levels listed by --extra-levels."
        ),
    )
    ap.add_argument(
        "--extra-levels",
        default="HC400,HC1500,HC1600,HC1700,HC1734,HC2000,HC2200,HC2206,HC2217,HC2264,HC2275,HC2350,HC2443,HC2447",
        help="Comma-separated HC levels added when --hc-mode selected, also used if present for convenience.",
    )
    ap.add_argument(
        "--nmi-refs",
        default="HC400,HC1500,HC2000",
        help="Comma-separated reference HC levels for NMI columns.",
    )
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    panel = args.panel or Path(args.hiercc).stem

    silhouette, nmi_wide, nmi_long = parse_hcceval(args.eval)
    hiercc = pd.read_csv(args.hiercc, sep="\t", dtype=str)
    metadata = pd.read_csv(args.metadata, sep="\t", dtype=str) if args.metadata else None
    df = merge_metadata(hiercc, metadata)

    hc_cols_all = sort_hc_cols([c for c in df.columns if re.fullmatch(r"HC\d+", str(c))])
    eval_hc_levels = sort_hc_cols(silhouette["hc_level"].tolist())
    every100 = [hc for hc in hc_cols_all if (hc_to_int(hc) or 0) % 100 == 0]
    extra = [x.strip() for x in args.extra_levels.split(",") if x.strip()]
    common = [
        "HC20", "HC50", "HC100", "HC200", "HC400", "HC800",
        "HC1100", "HC1500", "HC1600", "HC1700", "HC2000",
        "HC2200", "HC2206", "HC2217", "HC2264", "HC2275",
        "HC2350", "HC2443", "HC2447"
    ]

    if args.hc_mode == "all":
        hc_levels = hc_cols_all
    elif args.hc_mode == "eval_only":
        hc_levels = [h for h in eval_hc_levels if h in hc_cols_all]
    elif args.hc_mode == "every100":
        hc_levels = every100
    else:
        hc_levels = sort_hc_cols([h for h in set(common + extra) if h in hc_cols_all])

    nmi_refs = [x.strip() for x in args.nmi_refs.split(",") if x.strip()]

    # Write parsed HCCeval.
    silhouette.to_csv(outdir / "hcc_silhouette.tsv", sep="\t", index=False)
    nmi_wide.to_csv(outdir / "hcc_nmi_matrix.tsv", sep="\t", index=False)
    nmi_long.to_csv(outdir / "hcc_nmi_long.tsv", sep="\t", index=False)

    # Write all summaries.
    summary = summarize_all_groups(df, hc_levels, silhouette, nmi_wide, args.min_size, nmi_refs)
    summary.insert(0, "panel", panel)
    summary.to_csv(outdir / "group_summary_all_hc_levels.tsv", sep="\t", index=False)

    # Convenience filtered views.
    if not summary.empty:
        summary[summary["n_isolates"] >= 2].to_csv(outdir / "group_summary_n_ge_2.tsv", sep="\t", index=False)
        summary[summary["n_isolates"] >= 10].to_csv(outdir / "group_summary_n_ge_10.tsv", sep="\t", index=False)
        summary[summary["n_isolates"] >= 20].to_csv(outdir / "group_summary_n_ge_20.tsv", sep="\t", index=False)

        # Candidate groups for manual inspection: size >=20 OR pair support >=5.
        candidates = summary[
            (summary["n_isolates"] >= 20) |
            (summary["n_retained_index_recurrent_pairs"] >= 5)
        ].copy()

        # Sort by usefully interpretable groups first.
        candidates["sort_sil"] = pd.to_numeric(candidates["silhouette"], errors="coerce").fillna(-1)
        candidates["sort_phy"] = pd.to_numeric(candidates["dominant_phylogroup_pct"], errors="coerce").fillna(0)
        candidates["sort_pairs"] = pd.to_numeric(candidates["n_retained_index_recurrent_pairs"], errors="coerce").fillna(0)
        candidates = candidates.sort_values(
            ["sort_pairs", "sort_sil", "sort_phy", "n_isolates"],
            ascending=[False, False, False, False],
        ).drop(columns=["sort_sil", "sort_phy", "sort_pairs"])
        candidates.to_csv(outdir / "inspect_candidate_groups.tsv", sep="\t", index=False)

    if args.membership_long:
        membership = make_membership_long(df, hc_levels)
        membership.insert(0, "panel", panel)
        membership.to_csv(outdir / "group_membership_long.tsv", sep="\t", index=False)

    # Write README.
    readme = f"""# HierCC all-group summary: {panel}

This output is for manual group inspection/selection.

Input HierCC: {args.hiercc}
Input HCCeval: {args.eval}
Metadata: {args.metadata}
HC mode: {args.hc_mode}
Minimum group size in full summary: {args.min_size}
Number of HC levels summarized: {len(hc_levels)}
Number of groups summarized: {len(summary)}

Important files:
- group_summary_all_hc_levels.tsv: every summarized group at every summarized HC level.
- group_summary_n_ge_20.tsv: quick view of groups large enough for possible analysis.
- inspect_candidate_groups.tsv: groups with n>=20 or retained-pair support>=5, ranked for manual inspection.
- hcc_silhouette.tsv: parsed HCCeval silhouette values.
- hcc_nmi_matrix.tsv / hcc_nmi_long.tsv: parsed HCCeval NMI output.
- group_membership_long.tsv: one row per isolate per HC level, only written if --membership-long is used.

For non-100 HC levels, the nearest HCCeval level is used for silhouette/NMI support.
The column hcc_eval_distance_from_hc tells you how far away the evaluated level was.
"""
    (outdir / "README.md").write_text(readme, encoding="utf-8")

    print("Done.")
    print(f"Panel: {panel}")
    print(f"Rows in HierCC: {len(df)}")
    print(f"HC levels summarized: {len(hc_levels)}")
    print(f"Group rows summarized: {len(summary)}")
    print(f"Output directory: {outdir}")
    print("Main files:")
    print(outdir / "group_summary_all_hc_levels.tsv")
    print(outdir / "inspect_candidate_groups.tsv")
    print(outdir / "group_summary_n_ge_20.tsv")


if __name__ == "__main__":
    main()
