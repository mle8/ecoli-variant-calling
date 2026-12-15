#!/usr/bin/env python3
"""Compare grouping schemes (e.g. single-linkage SLV vs exact ST + Mash gate).

For every isolate pair analysed in two schemes: unmasked and gubbins-masked SNP distance in
each, and the difference. Different schemes usually mean different references (an SLV group
spanning ST10/ST744/ST167 uses one reference; the ST scheme uses one per ST), so the
difference is the reference/recombination-context effect on the same pair.

Outputs in <out>/scheme_comparison/:
  membership.tsv        isolate -> group, reference, analysed? in every scheme
  pair_distances.tsv    pair x scheme distances (wide) + differences
  summary_by_group.tsv  per (scheme-A group, scheme-B group): n pairs, median/mean |diff|, Spearman
  scheme_comparison.xlsx
"""
import argparse, itertools, os, warnings
import pandas as pd

warnings.filterwarnings("ignore")


def rd(p):
    try:
        return pd.read_csv(p, sep="\t", dtype=str)
    except (OSError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--schemes", nargs="+", required=True, help="scheme directory names under <out>/schemes")
    a = ap.parse_args()
    R = f"{a.out}/scheme_comparison"; os.makedirs(R, exist_ok=True)
    names = a.schemes
    mem, dist = [], {}
    for n in names:
        S = f"{a.out}/schemes/{n}"
        gm = rd(f"{S}/groups/group_members.tsv")
        refs = rd(f"{S}/groups/group_summary.tsv")
        gated = rd(f"{S}/groups/mash_gated_out.tsv")
        kept = set(refs.loc[refs["kept"] == "1", "group"]) if not refs.empty else set()
        gset = set(gated["sample"]) if not gated.empty else set()
        al = rd(f"{S}/results/aln_stats.tsv")  # in_alignment=0: > max masked fraction (e.g. too divergent from the reference)
        inaln = None if al.empty or "group" not in al else \
            {(g, x) for g, x, v in zip(al["group"], al["sample"], al["in_alignment"]) if v == "1"}
        if not gm.empty:
            ref = dict(zip(refs["group"], refs["reference"])) if not refs.empty else {}
            for _, r in gm.iterrows():
                mem.append({"scheme": n, "sample": r["sample"], "ST": r["ST"], "role": r["role"], "group": r["group"],
                            "reference": ref.get(r["group"], ""),
                            "analysed": int(r["group"] in kept and r["sample"] not in gset and r["has_ont_reads"] == "1"
                                                and (inaln is None or (r["group"], r["sample"]) in inaln)),
                            "mash_gated_out": int(r["sample"] in gset)})
        cd = rd(f"{S}/results/st_cohort_distances.tsv")
        if not cd.empty:
            cd["key"] = [tuple(sorted(x)) for x in zip(cd["sample1"], cd["sample2"])]
            dist[n] = {r["key"]: r for r in cd.to_dict("records")}
    M = pd.DataFrame(mem)
    if not M.empty:
        wide = M.pivot_table(index=["sample", "ST", "role"], columns="scheme",
                             values=["group", "reference", "analysed"], aggfunc="first")
        wide.columns = [f"{v}_{s}" for v, s in wide.columns]
        wide = wide.reset_index()
    else:
        wide = pd.DataFrame()

    keys = set().union(*[set(d) for d in dist.values()]) if dist else set()
    rows = []
    for k in keys:
        row = {"sample1": k[0], "sample2": k[1]}
        for n, d in dist.items():
            if k in d:
                r = d[k]
                row[f"group_{n}"] = r["st_group"]; row[f"unmasked_{n}"] = float(r["unmasked"])
                row[f"masked_{n}"] = float(r["masked"]) if pd.notna(r.get("masked")) else None
                row["pair_type"] = r.get("pair_type", ""); row["role1"] = r.get("role1", ""); row["role2"] = r.get("role2", "")
        rows.append(row)
    P = pd.DataFrame(rows)
    summ = []
    for x, y in itertools.combinations(names, 2):
        if P.empty or f"unmasked_{x}" not in P or f"unmasked_{y}" not in P:
            continue
        for mt in ("unmasked", "masked"):
            P[f"{mt}_diff_{y}_minus_{x}"] = P[f"{mt}_{y}"] - P[f"{mt}_{x}"]
        both = P.dropna(subset=[f"unmasked_{x}", f"unmasked_{y}"])
        from scipy.stats import spearmanr
        for (gx, gy), z in both.groupby([f"group_{x}", f"group_{y}"]):
            r_ = {"scheme_a": x, "scheme_b": y, "group_a": gx, "group_b": gy, "n_pairs": len(z),
                  "n_within_patient": int((z["pair_type"] == "Within patient").sum())}
            for mt in ("unmasked", "masked"):
                dd = z[f"{mt}_diff_{y}_minus_{x}"].dropna()
                r_[f"{mt}_median_diff_b_minus_a"] = dd.median() if len(dd) else None
                r_[f"{mt}_median_abs_diff"] = dd.abs().median() if len(dd) else None
                r_[f"{mt}_spearman"] = spearmanr(z[f"{mt}_{x}"], z[f"{mt}_{y}"]).correlation if len(z) > 2 else None
            summ.append(r_)
    S_ = pd.DataFrame(summ)
    wide.to_csv(f"{R}/membership.tsv", sep="\t", index=False)
    P.to_csv(f"{R}/pair_distances.tsv", sep="\t", index=False)
    S_.to_csv(f"{R}/summary_by_group.tsv", sep="\t", index=False)
    with pd.ExcelWriter(f"{R}/scheme_comparison.xlsx") as xw:
        for n, df in (("summary_by_group", S_), ("membership", wide), ("pair_distances", P)):
            df.head(1_000_000).to_excel(xw, sheet_name=n, index=False)
    print(f"schemes {names}: {len(P)} isolate pairs; {len(S_)} group-to-group comparisons")


if __name__ == "__main__":
    main()
