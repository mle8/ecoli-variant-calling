#!/usr/bin/env python3
"""Within- vs between-patient SNP distances and SNP cutoffs per grouping scheme.

Comparison classes (every scheme, every group):
  within        designated index-recurrent pair (pairs.tsv after the ST/allele-profile filter)
  between       designated index isolate vs index non-recurrent isolate ("control") of another
                patient, same group                        (used for cutoffs)
  between_all   any other between-patient comparison in the group (reported, sensitivity only)
  same_patient  other same-patient comparisons (e.g. different-ST reinfection isolates): excluded
Patient = record_id (a recurrent isolate also inherits its index isolate's record).

Distance measures used for within/between and cutoffs (identical method for both classes):
  unmasked, masked        re-genotyped cohort alignment, without / with Gubbins
  parsnp_unmasked, parsnp_phipack, parsnp_gubbins   parsnp core alignment (if parsnp/ exists)
pruned10 (MINTyper rule) is only a recombination surrogate for the designated pairs (direct
dviONT calls, raw vs pruned10) -> pair_methods.tsv; it is never used for cutoffs.

Eligibility for cutoffs: >= --min-isolates isolates and >= --min-pairs within-patient pairs.
Pooled ("global") sets: all eligible groups of a scheme (groups are disjoint within a scheme);
plus "hc_nonredundant" = typing/nonredundant_hc_groups.tsv (non-redundant HierCC set).

Cutoffs: every integer c (d <= c called "same strain"); F1-optimal (primary) and Youden-optimal
(secondary), ties -> lowest c. Patient-cluster bootstrap (resample index patients) -> 95% CIs.
Global vs group-specific; leave-one-group-out transportability; fixed cutoffs.

Outputs (<out>/): comparisons.tsv.gz, group_stats.tsv, cutoff_curves.tsv.gz, cutoffs.tsv,
global_vs_group.tsv, fixed_cutoffs.tsv, scheme_summary.tsv, pair_methods.tsv, fidelity.tsv,
thresholds.xlsx
"""
import argparse, glob, os
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

SCHEMES = ["st", "slv", "hc400", "hc1500", "hc1700", "hc2000", "hc2200", "poppunk"]
FIXED = [2, 5, 10, 15, 20, 30, 36, 48]


def rd(p, **kw):
    return pd.read_csv(p, sep="\t", dtype=str, **kw)


def key(a, b):
    return "|".join(sorted((a, b)))


# ---------------------------------------------------------------- cutoff metrics
def curve(pos, neg, cmax=None):
    pos = np.asarray(pos, float); neg = np.asarray(neg, float)
    P, N = len(pos), len(neg)
    if cmax is None:
        cmax = int(max(pos.max() if P else 0, 1)) + 1
    c = np.arange(0, cmax + 1)
    TP = np.searchsorted(np.sort(pos), c, side="right").astype(float)
    FP = np.searchsorted(np.sort(neg), c, side="right").astype(float)
    return c, metrics(TP, FP, P, N)


def metrics(TP, FP, P, N):
    FN, TN = P - TP, N - FP
    with np.errstate(divide="ignore", invalid="ignore"):
        sens = np.where(P > 0, TP / P, np.nan)
        spec = np.where(N > 0, TN / N, np.nan)
        prec = np.where(TP + FP > 0, TP / (TP + FP), np.nan)
        f1 = np.where(2 * TP + FP + FN > 0, 2 * TP / (2 * TP + FP + FN), np.nan)
    return dict(TP=TP, FP=FP, FN=FN, TN=TN, sensitivity=sens, specificity=spec, precision=prec,
                F1=f1, youden=sens + spec - 1, FDR=1 - prec)


def best(c, m, what):
    v = np.nan_to_num(m[what], nan=-1)
    i = int(np.argmax(v))                      # first max -> lowest cutoff
    return int(c[i]), i


def auc(pos, neg):
    if not len(pos) or not len(neg):
        return np.nan
    return mannwhitneyu(neg, pos, alternative="two-sided").statistic / (len(pos) * len(neg))


def bootstrap(df, measure, B, rng, cmax):
    """patient-cluster bootstrap of the F1- and Youden-optimal cutoff and F1 at the optimum"""
    d = df[["cluster", "class", measure]].dropna()
    cl = d["cluster"].astype("category")
    K = len(cl.cat.categories)
    if K < 3:
        return None
    c = np.arange(0, cmax + 1)
    Pk = np.zeros((K, len(c))); Nk = np.zeros((K, len(c))); pt = np.zeros(K); nt = np.zeros(K)
    codes = cl.cat.codes.values
    for k in range(K):
        sub = d[codes == k]
        p = np.sort(sub.loc[sub["class"] == "within", measure].astype(float).values)
        n = np.sort(sub.loc[sub["class"] == "between", measure].astype(float).values)
        Pk[k] = np.searchsorted(p, c, side="right"); Nk[k] = np.searchsorted(n, c, side="right")
        pt[k], nt[k] = len(p), len(n)
    W = rng.multinomial(K, np.full(K, 1 / K), size=B).astype(float)
    TP, FP, P, N = W @ Pk, W @ Nk, (W @ pt)[:, None], (W @ nt)[:, None]
    m = metrics(TP, FP, P, N)
    f1 = np.nan_to_num(m["F1"], nan=-1); yj = np.nan_to_num(m["youden"], nan=-2)
    i_f, i_y = f1.argmax(1), yj.argmax(1)
    ok = (P[:, 0] > 0) & (N[:, 0] > 0)
    q = lambda x: (np.percentile(x[ok], 2.5), np.percentile(x[ok], 97.5)) if ok.sum() > 10 else (np.nan, np.nan)
    return dict(f1_cut_ci=q(c[i_f].astype(float)), f1_ci=q(f1[np.arange(B), i_f]),
                youden_cut_ci=q(c[i_y].astype(float)), youden_ci=q(yj[np.arange(B), i_y]))


def evaluate(df, measure, label, B, rng):
    d = df.dropna(subset=[measure])
    pos = d.loc[d["class"] == "within", measure].astype(float).values
    neg = d.loc[d["class"] == "between", measure].astype(float).values
    if len(pos) == 0 or len(neg) == 0:
        return None, None
    c, m = curve(pos, neg)
    cf, i = best(c, m, "F1"); cy, j = best(c, m, "youden")
    spec99 = c[np.nan_to_num(m["specificity"], nan=0) >= 0.99]
    row = dict(label, measure=measure, n_within=len(pos), n_between=len(neg),
               n_patients=d.loc[d["class"].isin(["within", "between"]), "cluster"].nunique(),
               within_median=np.median(pos), within_iqr=f"{np.percentile(pos, 25):g}-{np.percentile(pos, 75):g}",
               within_max=pos.max(), between_median=np.median(neg),
               between_iqr=f"{np.percentile(neg, 25):g}-{np.percentile(neg, 75):g}", between_min=neg.min(),
               AUC=round(auc(pos, neg), 4),
               f1_cutoff=cf, f1=round(m["F1"][i], 4), f1_sens=round(m["sensitivity"][i], 4), f1_spec=round(m["specificity"][i], 4),
               f1_precision=round(m["precision"][i], 4),
               youden_cutoff=cy, youden=round(m["youden"][j], 4), youden_sens=round(m["sensitivity"][j], 4),
               youden_spec=round(m["specificity"][j], 4),
               rule_in_cutoff_spec99=int(spec99.max()) if len(spec99) else "",
               within_p95=np.percentile(pos, 95), between_p01=np.percentile(neg, 1))
    if B:
        bs = bootstrap(d, measure, B, rng, int(c.max()))
        if bs:
            for k, (lo, hi) in bs.items():
                row[f"{k}_lo"], row[f"{k}_hi"] = round(lo, 4), round(hi, 4)
    cur = pd.DataFrame({"cutoff": c, **{k: v for k, v in m.items()}})
    for k, v in label.items():
        cur[k] = v
    cur["measure"] = measure
    return row, cur


def at_cutoff(df, measure, cut):
    d = df.dropna(subset=[measure])
    pos = d.loc[d["class"] == "within", measure].astype(float).values
    neg = d.loc[d["class"] == "between", measure].astype(float).values
    TP, FP = float((pos <= cut).sum()), float((neg <= cut).sum())
    m = metrics(np.array([TP]), np.array([FP]), len(pos), len(neg))
    return {k: (float(v[0]) if np.ndim(v) else v) for k, v in m.items()} | dict(n_within=len(pos), n_between=len(neg))


# ---------------------------------------------------------------- data
def load(res, pruned_files, exclude=(), patient_map=None, gaps=None, max_gap=365):
    S = rd(f"{res}/samples.tsv")
    patient = dict(zip(S["sample"], S["record_id"]))
    pairs = rd(f"{res}/pairs.tsv")
    pairs = pairs[pairs.get("status", "ok") == "ok"]
    # patient = connected component linking isolates that share (a) a metadata record_id, (b) a designated pair,
    # or (c) a row of --patient-map. Isolates are the same patient if ANY source says so.
    par = {}
    def find(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: par[rb] = ra
    for smp, rec in patient.items():
        find(smp)
        if isinstance(rec, str) and rec: union(smp, "REC:" + rec)
    for _, p in pairs.iterrows():
        union(p["index"], p["recurrent"])
    if patient_map is not None:
        for smp, pt in zip(patient_map["sample"], patient_map["patient"]):
            if smp in patient: union(smp, "MASTER:" + pt)
    patient = {smp: find(smp) for smp in patient}
    # designated pairs must recur < max_gap days after the index; longer pairs stay same-patient
    if gaps is not None:
        gd = dict(zip(gaps["pair_id"], pd.to_numeric(gaps["gap_days"], errors="coerce")))
        drop = [pid for pid in pairs["pair_id"] if pd.notna(gd.get(pid)) and gd[pid] >= max_gap]
        nogap = [pid for pid in pairs["pair_id"] if pd.isna(gd.get(pid))]
        print(f"pairs with gap >= {max_gap} d dropped: {drop}; pairs without a gap (kept): {nogap}")
        pairs = pairs[~pairs["pair_id"].isin(drop)]
    pairkey = {key(p["index"], p["recurrent"]): p["pair_id"] for _, p in pairs.iterrows()}
    index_set, rec_set = set(pairs["index"]), set(pairs["recurrent"])
    role = dict(zip(S["sample"], S["role"]))
    st = {}
    pm = rd(f"{res}/pubmlst_merged.tsv")
    for _, r in pm.iterrows():
        s = os.path.splitext(r["species_id"])[0]
        st[s] = r["sequence_type"] if str(r["sequence_type"]).isdigit() else "novel"

    rows = []
    for sch in SCHEMES:
        f = f"{res}/schemes/{sch}/results/st_cohort_distances.tsv"
        if not os.path.exists(f):
            continue
        d = rd(f)
        d = d[~d.sample1.str.startswith("REF_") & ~d.sample2.str.startswith("REF_")].copy()
        d["scheme"] = sch
        d = d.rename(columns={"st_group": "group"})
        rows.append(d[["scheme", "group", "sample1", "sample2", "unmasked", "masked"]])
    D = pd.concat(rows, ignore_index=True)
    for c in ("unmasked", "masked"):
        D[c] = pd.to_numeric(D[c], errors="coerce")
    if exclude:                                          # isolates removed from the analysis (see exclude_isolates.tsv)
        n0 = len(D)
        D = D[~D.sample1.isin(exclude) & ~D.sample2.isin(exclude)].copy()
        print(f"excluded {sorted(exclude)}: dropped {n0 - len(D)} comparisons")

    # parsnp distances, if present
    pp = []
    for f in glob.glob(f"{res}/parsnp/*/*/*.pair_dists.tsv"):
        sch, g = f.split("/")[-3], f.split("/")[-2]
        x = pd.read_csv(f, sep="\t")
        cols = {c: c for c in x.columns}
        out = pd.DataFrame({"scheme": sch, "group": g, "sample1": x.iloc[:, 0].astype(str), "sample2": x.iloc[:, 1].astype(str)})
        for src, dst in (("core_snps", "parsnp_unmasked"), ("phi_core_snps", "parsnp_phipack"), ("masked_core_snps", "parsnp_gubbins"),
                         ("shared_core_bp", "parsnp_shared_bp")):
            if src in cols:
                out[dst] = pd.to_numeric(x[src], errors="coerce")
        pp.append(out)
    if pp:
        P = pd.concat(pp, ignore_index=True)
        P["k"] = [key(a, b) for a, b in zip(P.sample1, P.sample2)]
        D["k"] = [key(a, b) for a, b in zip(D.sample1, D.sample2)]
        D = D.merge(P.drop(columns=["sample1", "sample2"]), on=["scheme", "group", "k"], how="left").drop(columns="k")

    def classify(a, b):
        k = key(a, b)
        if k in pairkey:
            return "within"
        pa, pb = patient.get(a), patient.get(b)
        if pa is not None and pa == pb:
            return "same_patient"
        if (a in index_set and role.get(b) == "control") or (b in index_set and role.get(a) == "control"):
            return "between"
        return "between_all"

    D["class"] = [classify(a, b) for a, b in zip(D.sample1, D.sample2)]
    D["pair_id"] = [pairkey.get(key(a, b), "") for a, b in zip(D.sample1, D.sample2)]
    # cluster = the index patient of the comparison (positives: the pair's patient; negatives: the index isolate's)
    def clus(a, b, cls):
        if cls == "within" or cls == "between":
            ix = a if a in index_set else b
            return patient.get(ix)
        return patient.get(min(a, b))
    D["cluster"] = [clus(a, b, c) for a, b, c in zip(D.sample1, D.sample2, D["class"])]
    D["ST1"] = D.sample1.map(st); D["ST2"] = D.sample2.map(st)

    found = [rd(f) for f in pruned_files if os.path.exists(f)]
    pr = pd.concat(found, ignore_index=True).drop_duplicates("pair", keep="last") if found else pd.DataFrame(columns=["pair"])
    return D, pairs, pr, st


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--res", required=True, help="pipeline output directory ($OUT)")
    ap.add_argument("--pruned", nargs="+", default=[], help="optional pruned direct pair-call tables (TSV)")
    ap.add_argument("--out", default="")
    ap.add_argument("--patient-map", default="", help="optional TSV (sample, patient) linking isolates of one patient; merged with record_id")
    ap.add_argument("--pair-gaps", default="", help="pair_gap_days.tsv (pair_id, gap_days); pairs with gap >= --max-gap are not designated pairs")
    ap.add_argument("--max-gap", type=float, default=365)
    ap.add_argument("--exclude", default="", help="TSV (first column = sample) of isolates to drop from all comparisons")
    ap.add_argument("--min-isolates", type=int, default=20); ap.add_argument("--min-pairs", type=int, default=5)
    ap.add_argument("--boot", type=int, default=1000); ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    O = a.out or f"{a.res}/thresholds"; os.makedirs(O, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    excl = set()
    if a.exclude and os.path.exists(a.exclude):
        excl = set(pd.read_csv(a.exclude, sep="\t", comment="#").iloc[:, 0].astype(str))
    pmap = pd.read_csv(a.patient_map, sep="\t", dtype=str) if a.patient_map and os.path.exists(a.patient_map) else None
    gaps = pd.read_csv(a.pair_gaps, sep="\t") if a.pair_gaps and os.path.exists(a.pair_gaps) else None
    D, pairs, pr, st = load(a.res, a.pruned, excl, pmap, gaps, a.max_gap)
    measures = [m for m in ("unmasked", "masked", "parsnp_unmasked", "parsnp_phipack", "parsnp_gubbins") if m in D and D[m].notna().any()]
    print("measures:", measures)

    # ---- group stats + eligibility
    gs = []
    for (sch, g), x in D.groupby(["scheme", "group"]):
        iso = set(x.sample1) | set(x.sample2)
        n_w = (x["class"] == "within").sum()
        sts = pd.Series([st.get(s, "?") for s in iso]).value_counts()
        gs.append(dict(scheme=sch, group=g, n_isolates=len(iso), n_within=int(n_w), n_between=int((x["class"] == "between").sum()),
                       n_between_all=int((x["class"] == "between_all").sum()), n_same_patient=int((x["class"] == "same_patient").sum()),
                       eligible=int(len(iso) >= a.min_isolates and n_w >= a.min_pairs),
                       STs="; ".join(f"ST{k}:{v}" for k, v in sts.items())))
    G = pd.DataFrame(gs)
    D = D.merge(G[["scheme", "group", "eligible"]], on=["scheme", "group"])
    nr = rd(f"{a.res}/typing/nonredundant_hc_groups.tsv") if os.path.exists(f"{a.res}/typing/nonredundant_hc_groups.tsv") else pd.DataFrame()
    nrset = set(zip(nr["scheme"], nr["cluster"])) if len(nr) else set()
    D["hc_nonredundant"] = [int((s, g) in nrset) for s, g in zip(D.scheme, D.group)]
    G["hc_nonredundant"] = [int((s, g) in nrset) for s, g in zip(G.scheme, G.group)]
    D.to_csv(f"{O}/comparisons.tsv.gz", sep="\t", index=False)
    G.to_csv(f"{O}/group_stats.tsv", sep="\t", index=False)
    print(G[G.eligible == 1][["scheme", "group", "n_isolates", "n_within", "n_between"]].to_string(index=False))

    # ---- pooled sets: scheme-wide (eligible groups) + hc_nonredundant
    sets = {sch: D[(D.scheme == sch) & (D.eligible == 1)] for sch in SCHEMES if (D.scheme == sch).any()}
    if nrset:
        sets["hc_nonredundant"] = D[D.hc_nonredundant == 1]
    cut_rows, curves, gvg, fixed = [], [], [], []
    for meas in measures:
        for name, X in sets.items():
            if X.empty:
                continue
            r, cur = evaluate(X, meas, dict(scope="pooled", scheme=name, group="ALL"), a.boot, rng)
            if r is None:
                continue
            cut_rows.append(r); curves.append(cur)
            groups = sorted(X.group.unique()) if name != "hc_nonredundant" else sorted(set(zip(X.scheme, X.group)))
            for g in groups:
                Xg = X[X.group == g] if name != "hc_nonredundant" else X[(X.scheme == g[0]) & (X.group == g[1])]
                gname = g if name != "hc_nonredundant" else f"{g[0]}:{g[1]}"
                rg, cg = evaluate(Xg, meas, dict(scope="group", scheme=name, group=gname), a.boot, rng)
                if rg is None:
                    continue
                cut_rows.append(rg); curves.append(cg)
                own = at_cutoff(Xg, meas, rg["f1_cutoff"]); glob_ = at_cutoff(Xg, meas, r["f1_cutoff"])
                rest = X.drop(Xg.index)
                logo = evaluate(rest, meas, {}, 0, rng)[0] if len(rest) else None
                lo = at_cutoff(Xg, meas, logo["f1_cutoff"]) if logo else {}
                gvg.append(dict(scheme=name, group=gname, measure=meas, n_within=own["n_within"], n_between=own["n_between"],
                                own_cutoff=rg["f1_cutoff"], own_F1=round(own["F1"], 4), own_sens=round(own["sensitivity"], 4), own_spec=round(own["specificity"], 4),
                                global_cutoff=r["f1_cutoff"], global_F1=round(glob_["F1"], 4), global_sens=round(glob_["sensitivity"], 4),
                                global_spec=round(glob_["specificity"], 4), F1_gain_own_vs_global=round(own["F1"] - glob_["F1"], 4),
                                logo_cutoff=logo["f1_cutoff"] if logo else "", logo_F1=round(lo.get("F1", np.nan), 4) if lo else ""))
            for c in FIXED + [("global_F1", r["f1_cutoff"]), ("global_Youden", r["youden_cutoff"])]:
                lab, cut = (f"fixed {c}", c) if not isinstance(c, tuple) else (f"{c[0]} ({c[1]})", c[1])
                m = at_cutoff(X, meas, cut)
                fixed.append(dict(scheme=name, measure=meas, strategy=lab, cutoff=cut, TP=int(m["TP"]), FN=int(m["FN"]), FP=int(m["FP"]),
                                  TN=int(m["TN"]), sensitivity=round(m["sensitivity"], 4), specificity=round(m["specificity"], 4),
                                  precision=round(m["precision"], 4), F1=round(m["F1"], 4), FDR=round(m["FDR"], 4)))
            print(f"{meas:16} {name:16} pooled: within n={r['n_within']} med={r['within_median']:g} | between n={r['n_between']} "
                  f"med={r['between_median']:g} | AUC {r['AUC']} | F1 cut {r['f1_cutoff']} (F1 {r['f1']}) | Youden cut {r['youden_cutoff']}")
    C = pd.DataFrame(cut_rows); C.to_csv(f"{O}/cutoffs.tsv", sep="\t", index=False)
    pd.concat(curves).to_csv(f"{O}/cutoff_curves.tsv.gz", sep="\t", index=False)
    GV = pd.DataFrame(gvg); GV.to_csv(f"{O}/global_vs_group.tsv", sep="\t", index=False)
    FX = pd.DataFrame(fixed); FX.to_csv(f"{O}/fixed_cutoffs.tsv", sep="\t", index=False)

    # ---- designated pairs: every method side by side (pruned10 only here)
    W = D[D["class"] == "within"]
    pm = pairs[["pair_id", "index", "recurrent"]].copy()
    pm["ST"] = pm["index"].map(st)
    if len(pr):
        keep = [c for c in ["pair", "chrom_snps_raw", "chrom_snps_pruned10", "chrom_snps_pruned10_incl_indels", "chrom_snps_pruned10_af0.9",
                            "chrom_pruned_clusters", "plasmid_snps_raw", "plasmid_snps_pruned10"] if c in pr]
        pm = pm.merge(pr[keep].rename(columns={"pair": "pair_id"}), on="pair_id", how="left")
        pm = pm.rename(columns={c: "direct_" + c for c in keep if c != "pair"})
    for sch in SCHEMES:
        w = W[W.scheme == sch].set_index("pair_id")
        for m in measures:
            pm[f"{sch}_{m}"] = pm.pair_id.map(w[m]) if len(w) else np.nan
        pm[f"{sch}_group"] = pm.pair_id.map(w["group"]) if len(w) else ""
    pm.to_csv(f"{O}/pair_methods.tsv", sep="\t", index=False)

    # ---- fidelity of group distances to direct pair calls (positives)
    fid = []
    for sch in SCHEMES:
        for m in measures:
            col = f"{sch}_{m}"
            if col not in pm:
                continue
            for ref in ("direct_chrom_snps_raw", "direct_chrom_snps_pruned10"):
                if ref not in pm:
                    continue
                x = pm[[col, ref]].apply(pd.to_numeric, errors="coerce").dropna()
                if x.empty:
                    continue
                dd = (x[col] - x[ref]).abs()
                fid.append(dict(scheme=sch, measure=m, vs=ref.replace("direct_chrom_snps_", "direct "), n_pairs=len(x),
                                median_abs_diff=dd.median(), share_within_2=round((dd <= 2).mean(), 4),
                                median_group=x[col].median(), median_direct=x[ref].median(),
                                spearman=round(x[col].corr(x[ref], method="spearman"), 4)))
    FI = pd.DataFrame(fid); FI.to_csv(f"{O}/fidelity.tsv", sep="\t", index=False)

    # ---- scheme summary (primary measure = masked)
    ss = []
    for name in sets:
        for m in measures:
            p = C[(C.scheme == name) & (C.scope == "pooled") & (C.measure == m)]
            if p.empty:
                continue
            p = p.iloc[0]
            g = C[(C.scheme == name) & (C.scope == "group") & (C.measure == m)]
            gv = GV[(GV.scheme == name) & (GV.measure == m)]
            Xs = sets[name]
            f = FI[(FI.scheme == name) & (FI.measure == m) & (FI.vs == "direct pruned10")] if len(FI) else pd.DataFrame()
            ss.append(dict(scheme=name, measure=m, eligible_groups=len(g),
                           isolates=len(set(Xs.sample1) | set(Xs.sample2)), within_pairs=p["n_within"], between=p["n_between"],
                           pooled_AUC=p["AUC"], global_F1_cutoff=p["f1_cutoff"],
                           global_F1_cutoff_CI=f"{p.get('f1_cut_ci_lo', np.nan):g}-{p.get('f1_cut_ci_hi', np.nan):g}",
                           global_F1=p["f1"], global_youden_cutoff=p["youden_cutoff"],
                           group_F1_cutoff_median=g["f1_cutoff"].median() if len(g) else "",
                           group_F1_cutoff_range=f"{g['f1_cutoff'].min()}-{g['f1_cutoff'].max()}" if len(g) else "",
                           mean_F1_gain_group_specific=round(gv["F1_gain_own_vs_global"].mean(), 4) if len(gv) else "",
                           within_median=p["within_median"], between_median=p["between_median"],
                           fidelity_median_abs_diff_vs_pruned10=f["median_abs_diff"].iloc[0] if len(f) else ""))
    SS = pd.DataFrame(ss); SS.to_csv(f"{O}/scheme_summary.tsv", sep="\t", index=False)

    with pd.ExcelWriter(f"{O}/thresholds.xlsx") as xw:
        for n, df in (("scheme_summary", SS), ("cutoffs", C), ("global_vs_group", GV), ("fixed_cutoffs", FX), ("group_stats", G),
                      ("fidelity", FI), ("pair_methods", pm)):
            df.to_excel(xw, sheet_name=n, index=False)
    print(f"-> {O}")
    print(SS[SS.measure == "masked"].to_string(index=False))


if __name__ == "__main__":
    main()
