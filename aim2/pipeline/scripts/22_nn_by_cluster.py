#!/usr/bin/env python3
"""Nearest-neighbour and minimum between-patient distances stratified by cluster (after 18 and 20).

Uses each scheme's own group alignments (comparisons.tsv.gz: distances within a scheme group), so
every number is "within this cluster". Exclusions / patient map are inherited from 18.

(1) Per designated pair, per scheme group: within distance and nearest other-patient isolate in the
    same group (nn). Summary per group + Kruskal-Wallis across eligible groups per scheme.
(2) Minimum between-patient distance (between + between_all; the designated dyads and same-patient
    comparisons are excluded): the single closest comparison per group and for the full cohort
    (finest shared scheme per isolate pair, as in 20), plus each isolate's nearest other-patient
    distance (all isolates, incl. controls).

Outputs: thresholds/nn_by_cluster/{pair_nn_by_group.tsv, group_summary.tsv, scheme_tests.tsv,
         min_between.tsv, isolate_nn_by_group.tsv, figures/}
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.stats import kruskal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator

WITHIN, BETWEEN = "#2a78d6", "#1baf7a"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e0"
ORDER = ["st", "slv", "hc400", "hc1500", "poppunk", "hc1700", "hc2000", "hc2200"]
NICE = {"st": "ST", "slv": "SLV", "hc400": "HC400 (PopPUNK-like)", "hc1500": "HC1500 (SLV-like)", "hc1700": "HC1700", "hc2000": "HC2000",
        "hc2200": "HC2200", "poppunk": "PopPUNK"}
MEAS = {"masked": "Gubbins-masked", "unmasked": "Unmasked", "parsnp_gubbins": "parsnp Gubbins-masked", "parsnp_unmasked": "parsnp unmasked"}
TICKS = [0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 200})


def logy(ax, vmax):
    ax.set_yscale("symlog", linthresh=1, linscale=0.4)
    t = [x for x in TICKS if x <= max(vmax, 1) * 1.05]
    ax.yaxis.set_major_locator(FixedLocator(t)); ax.yaxis.set_minor_locator(NullLocator())
    ax.set_yticklabels([f"{x:,}" for x in t]); ax.set_ylim(-0.3, max(vmax, 1) * 1.6)
    ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thr", required=True); ap.add_argument("--res", required=True)
    ap.add_argument("--cutoff", type=float, default=15)
    ap.add_argument("--schemes", default="st,slv,hc400,hc1500,poppunk",
                    help="schemes to plot/test; HC1700/2000/2200 dropped (weak HCCeval support: silhouette 0.69/0.54/0.32)")
    ap.add_argument("--tag", default="", help="prefix for figure files, e.g. main_ or supp_")
    a = ap.parse_args()
    O = f"{a.thr}/nn_by_cluster"; F = f"{O}/figures"; os.makedirs(F, exist_ok=True)
    D = pd.read_csv(f"{a.thr}/comparisons.tsv.gz", sep="\t")
    D = D[(D["class"] != "same_patient") & D.scheme.isin(ORDER)].copy()
    meas = [m for m in MEAS if m in D and D[m].notna().any()]
    S = pd.read_csv(f"{a.res}/samples.tsv", sep="\t", dtype=str); role = dict(zip(S["sample"], S.role))
    PLOT = [s for s in ORDER if s in a.schemes.split(",")]
    pgf = f"{a.res}/phylogroup.tsv"
    pg = dict(zip(*pd.read_csv(pgf, sep="\t", dtype=str)[["sample", "phylogroup"]].values.T)) if os.path.exists(pgf) else {}
    st = {}
    for s1, s2, a1, a2 in zip(D.sample1, D.sample2, D.ST1, D.ST2):
        st.setdefault(s1, a1); st.setdefault(s2, a2)
    L = pd.concat([D.rename(columns={"sample1": "iso", "sample2": "nb"}), D.rename(columns={"sample2": "iso", "sample1": "nb"})],
                  ignore_index=True)
    Lb = L[L["class"] != "within"]

    # ---- (1) per pair, per scheme group
    W = D[D["class"] == "within"]
    rows = []
    for _, w in W.iterrows():
        o = Lb[(Lb.scheme == w.scheme) & (Lb.group == w.group) & Lb.iso.isin([w.sample1, w.sample2])]
        r = dict(scheme=w.scheme, group=w.group, eligible=w.eligible, pair_id=w.pair_id, ST=w.ST1)
        for m in meas:
            r[f"within_{m}"] = w[m]
            oo = o.dropna(subset=[m])
            if len(oo):
                k = oo[m].idxmin(); r[f"nn_{m}"] = oo.loc[k, m]; r[f"nn_iso_{m}"] = oo.loc[k, "nb"]
                r[f"margin_{m}"] = oo.loc[k, m] - w[m]
        rows.append(r)
    PN = pd.DataFrame(rows); PN.to_csv(f"{O}/pair_nn_by_group.tsv", sep="\t", index=False)

    # ---- (2) per isolate nearest other-patient, per scheme group
    iso = []
    for (sch, g, s), x in Lb.groupby(["scheme", "group", "iso"]):
        r = dict(scheme=sch, group=g, isolate=s, role=role.get(s), ST=st.get(s))
        for m in meas:
            xx = x.dropna(subset=[m])
            if len(xx):
                k = xx[m].idxmin(); r[f"nn_{m}"] = xx.loc[k, m]; r[f"nn_iso_{m}"] = xx.loc[k, "nb"]
        iso.append(r)
    IN = pd.DataFrame(iso); IN.to_csv(f"{O}/isolate_nn_by_group.tsv", sep="\t", index=False)

    # ---- group summary
    G = []
    Dn = D[D["class"] != "within"]
    for (sch, g), x in D.groupby(["scheme", "group"]):
        isos = set(x.sample1) | set(x.sample2)
        p = PN[(PN.scheme == sch) & (PN.group == g)]; i = IN[(IN.scheme == sch) & (IN.group == g)]
        b = Dn[(Dn.scheme == sch) & (Dn.group == g)]
        sts = pd.Series([st.get(s, "?") for s in isos]).value_counts()
        pgs = pd.Series([pg.get(s) if isinstance(pg.get(s), str) else "?" for s in isos]).value_counts()
        r = dict(scheme=sch, group=g, eligible=int(x.eligible.iloc[0]), n_isolates=len(isos), n_pairs=len(p),
                 STs="; ".join(f"ST{k}:{v}" for k, v in sts.items()), phylogroups="; ".join(f"{k}:{v}" for k, v in pgs.items()))
        for m in meas:
            bb = b.dropna(subset=[m])
            if len(bb):
                k = bb[m].idxmin()
                r[f"min_between_{m}"] = bb.loc[k, m]; r[f"min_between_pair_{m}"] = f"{bb.loc[k, 'sample1']}–{bb.loc[k, 'sample2']}"
                r[f"n_between_le_cut_{m}"] = int((bb[m] <= a.cutoff).sum()) if m == "masked" else np.nan
            if len(i):
                r[f"isolate_nn_median_{m}"] = i[f"nn_{m}"].median()
                r[f"isolates_nn_le_cut_{m}"] = int((i[f"nn_{m}"] <= a.cutoff).sum()) if m == "masked" else np.nan
            if len(p):
                r[f"pair_within_median_{m}"] = p[f"within_{m}"].median(); r[f"pair_nn_median_{m}"] = p[f"nn_{m}"].median()
                r[f"pair_nn_min_{m}"] = p[f"nn_{m}"].min(); r[f"pair_nn_iqr_{m}"] = f"{p[f'nn_{m}'].quantile(.25):g}–{p[f'nn_{m}'].quantile(.75):g}"
                r[f"pairs_other_patient_closer_{m}"] = int((p[f"margin_{m}"] <= 0).sum())
        G.append(r)
    GS = pd.DataFrame(G).sort_values(["scheme", "n_isolates"], ascending=[True, False])
    GS.to_csv(f"{O}/group_summary.tsv", sep="\t", index=False)

    # Kruskal-Wallis across eligible groups (pair nn and isolate nn)
    T = []
    for sch in PLOT:
        for m in meas:
            e = GS[(GS.scheme == sch) & (GS.eligible == 1)].group
            pv = [PN[(PN.scheme == sch) & (PN.group == g)][f"nn_{m}"].dropna().values for g in e]
            iv = [IN[(IN.scheme == sch) & (IN.group == g)][f"nn_{m}"].dropna().values for g in e]
            pv = [v for v in pv if len(v) >= 3]; iv = [v for v in iv if len(v) >= 3]
            r = dict(scheme=sch, measure=m, n_groups=len(pv))
            if len(pv) >= 2:
                h, p = kruskal(*pv); r.update(pair_nn_H=round(h, 2), pair_nn_p=p)
            if len(iv) >= 2:
                h, p = kruskal(*iv); r.update(isolate_nn_H=round(h, 2), isolate_nn_p=p)
            T.append(r)
    pd.DataFrame(T).to_csv(f"{O}/scheme_tests.tsv", sep="\t", index=False)

    # full-cohort minimum between-patient (finest shared scheme per isolate pair)
    Dn = Dn.copy(); Dn["o"] = Dn.scheme.map({s: i for i, s in enumerate(ORDER)})
    Dn["a"] = Dn[["sample1", "sample2"]].min(axis=1); Dn["b"] = Dn[["sample1", "sample2"]].max(axis=1)
    U = Dn.sort_values("o").drop_duplicates(["a", "b"])
    mb = []
    for m in meas:
        u = U.dropna(subset=[m]).sort_values(m)
        top = u.head(10)
        for rk, (_, r) in enumerate(top.iterrows(), 1):
            mb.append(dict(scope="full_cohort", measure=m, rank=rk, isolate_1=r.a, role_1=role.get(r.a), isolate_2=r.b, role_2=role.get(r.b),
                           ST=r.ST1, distance=r[m], scheme=r.scheme, group=r.group, cls=r["class"]))
    pd.DataFrame(mb).to_csv(f"{O}/min_between.tsv", sep="\t", index=False)

    # ---- figures: per scheme, pair nn (green) and within (blue) per eligible group
    for m in meas:
        nc = min(4, len(PLOT)); nr = int(np.ceil(len(PLOT) / nc))
        fig, axs = plt.subplots(nr, nc, figsize=(4.6 * nc, 6.4 * nr), sharey=True, squeeze=False)
        for ax in axs.flat[len(PLOT):]:
            ax.set_visible(False)
        vmax = max(PN[f"nn_{m}"].max(), PN[f"within_{m}"].max())
        rng = np.random.default_rng(1)
        for ax, sch in zip(axs.flat, PLOT):
            e = GS[(GS.scheme == sch) & (GS.eligible == 1)].sort_values("n_isolates", ascending=False)
            for k, (_, gr) in enumerate(e.iterrows()):
                p = PN[(PN.scheme == sch) & (PN.group == gr.group)]
                for off, col, v in [(-0.18, WITHIN, p[f"within_{m}"]), (0.18, BETWEEN, p[f"nn_{m}"])]:
                    v = v.dropna().values
                    if not len(v): continue
                    ax.boxplot([v], positions=[k + off], widths=0.3, showfliers=False, patch_artist=True, whis=(5, 95),
                               medianprops=dict(color=INK, lw=1.3), whiskerprops=dict(color=INK2), capprops=dict(color=INK2),
                               boxprops=dict(facecolor=col + "26", edgecolor=col))
                    ax.scatter(k + off + rng.uniform(-0.1, 0.1, len(v)), v, s=8, color=col, alpha=0.7, lw=0, zorder=3)
            ax.axhline(a.cutoff if m == "masked" else np.nan, color=MUTED, ls="--", lw=1)
            ax.set_xticks(range(len(e)))
            def lab(g):
                parts = [x.strip() for x in g.STs.split(";")]
                top = [p.split(":")[0].replace("ST", "") for p in parts[:2]]
                more = len(parts) - 2
                sts = "ST" + "\n/".join(top) + (f"\n+{more} STs" if more > 0 else "")
                pgs = "/".join(x.split(":")[0].strip() for x in g.phylogroups.split(";") if not x.strip().startswith("?"))
                return f"{g.group.split('_')[-1]}\nPG {pgs}\n{sts}\n\n{g.n_isolates} iso\n{g.n_pairs} pairs"
            ax.set_xticklabels([lab(g) for _, g in e.iterrows()], fontsize=6)
            row = GS[(GS.scheme == sch)]
            tt = pd.read_csv(f"{O}/scheme_tests.tsv", sep="\t"); tt = tt[(tt.scheme == sch) & (tt.measure == m)]
            pv = tt.pair_nn_p.iloc[0] if len(tt) and "pair_nn_p" in tt and pd.notna(tt.pair_nn_p.iloc[0]) else np.nan
            ax.set_title(f"{NICE[sch]}\nKruskal–Wallis across clusters p={pv:.2g}" if pd.notna(pv) else NICE[sch], loc="left", fontsize=9)
            logy(ax, vmax)
        for row in axs:
            row[0].set_ylabel(f"{MEAS[m]} SNPs")
        h = [plt.Line2D([], [], color=WITHIN, marker="s", ls="", label="within pair"),
             plt.Line2D([], [], color=BETWEEN, marker="s", ls="", label="nearest other-patient isolate in the same cluster")]
        fig.legend(handles=h, frameon=False, loc="lower left", ncol=2, fontsize=8)
        fig.suptitle(f"Within-pair vs nearest other-patient distance by cluster — {MEAS[m]}  (eligible clusters)",
                     x=0.01, ha="left", fontsize=11)
        fig.tight_layout(rect=(0, 0.05 / nr, 1, 1 - 0.05 / nr)); fig.savefig(f"{F}/{a.tag}pair_nn_by_cluster_{m}.png"); plt.close(fig)

    # min between per eligible group (dot plot) for masked
    for m in meas:
        e = GS[(GS.eligible == 1) & GS.scheme.isin(PLOT)].copy()
        e["o"] = e.scheme.map({s: i for i, s in enumerate(ORDER)}); e = e.sort_values(["o", "n_isolates"], ascending=[True, False])
        fig, ax = plt.subplots(figsize=(7.5, 0.28 * len(e) + 1.6))
        e["lab"] = [f"{NICE[s].split(' (')[0]} {g.split('_')[-1]} (ST" + "/".join(x.split(":")[0].strip().replace("ST", "") for x in t.split(";")[:3])
                    + (f" +{len(t.split(';')) - 3}" if len(t.split(';')) > 3 else "") + f", n={n})"
                    for s, g, t, n in zip(e.scheme, e.group, e.STs, e.n_isolates)]
        e = e.iloc[::-1].reset_index(drop=True)
        ax.scatter(e[f"min_between_{m}"], e.index, color=BETWEEN, s=24, zorder=3, label="minimum between-patient distance")
        ax.scatter(e[f"isolate_nn_median_{m}"], e.index, color=MUTED, s=18, marker="|", zorder=3, label="median nearest other-patient (per isolate)")
        for k, r in e.iterrows():
            ax.text(r[f"min_between_{m}"], k + 0.25, f" {r[f'min_between_pair_{m}']}", fontsize=5.5, color=INK2)
        ax.set_yticks(e.index); ax.set_yticklabels(e.lab, fontsize=7)
        ax.set_xscale("symlog", linthresh=1, linscale=0.4)
        t = [x for x in TICKS if x <= e[f"isolate_nn_median_{m}"].max() * 1.5]
        ax.xaxis.set_major_locator(FixedLocator(t)); ax.xaxis.set_minor_locator(NullLocator()); ax.set_xticklabels([f"{x:,}" for x in t])
        ax.set_xlim(-0.3, e[f"isolate_nn_median_{m}"].max() * 2)
        if m == "masked": ax.axvline(a.cutoff, color=MUTED, ls="--", lw=1)
        ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True); ax.set_xlabel(f"{MEAS[m]} SNPs")
        h, l = ax.get_legend_handles_labels()
        fig.legend(h, l, frameon=False, fontsize=7, loc="lower left", ncol=2)
        ax.set_title(f"Closest between-patient comparison per eligible cluster\n{MEAS[m]}", loc="left", fontsize=10)
        fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f"{F}/{a.tag}min_between_by_cluster_{m}.png"); plt.close(fig)
    print("->", O)


if __name__ == "__main__":
    main()
