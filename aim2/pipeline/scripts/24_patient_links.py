#!/usr/bin/env python3
"""Patient-level nearest-neighbour links (after 18; complements 20/22).

20/22 give each designated pair its nearest other-patient isolate. That counts one patient-to-patient
link several times: two relapse patients who are each other's nearest neighbour (A<->B) appear twice,
and a patient with two designated pairs (e.g. MB9081 + 2 recurrences) once per pair.

Here the unit is the PATIENT:
  * patient = same union as 18 (record_id + designated pair + BACTERIA-master row), recomputed here
  * within  = each designated index<->recurrent distance (unchanged)
  * link    = for every unordered patient pair in a cluster, the minimum distance between any isolate of
              one and any isolate of the other (index, recurrent or control)
  * nearest link per relapse patient = its smallest link; reciprocal links are reported ONCE
Outputs: thresholds/patient_links/{patient_nn.tsv, unique_links.tsv, summary.tsv, figures/}
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator

WITHIN, BETWEEN = "#2a78d6", "#1baf7a"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e0"
NICE = {"hc400": "HC400 (PopPUNK-like)", "hc1500": "HC1500 (SLV-like)", "st": "ST", "slv": "SLV", "poppunk": "PopPUNK",
        "hc1700": "HC1700", "hc2000": "HC2000", "hc2200": "HC2200"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 220})


def patients(res, patient_map, exclude):
    S = pd.read_csv(f"{res}/samples.tsv", sep="\t", dtype=str)
    P = pd.read_csv(f"{res}/pairs.tsv", sep="\t", dtype=str)
    par = {}
    def find(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: par[rb] = ra
    for s, r in zip(S["sample"], S["record_id"]):
        find(s)
        if isinstance(r, str) and r: union(s, "REC:" + r)
    for a, b in zip(P["index"], P["recurrent"]):
        union(a, b)
    if patient_map and os.path.exists(patient_map):
        M = pd.read_csv(patient_map, sep="\t", dtype=str)
        for s, p in zip(M["sample"], M["patient"]):
            if s in par: union(s, "MASTER:" + p)
    roots = {s: find(s) for s in S["sample"] if s not in exclude}
    code = {r: f"P{i:03d}" for i, r in enumerate(sorted(set(roots.values())))}
    return {s: code[r] for s, r in roots.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thr", required=True); ap.add_argument("--res", required=True)
    ap.add_argument("--patient-map", default=""); ap.add_argument("--exclude", default="")
    ap.add_argument("--schemes", default="hc400,hc1500"); ap.add_argument("--measure", default="masked")
    ap.add_argument("--cutoff", type=float, default=15)
    a = ap.parse_args()
    O = f"{a.thr}/patient_links"; F = f"{O}/figures"; os.makedirs(F, exist_ok=True)
    excl = set(pd.read_csv(a.exclude, sep="\t").iloc[:, 0]) if a.exclude and os.path.exists(a.exclude) else set()
    pt = patients(a.res, a.patient_map, excl)
    m = a.measure
    D = pd.read_csv(f"{a.thr}/comparisons.tsv.gz", sep="\t")
    D = D[D.scheme.isin(a.schemes.split(",")) & (D.eligible == 1)].copy()
    D["p1"] = D.sample1.map(pt); D["p2"] = D.sample2.map(pt)
    pg = {}
    if os.path.exists(f"{a.res}/phylogroup.tsv"):
        G = pd.read_csv(f"{a.res}/phylogroup.tsv", sep="\t", dtype=str); pg = dict(zip(G["sample"], G.phylogroup))
    W = D[D["class"] == "within"]
    relapse = W.groupby(["scheme", "group"]).apply(lambda x: set(x.p1)).to_dict()
    B = D[(D["class"].isin(["between", "between_all"])) & (D.p1 != D.p2)].dropna(subset=[m]).copy()
    B["pa"] = np.where(B.p1 < B.p2, B.p1, B.p2); B["pb"] = np.where(B.p1 < B.p2, B.p2, B.p1)
    # unique patient-patient links (min over all isolate pairs)
    idx = B.groupby(["scheme", "group", "pa", "pb"])[m].idxmin()
    L = B.loc[idx, ["scheme", "group", "pa", "pb", "sample1", "sample2", m, "ST1", "ST2"]].rename(columns={m: "link"})
    rows, links = [], []
    for (sch, g), x in W.groupby(["scheme", "group"]):
        rp = relapse[(sch, g)]; ll = L[(L.scheme == sch) & (L.group == g)]
        for p in sorted(rp):
            w = x[x.p1 == p]
            lp = ll[(ll.pa == p) | (ll.pb == p)]
            if lp.empty:
                continue
            best = lp.loc[lp.link.idxmin()]
            other = best.pb if best.pa == p else best.pa
            rows.append(dict(scheme=sch, group=g, patient=p, pairs=";".join(w.pair_id), within_min=w[m].min(), within_max=w[m].max(),
                             nn_link=best.link, nn_patient=other, nn_isolates=f"{best.sample1}–{best.sample2}",
                             nn_is_relapse_patient=int(other in rp), phylogroup=pg.get(w.sample1.iloc[0])))
    PN = pd.DataFrame(rows)
    # reciprocal collapse: one row per unordered link that is someone's nearest
    PN["key"] = [tuple(sorted((p, q))) for p, q in zip(PN.patient, PN.nn_patient)]
    U = PN.sort_values("within_min").drop_duplicates(["scheme", "group", "key"]).copy()
    cnt = PN.groupby(["scheme", "group", "key"]).size(); U["reciprocal"] = [int(cnt[(s, g, k)] > 1) for s, g, k in zip(U.scheme, U.group, U.key)]
    PN.drop(columns="key").to_csv(f"{O}/patient_nn.tsv", sep="\t", index=False)
    U.drop(columns="key").to_csv(f"{O}/unique_links.tsv", sep="\t", index=False)
    summ = []
    for sch in a.schemes.split(","):
        p = PN[PN.scheme == sch]; u = U[U.scheme == sch]; w = W[W.scheme == sch]
        summ.append(dict(scheme=sch, relapse_pairs=len(w), relapse_patients=p.patient.nunique(),
                         per_pair_rows_le_cut=None, patient_nn_le_cut=int((p.nn_link <= a.cutoff).sum()),
                         unique_links_le_cut=int((u.nn_link <= a.cutoff).sum()), unique_links=len(u),
                         median_nn_link=float(u.nn_link.median())))
    pp = pd.read_csv(f"{a.thr}/nn_by_cluster/pair_nn_by_group.tsv", sep="\t") if os.path.exists(f"{a.thr}/nn_by_cluster/pair_nn_by_group.tsv") else None
    S = pd.DataFrame(summ)
    if pp is not None:
        S["per_pair_rows_le_cut"] = [int(((pp.scheme == s) & (pp.eligible == 1) & (pp[f"nn_{m}"] <= a.cutoff)).sum()) for s in S.scheme]
    S.to_csv(f"{O}/summary.tsv", sep="\t", index=False)
    print(S.to_string(index=False))
    print(U[U.nn_link <= a.cutoff][["scheme", "group", "pairs", "within_min", "nn_link", "nn_isolates", "nn_is_relapse_patient", "reciprocal", "phylogroup"]]
          .sort_values(["scheme", "nn_link"]).to_string(index=False))

    # figure: within (per pair) vs nearest other-patient link (unique links), per eligible cluster
    sch_list = a.schemes.split(",")
    fig, axs = plt.subplots(1, len(sch_list), figsize=(4.8 * len(sch_list), 6.2), sharey=True, squeeze=False)
    rng = np.random.default_rng(2)
    T = [0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000]
    for ax, sch in zip(axs[0], sch_list):
        groups = W[W.scheme == sch].groupby("group").size().sort_values(ascending=False).index.tolist()
        for k, g in enumerate(groups):
            w = W[(W.scheme == sch) & (W.group == g)][m].values
            u = U[(U.scheme == sch) & (U.group == g)].nn_link.values
            for off, col, v in [(-0.18, WITHIN, w), (0.18, BETWEEN, u)]:
                if not len(v): continue
                ax.boxplot([v], positions=[k + off], widths=0.3, showfliers=False, patch_artist=True, whis=(5, 95),
                           medianprops=dict(color=INK, lw=1.3), whiskerprops=dict(color=INK2), capprops=dict(color=INK2),
                           boxprops=dict(facecolor=col + "26", edgecolor=col))
                ax.scatter(k + off + rng.uniform(-0.1, 0.1, len(v)), v, s=9, color=col, alpha=0.75, lw=0, zorder=3)
            sts = D[(D.scheme == sch) & (D.group == g)]
            stc = pd.concat([sts[["sample1", "ST1"]].rename(columns={"sample1": "s", "ST1": "st"}), sts[["sample2", "ST2"]].rename(columns={"sample2": "s", "ST2": "st"})]).drop_duplicates("s").st.astype(str).value_counts()
            pgc = pd.Series([pg.get(s) for s in set(sts.sample1) | set(sts.sample2)]).dropna().value_counts()
            ax.text(k, -0.95, f"{g.split('_')[-1]}\nPG {'/'.join(pgc.index[:3])}\nST{'/'.join(stc.index[:2])}\n{len(w)} pairs\n{len(u)} links",
                    ha="center", va="top", fontsize=6.3, color=INK2, transform=ax.get_xaxis_transform() if False else ax.transData)
        ax.axhline(a.cutoff, color=MUTED, ls="--", lw=1)
        ax.set_yscale("symlog", linthresh=1, linscale=0.4); ax.yaxis.set_major_locator(FixedLocator(T)); ax.yaxis.set_minor_locator(NullLocator())
        ax.set_yticklabels([f"{t:,}" for t in T]); ax.set_ylim(-0.4, 2500); ax.set_xticks([]); ax.set_xlim(-0.6, len(groups) - 0.4)
        ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True); ax.set_title(NICE.get(sch, sch), loc="left", fontsize=10)
    axs[0][0].set_ylabel(f"Gubbins-masked SNPs (log scale)")
    h = [plt.Line2D([], [], color=WITHIN, marker="s", ls="", label="within pair (index ↔ recurrent)"),
         plt.Line2D([], [], color=BETWEEN, marker="s", ls="", label="nearest other patient: one link per patient pair (min over all their isolates)")]
    fig.legend(handles=h, frameon=False, loc="lower left", ncol=2, fontsize=8)
    fig.suptitle("Within-pair vs nearest other-patient link, counting each patient-to-patient link once", x=0.012, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0.12, 1, 0.95)); fig.savefig(f"{F}/patient_links_{m}.png")
    print("->", O)


if __name__ == "__main__":
    main()
