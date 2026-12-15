#!/usr/bin/env python3
"""Nearest-neighbour view of within- vs between-patient distances (runs after 18_thresholds.py).

Rather than pooling every between-patient comparison (dominated by thousands of easy, distant
negatives), each designated index/recurrent pair is set against its *hardest* negative: the
closest isolate from any other patient.

For every unordered isolate pair the distance is taken from the finest typing scheme in which both
isolates share a group (st > slv > hc400 > hc1500 > poppunk > hc1700 > hc2000 > hc2200), so each
pair contributes one value per measure. Same-patient (non-designated) comparisons are ignored;
exclusions and the patient map are inherited from comparisons.tsv.gz.

Per pair:
  within          distance index <-> recurrent
  nn_any          min distance from either pair isolate to any isolate of another patient
  nn_control      same, restricted to non-recurrent controls
  margin          nn_any - within  (>0: own partner is closer than anyone else)
  partner_rank    rank of the index among all isolates by distance from the recurrent (1 = nearest;
                  ties share the best rank, flagged as 'tied')
Per isolate (all isolates, incl. controls): nearest other-patient distance.

Hard-negative cutoffs: F1/Youden with positives = within, negatives = one nn_any (or nn_control)
per pair; patient-cluster bootstrap CIs.

Outputs (thresholds/nearest_neighbour/): nn_pairs.tsv, nn_isolates.tsv, nn_cutoffs.tsv, figures/*.png
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator

WITHIN, BETWEEN, CONTROL = "#2a78d6", "#1baf7a", "#eb6834"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e0"
ORDER = ["st", "slv", "hc400", "hc1500", "poppunk", "hc1700", "hc2000", "hc2200"]
MEAS = {"masked": "Gubbins-masked", "unmasked": "Unmasked", "parsnp_gubbins": "parsnp Gubbins-masked",
        "parsnp_unmasked": "parsnp unmasked", "parsnp_phipack": "parsnp PhiPack (-x)"}
TICKS = [0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK, "figure.facecolor": "white",
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 200})


def symlog(ax, axis, vmax):
    t = [x for x in TICKS if x <= max(vmax, 1) * 1.05]
    if vmax > 3000:                                     # thin crowded decades
        t = [x for x in t if x not in (2, 20, 200, 2000, 20000)]
    if axis == "x":
        ax.set_xscale("symlog", linthresh=1, linscale=0.4); ax.xaxis.set_major_locator(FixedLocator(t))
        ax.xaxis.set_minor_locator(NullLocator()); ax.set_xticklabels([f"{x:,}" for x in t]); ax.set_xlim(-0.3, max(vmax, 1) * 1.6)
    else:
        ax.set_yscale("symlog", linthresh=1, linscale=0.4); ax.yaxis.set_major_locator(FixedLocator(t))
        ax.yaxis.set_minor_locator(NullLocator()); ax.set_yticklabels([f"{x:,}" for x in t]); ax.set_ylim(-0.3, max(vmax, 1) * 1.6)


def best_cut(pos, neg):
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    cuts = np.unique(np.concatenate([pos, neg, [0]]))
    best = None
    for c in cuts:
        tp = (pos <= c).sum(); fn = len(pos) - tp; fp = (neg <= c).sum(); tn = len(neg) - fp
        f1 = 2 * tp / (2 * tp + fp + fn) if tp else 0.0
        j = tp / len(pos) + tn / len(neg) - 1
        r = dict(cut=c, f1=f1, j=j, sens=tp / len(pos), spec=tn / len(neg))
        if best is None:
            best = {"f1": r, "j": r}
        if f1 > best["f1"]["f1"] + 1e-12: best["f1"] = r
        if j > best["j"]["j"] + 1e-12: best["j"] = r
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thr", required=True, help="thresholds/ dir from 18_thresholds.py")
    ap.add_argument("--res", required=True, help="st_snp_results_expanded (samples.tsv, pairs.tsv)")
    ap.add_argument("--cutoff", type=float, default=15, help="reference cutoff line (masked SNPs)")
    ap.add_argument("--boot", type=int, default=1000); ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    O = f"{a.thr}/nearest_neighbour"; F = f"{O}/figures"; os.makedirs(F, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    D = pd.read_csv(f"{a.thr}/comparisons.tsv.gz", sep="\t")
    D = D[D["class"] != "same_patient"].copy()
    meas = [m for m in MEAS if m in D and D[m].notna().any()]
    D["o"] = D.scheme.map({s: i for i, s in enumerate(ORDER)})
    D = D[D.o.notna()]
    D["a"] = np.where(D.sample1 < D.sample2, D.sample1, D.sample2); D["b"] = np.where(D.sample1 < D.sample2, D.sample2, D.sample1)
    U = D.sort_values("o").drop_duplicates(["a", "b"], keep="first")          # finest shared scheme per pair
    S = pd.read_csv(f"{a.res}/samples.tsv", sep="\t", dtype=str); role = dict(zip(S["sample"], S.role))
    st = {}
    for _, r in U.iterrows():
        st.setdefault(r.sample1, r.ST1); st.setdefault(r.sample2, r.ST2)

    # long form: one row per (isolate, neighbour)
    L = pd.concat([U.rename(columns={"a": "iso", "b": "nb"}), U.rename(columns={"b": "iso", "a": "nb"})], ignore_index=True)
    L["nb_role"] = L.nb.map(role)
    W = U[U["class"] == "within"]
    P = pd.read_csv(f"{a.res}/pairs.tsv", sep="\t", dtype=str); P = P[P.get("status", "ok") == "ok"]
    rows, ranks = [], []
    for _, p in P.iterrows():
        i, r = p["index"], p["recurrent"]
        w = W[((W.a == i) & (W.b == r)) | ((W.a == r) & (W.b == i))]
        if w.empty:
            continue
        w = w.iloc[0]
        rec = dict(pair_id=p.pair_id, index=i, recurrent=r, ST=st.get(i), scheme=w.scheme, group=w.group)
        oth = L[L.iso.isin([i, r]) & (L["class"] != "within")]
        for m in meas:
            wd = w[m]; rec[f"within_{m}"] = wd
            o = oth.dropna(subset=[m])
            if len(o):
                k = o[m].idxmin(); rec[f"nn_any_{m}"] = o.loc[k, m]; rec[f"nn_any_iso_{m}"] = o.loc[k, "nb"]
                rec[f"nn_any_from_{m}"] = o.loc[k, "iso"]; rec[f"nn_any_scheme_{m}"] = o.loc[k, "scheme"]
            c = o[o.nb_role == "control"]
            if len(c):
                k = c[m].idxmin(); rec[f"nn_control_{m}"] = c.loc[k, m]; rec[f"nn_control_iso_{m}"] = c.loc[k, "nb"]
            rec[f"margin_{m}"] = rec.get(f"nn_any_{m}", np.nan) - wd
            # partner rank: neighbours of the recurrent isolate
            nr = L[(L.iso == r)].dropna(subset=[m])
            if pd.notna(wd) and len(nr):
                closer = (nr[m] < wd).sum(); tie = ((nr[m] == wd) & (nr.nb != i)).sum()
                rec[f"partner_rank_{m}"] = closer + 1; rec[f"partner_tied_{m}"] = int(tie > 0)
        rows.append(rec)
    NP = pd.DataFrame(rows)
    NP.to_csv(f"{O}/nn_pairs.tsv", sep="\t", index=False)

    # per isolate nearest other-patient distance
    iso_rows = []
    for iso, g in L[L["class"] != "within"].groupby("iso"):
        rec = dict(isolate=iso, role=role.get(iso), ST=st.get(iso))
        for m in meas:
            gg = g.dropna(subset=[m])
            if len(gg):
                k = gg[m].idxmin(); rec[f"nn_{m}"] = gg.loc[k, m]; rec[f"nn_iso_{m}"] = gg.loc[k, "nb"]
        iso_rows.append(rec)
    NI = pd.DataFrame(iso_rows); NI.to_csv(f"{O}/nn_isolates.tsv", sep="\t", index=False)

    # hard-negative cutoffs (+ the all-comparisons pooled cutoff from 18 for reference)
    cut_rows = []
    for m in meas:
        for neg in ("nn_any", "nn_control"):
            x = NP.dropna(subset=[f"within_{m}", f"{neg}_{m}"])
            if len(x) < 10:
                continue
            pos, ng = x[f"within_{m}"].values, x[f"{neg}_{m}"].values
            b = best_cut(pos, ng)
            bc = []
            for _ in range(a.boot):
                ix = rng.integers(0, len(x), len(x)); bb = best_cut(pos[ix], ng[ix]); bc.append((bb["f1"]["cut"], bb["j"]["cut"]))
            bc = np.array(bc)
            cut_rows.append(dict(measure=m, negatives=neg, n_pairs=len(x),
                                 within_median=np.median(pos), negative_median=np.median(ng),
                                 pairs_partner_closest=int((x[f"margin_{m}"] > 0).sum()),
                                 pairs_tied=int((x[f"margin_{m}"] == 0).sum()),
                                 pairs_other_patient_closer=int((x[f"margin_{m}"] < 0).sum()),
                                 f1_cutoff=b["f1"]["cut"], f1=round(b["f1"]["f1"], 4), f1_sens=round(b["f1"]["sens"], 4),
                                 f1_spec=round(b["f1"]["spec"], 4),
                                 f1_cut_ci=f"{np.percentile(bc[:, 0], 2.5):g}-{np.percentile(bc[:, 0], 97.5):g}",
                                 youden_cutoff=b["j"]["cut"], youden_J=round(b["j"]["j"], 4),
                                 youden_cut_ci=f"{np.percentile(bc[:, 1], 2.5):g}-{np.percentile(bc[:, 1], 97.5):g}",
                                 negatives_le_ref_cutoff=int((ng <= a.cutoff).sum())))
    C = pd.DataFrame(cut_rows); C.to_csv(f"{O}/nn_cutoffs.tsv", sep="\t", index=False)
    print(C.to_string(index=False))

    # ---------------- figures
    for m in meas:
        x = NP.dropna(subset=[f"within_{m}", f"nn_any_{m}"]).copy()
        if x.empty:
            continue
        cref = a.cutoff if m == "masked" else None
        cc = C[(C.measure == m) & (C.negatives == "nn_any")]
        f1c = float(cc.f1_cutoff.iloc[0]) if len(cc) else None
        vmax = max(x[f"within_{m}"].max(), x[f"nn_any_{m}"].max())
        xmax, ymax = x[f"within_{m}"].max(), x[f"nn_any_{m}"].max()

        # A: scatter within vs nearest other-patient
        fig, ax = plt.subplots(figsize=(6.4, 5.6))
        ax.plot([0, vmax * 2], [0, vmax * 2], color=MUTED, lw=1, ls="--", zorder=1)
        ax.text(xmax * 1.1, xmax * 1.5, "y = x", color=MUTED, fontsize=7.5, ha="left")
        if f1c is not None:
            ax.axvline(f1c, color=GRID, lw=1.2, zorder=0); ax.axhline(f1c, color=GRID, lw=1.2, zorder=0)
            ax.text(f1c * 1.08, ymax * 1.1, f"hard-negative\nF1 cutoff {f1c:g}", fontsize=7, color=INK2, va="top")
        good = x[f"margin_{m}"] > 0
        ax.scatter(x.loc[good, f"within_{m}"], x.loc[good, f"nn_any_{m}"], s=22, color=WITHIN, alpha=0.75,
                   edgecolor="white", lw=0.6, zorder=3, label=f"own partner closest (n={good.sum()})")
        ax.scatter(x.loc[~good, f"within_{m}"], x.loc[~good, f"nn_any_{m}"], s=26, color=CONTROL, alpha=0.9,
                   edgecolor="white", lw=0.6, zorder=4, label=f"another patient as close or closer (n={(~good).sum()})")
        lab = x[(~good) | (x[f"within_{m}"] > (f1c or a.cutoff))]
        for _, r in lab.iterrows():
            ax.annotate(f"{r['index']}/{r.recurrent}\n↔ {r[f'nn_any_iso_{m}']}", (r[f"within_{m}"], r[f"nn_any_{m}"]),
                        xytext=(5, -12 if r[f"margin_{m}"] > 0 else 4), textcoords="offset points", fontsize=5.8, color=INK2)
        symlog(ax, "x", xmax); symlog(ax, "y", ymax)
        ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_xlabel(f"Within-patient distance, index ↔ recurrent ({MEAS[m]} SNPs)")
        ax.set_ylabel(f"Nearest other-patient isolate ({MEAS[m]} SNPs)")
        ax.set_title(f"Each relapse pair vs its closest other-patient isolate — {MEAS[m]}", loc="left", fontsize=10)
        ax.legend(frameon=False, fontsize=7.5, loc="upper left")
        fig.text(0.01, 0.005, "Above the dashed line: the recurrent isolate's own index is closer than any other patient's isolate.",
                 fontsize=7, color=MUTED)
        fig.tight_layout(rect=(0, 0.02, 1, 1)); fig.savefig(f"{F}/nn_scatter_{m}.png"); plt.close(fig)

        # B: dumbbell sorted by margin
        y = x.sort_values(f"margin_{m}").reset_index(drop=True)
        h = max(6, len(y) * 0.075)
        fig, ax = plt.subplots(figsize=(6.6, h))
        for k, r in y.iterrows():
            ax.plot([r[f"within_{m}"], r[f"nn_any_{m}"]], [k, k], color=GRID, lw=1.2, zorder=1)
        ax.scatter(y[f"within_{m}"], y.index, s=12, color=WITHIN, zorder=3, label="within pair (index ↔ recurrent)")
        ax.scatter(y[f"nn_any_{m}"], y.index, s=12, color=BETWEEN, zorder=3, label="nearest other-patient isolate")
        if f1c is not None:
            ax.axvline(f1c, color=MUTED, lw=1, ls="--")
        ax.set_yticks(y.index); ax.set_yticklabels([f"{r['index']}/{r.recurrent} (ST{r.ST})" for _, r in y.iterrows()], fontsize=4.2)
        ax.set_ylim(-1, len(y)); symlog(ax, "x", vmax); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_xlabel(f"{MEAS[m]} SNPs"); ax.legend(frameon=False, fontsize=7.5, loc="lower right")
        ax.set_title(f"Each relapse pair vs its nearest other-patient isolate\n{MEAS[m]}; sorted by margin (nearest other-patient − within)",
                     loc="left", fontsize=9)
        fig.tight_layout(); fig.savefig(f"{F}/nn_dumbbell_{m}.png"); plt.close(fig)

        # C: ECDF within vs nearest other patient vs nearest control vs all between
        fig, ax = plt.subplots(figsize=(6.4, 5.0))
        ab = D[(D.scheme == "slv") & (D.eligible == 1) & (D["class"] == "between")][m].dropna()
        for vals, col, ls, lb in [(x[f"within_{m}"], WITHIN, "-", "within pair"),
                                  (x[f"nn_any_{m}"], BETWEEN, "-", "nearest other-patient isolate (per pair)"),
                                  (x[f"nn_control_{m}"].dropna(), CONTROL, "-", "nearest non-recurrent control (per pair)"),
                                  (ab, MUTED, ":", "all index-vs-control comparisons, SLV pooled")]:
            v = np.sort(np.asarray(vals, float)); ax.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=col, ls=ls, lw=1.8,
                                                         label=f"{lb} (n={len(v):,})")
        if f1c is not None:
            ax.axvline(f1c, color=MUTED, lw=1, ls="--"); ax.text(f1c * 1.05, 0.03, f"{f1c:g}", fontsize=7, color=INK2)
        symlog(ax, "x", max(vmax, ab.max() if len(ab) else 1)); ax.set_ylim(0, 1.02)
        ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_xlabel(f"{MEAS[m]} SNPs"); ax.set_ylabel("Cumulative fraction")
        ax.set_title(f"Within-patient vs hardest between-patient distances — {MEAS[m]}", loc="left", fontsize=10)
        ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.16), ncol=1)
        fig.tight_layout(); fig.savefig(f"{F}/nn_ecdf_{m}.png"); plt.close(fig)

    # D: partner rank summary across measures
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    yy = 0; labs = []
    for m in meas:
        if f"partner_rank_{m}" not in NP:
            continue
        r = NP[f"partner_rank_{m}"].dropna(); t = NP.loc[r.index, f"partner_tied_{m}"]
        cats = [((r == 1) & (t == 0)).sum(), ((r == 1) & (t == 1)).sum(), ((r > 1) & (r <= 3)).sum(), (r > 3).sum()]
        left = 0
        for v, col, nm in zip(cats, [WITHIN, "#8fb8ea", "#eda100", CONTROL], ["nearest (unique)", "nearest (tied)", "rank 2–3", "rank >3"]):
            ax.barh(yy, v, left=left, color=col, edgecolor="white", lw=2, label=nm if yy == 0 else None)
            if v >= 6: ax.text(left + v / 2, yy, str(v), ha="center", va="center", fontsize=7, color="white" if col != "#8fb8ea" else INK)
            left += v
        labs.append(MEAS[m]); yy += 1
    ax.set_yticks(range(len(labs))); ax.set_yticklabels(labs); ax.invert_yaxis()
    ax.set_xlabel("Relapse pairs"); ax.legend(frameon=False, fontsize=7, ncol=4, loc="upper left", bbox_to_anchor=(0, -0.22))
    ax.set_title("Is the recurrent isolate's nearest neighbour its own index?", loc="left", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{F}/nn_partner_rank.png"); plt.close(fig)
    print("->", O)


if __name__ == "__main__":
    main()
