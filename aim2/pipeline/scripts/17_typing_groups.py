#!/usr/bin/env python3
"""HierCC levels + PopPUNK clusters -> group membership files for 01_group.py --mode external,
eligibility summary (default: >= 20 isolates and >= 5 within-patient pairs),
non-redundant set, and HC-vs-PopPUNK concordance.

Inputs : <out>/hiercc/hiercc.HierCC.gz, <out>/poppunk/assign/assign_clusters.csv, <out>/samples.tsv,
         <out>/pairs.tsv (ST-filtered if phase 2's filter has run, else the unfiltered list)
Outputs: <out>/typing/hc<L>.tsv, poppunk.tsv (sample, group), typing_summary.tsv,
         typing_clusters.tsv, nonredundant_hc_groups.tsv, concordance_hc_poppunk.tsv
"""
import argparse, collections, csv, gzip, math, os



def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def entropy(c, n):
    return -sum(v / n * math.log(v / n) for v in c.values() if v)


def concordance(a, b):
    """a, b: dict sample -> label (common samples)"""
    s = [x for x in a if x in b]
    n = len(s)
    ca, cb = collections.Counter(a[x] for x in s), collections.Counter(b[x] for x in s)
    cab = collections.Counter((a[x], b[x]) for x in s)
    comb = lambda k: k * (k - 1) / 2
    si, sa, sb = sum(comb(v) for v in cab.values()), sum(comb(v) for v in ca.values()), sum(comb(v) for v in cb.values())
    exp = sa * sb / comb(n) if n > 1 else 0
    ari = (si - exp) / (0.5 * (sa + sb) - exp) if (0.5 * (sa + sb) - exp) else 1.0
    ha, hb = entropy(ca, n), entropy(cb, n)
    mi = sum(v / n * math.log((v / n) / ((ca[i] / n) * (cb[j] / n))) for (i, j), v in cab.items())
    nmi = mi / math.sqrt(ha * hb) if ha and hb else (1.0 if ha == hb == 0 else 0.0)
    # A = HierCC (reference classes), B = PopPUNK clusters
    homog = mi / ha if ha else 1.0     # each PopPUNK cluster holds a single HC cluster
    compl = mi / hb if hb else 1.0     # each HC cluster sits in a single PopPUNK cluster
    out = dict(n=n, ARI=round(ari, 4), NMI=round(nmi, 4), homogeneity=round(homog, 4), completeness=round(compl, 4))
    try:
        from sklearn.metrics import adjusted_mutual_info_score, homogeneity_score, completeness_score
        A = [a[x] for x in s]; B = [b[x] for x in s]
        out.update(AMI=round(adjusted_mutual_info_score(A, B), 4), homogeneity=round(homogeneity_score(A, B), 4),
                   completeness=round(completeness_score(A, B), 4))
    except ImportError:
        out["AMI"] = "sklearn not installed"
    by_a = collections.defaultdict(collections.Counter)
    by_b = collections.defaultdict(set)
    for x in s:
        by_a[a[x]][b[x]] += 1; by_b[b[x]].add(a[x])
    out["hc_clusters_with_>1_poppunk"] = sum(len(c) > 1 for c in by_a.values())
    out["poppunk_clusters_split_across_hc"] = sum(len(c) > 1 for c in by_b.values())
    out["purity_dominant_poppunk_in_hc"] = round(sum(c.most_common(1)[0][1] for c in by_a.values()) / n, 4) if n else ""
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--levels", default="400 1500 1700 2000 2200")
    ap.add_argument("--min-isolates", type=int, default=20); ap.add_argument("--min-pairs", type=int, default=5)
    a = ap.parse_args()
    O = a.out; T = f"{O}/typing"; os.makedirs(T, exist_ok=True)
    samples = {r["sample"] for r in tsv(f"{O}/samples.tsv")}
    pairs = [p for p in tsv(f"{O}/pairs.tsv") if p.get("status", "ok") == "ok"]
    levels = [int(x) for x in a.levels.split()]
    schemes = {}
    hfile = f"{O}/hiercc/hiercc.HierCC.gz"
    if os.path.exists(hfile):
        with gzip.open(hfile, "rt") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            col = {c: i for i, c in enumerate(h)}
            hc = {L: {} for L in levels}
            idmap = {}
            mpf = f"{O}/hiercc/cgMLST99.id_map.tsv"
            if os.path.exists(mpf):
                idmap = {r["phiercc_id"]: r["sample"] for r in tsv(mpf)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                sid = idmap.get(f[0], f[0])
                if sid not in samples:
                    continue
                for L in levels:
                    k = f"HC{L}"
                    if k in col:
                        hc[L][sid] = f"HC{L}_c{f[col[k]]}"
        for L in levels:
            schemes[f"hc{L}"] = hc[L]
    pfile = f"{O}/poppunk/assign/assign_clusters.csv"
    if os.path.exists(pfile):
        pp = {}
        for r in csv.DictReader(open(pfile)):
            sid = r["Taxon"]
            if sid in samples:
                pp[sid] = f"PP{r['Cluster'].split(';')[0]}"
        schemes["poppunk"] = pp
    summ, clus = [], []
    elig = {}
    for name, m in schemes.items():
        with open(f"{T}/{name}.tsv", "w") as fh:
            fh.write("sample\tgroup\n")
            for s_ in sorted(m):
                fh.write(f"{s_}\t{m[s_]}\n")
        g = collections.defaultdict(set)
        for s_, c in m.items():
            g[c].add(s_)
        ok = []
        for c, mem in g.items():
            np_ = sum(1 for p in pairs if p["index"] in mem and p["recurrent"] in mem)
            e = len(mem) >= a.min_isolates and np_ >= a.min_pairs
            clus.append([name, c, len(mem), np_, int(e)])
            if e:
                ok.append((c, mem))
        elig[name] = ok
        summ.append([name, len(m), len(g), len(ok), sum(len(x[1]) for x in ok),
                     sum(1 for p in pairs if any(p["index"] in x[1] and p["recurrent"] in x[1] for x in ok))])
    with open(f"{T}/typing_summary.tsv", "w") as fh:
        fh.write("scheme\tisolates_typed\tclusters\teligible_clusters(>=%d iso, >=%d pairs)\tisolates_in_eligible\tpairs_in_eligible\n" % (a.min_isolates, a.min_pairs))
        for r in summ:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(f"{T}/typing_clusters.tsv", "w") as fh:
        fh.write("scheme\tcluster\tn_isolates\tn_within_pairs\teligible\n")
        for r in sorted(clus, key=lambda r: (r[0], -r[2])):
            fh.write("\t".join(map(str, r)) + "\n")
    # non-redundant set: finest eligible grouping first; a broader cluster is added only if
    # most of its isolates are not already represented at a finer level (distinct lineage)
    chosen, covered = [], set()
    for L in sorted(levels):
        for c, mem in sorted(elig.get(f"hc{L}", []), key=lambda x: -len(x[1])):
            if len(mem & covered) / len(mem) < 0.5:
                chosen.append([f"hc{L}", c, len(mem), len(mem & covered)]); covered |= mem
    with open(f"{T}/nonredundant_hc_groups.tsv", "w") as fh:
        fh.write("scheme\tcluster\tn_isolates\tn_already_covered_at_finer_level\n")
        for r in chosen:
            fh.write("\t".join(map(str, r)) + "\n")
    if "poppunk" in schemes and f"hc{min(levels)}" in schemes:
        with open(f"{T}/concordance_hc_poppunk.tsv", "w") as fh:
            rows = [(f"hc{L}", concordance(schemes[f"hc{L}"], schemes["poppunk"])) for L in levels if f"hc{L}" in schemes]
            keys = list(rows[0][1])
            fh.write("hc_level\t" + "\t".join(keys) + "\n")
            for n_, r in rows:
                fh.write(n_ + "\t" + "\t".join(str(r[k]) for k in keys) + "\n")
    for r in summ:
        print("\t".join(map(str, r)))
    print(f"non-redundant HierCC set: {len(chosen)} groups -> {T}/nonredundant_hc_groups.tsv")


if __name__ == "__main__":
    main()
