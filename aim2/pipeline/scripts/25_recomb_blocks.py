#!/usr/bin/env python3
"""Recombination events separating each compared isolate pair (after 04 gubbins + 18).

For every comparison in thresholds/comparisons.tsv.gz (chosen schemes), reads the gubbins
recombination_predictions.gff of that (scheme, group) alignment. A block lies on the path between
isolates a and b when its taxa attribute (the descendant leaves of the branch it was inferred on)
contains exactly one of the two. Per pair:
  blocks      number of recombination events separating the pair
  block_snps  SNPs gubbins attributed to those blocks (sum of snp_count)
  block_bp    total length of those blocks (bp, overlapping blocks counted once)
Distances, gaps and record-level data are not read here; output carries only isolate ids.
Output: thresholds/recombination/pair_blocks.tsv
"""
import argparse, os, re
import pandas as pd

TAXA = re.compile(r'taxa="([^"]*)"'); SNP = re.compile(r'snp_count="(\d+)"')


def read_gff(path):
    out = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            t = TAXA.search(f[8]); s = SNP.search(f[8])
            out.append((int(f[3]), int(f[4]), frozenset(x.strip() for x in t.group(1).split(",")) if t else frozenset(),
                        int(s.group(1)) if s else 0))
    return out


def union_bp(iv):
    tot, cur = 0, None
    for a, b in sorted(iv):
        if cur is None or a > cur[1] + 1:
            if cur: tot += cur[1] - cur[0] + 1
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    return tot + (cur[1] - cur[0] + 1 if cur else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--res", required=True); ap.add_argument("--thr", required=True)
    ap.add_argument("--schemes", default="st,hc400,hc1500")
    ap.add_argument("--classes", default="within,between")
    a = ap.parse_args()
    O = f"{a.thr}/recombination"; os.makedirs(O, exist_ok=True)
    D = pd.read_csv(f"{a.thr}/comparisons.tsv.gz", sep="\t")
    D = D[D.scheme.isin(a.schemes.split(",")) & D["class"].isin(a.classes.split(","))]
    rows = []
    for (sch, g), x in D.groupby(["scheme", "group"]):
        gff = f"{a.res}/schemes/{sch}/gubbins/{g}/{g}.recombination_predictions.gff"
        if not os.path.exists(gff):
            print("missing", gff); continue
        B = read_gff(gff)
        for s1, s2, cl, pid in zip(x.sample1, x.sample2, x["class"], x.pair_id):
            sel = [b for b in B if (s1 in b[2]) != (s2 in b[2])]
            rows.append(dict(scheme=sch, group=g, sample1=s1, sample2=s2, cls=cl, pair_id=pid, blocks=len(sel),
                             block_snps=sum(b[3] for b in sel), block_bp=union_bp([(b[0], b[1]) for b in sel]),
                             group_blocks=len(B)))
    R = pd.DataFrame(rows); R.to_csv(f"{O}/pair_blocks.tsv", sep="\t", index=False)
    print(R.groupby(["scheme", "cls"]).blocks.describe().to_string())
    print("->", O)


if __name__ == "__main__":
    main()
