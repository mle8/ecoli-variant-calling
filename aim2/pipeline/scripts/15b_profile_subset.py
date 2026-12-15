#!/usr/bin/env python3
"""Build the cgMLST99 profile for pHierCC from a chewBBACA ExtractCgMLST cgMLST99 table.
Sample ids: genome file name without extension.
pHierCC needs integer ids: the profile gets 1..n and <out>.id_map.tsv maps them back
(17_typing_groups.py reads it).
Non-integer calls (LNF, PLOT, ASM, ALM, NIPH, INF- prefixes) -> 0 = missing for pHierCC.
"""
import argparse, os, re, csv


def clean(v):
    v = v.strip()
    v = v[4:] if v.startswith("INF-") else v
    return v if v.isdigit() else "0"


def read(path):
    with open(path) as fh:
        r = csv.reader(fh, delimiter="\t")
        h = next(r)
        return h, list(r)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profile", required=True, help="cgMLST99 table from chewBBACA ExtractCgMLST")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    h, rows = read(a.profile)
    loci = h[1:]
    with open(a.out, "w") as fh, open(re.sub(r"\.tsv$", "", a.out) + ".id_map.tsv", "w") as mp:
        fh.write("#ST\t" + "\t".join(loci) + "\n"); mp.write("phiercc_id\tsample\n")
        for n, r in enumerate(rows, 1):
            sid = re.sub(r"\.(fna|fasta|fa)$", "", os.path.basename(r[0]))
            fh.write(f"{n}\t" + "\t".join(clean(v) for v in r[1:]) + "\n"); mp.write(f"{n}\t{sid}\n")
    print(f"{len(rows)} profiles x {len(loci)} loci -> {a.out}")


if __name__ == "__main__":
    main()
