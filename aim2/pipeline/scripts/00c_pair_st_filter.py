#!/usr/bin/env python3
"""Keep only index/recurrent pairs of the same ST (or the same allele profile when the ST is unknown).

Allele calls are normalised from either format: pubMLST 'adk(14)' / 'mdh(~1095)' or mlst '14' / '~1095':
  '14' exact allele | '~1095' novel allele, closest to 1095 | '14?' partial | '-' / '' missing.

Pair decision
  both named STs              same -> kept ; different -> dropped (reinfection)
  any ST unknown ("-")        compare the 7 normalised alleles:
     identical, all called    -> kept   "same allele profile (novel ST)"  = relapse
     an exact allele differs  -> dropped "different allele profile"       = reinfection
     otherwise (only a novel / partial / missing call differs, e.g. 1095 vs ~1095)
                              -> kept, flagged "unresolved: novel/partial allele" (the SNP
                                 distance decides; review these)
A dropped pair: the recurrent isolate (and the index, if it has no remaining pair) becomes
'control' (index non-recurrent) in samples.tsv.

Also writes unknown_st_profiles.tsv: every isolate without a named ST, its normalised profile,
the isolates with an identical profile, and the named STs in the cohort it is a single-locus
variant of (these are the SLV groups it can join).
Note: two '~1095' calls are the same *closest* allele, not necessarily the same sequence; confirm
with `mlst --novel novel.fa` if it matters.

Idempotent: the first run saves samples.prefilter.tsv / pairs.prefilter.tsv and every run starts
from those. Writes pair_st_filter.tsv (one row per original pair, with the decision).
"""
import argparse, collections, csv, os, re, shutil



def read(path):
    with open(path) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return r.fieldnames, list(r)


def write(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)


def norm(x):
    m = re.search(r"\(([^)]*)\)", x or "")
    v = (m.group(1) if m else (x or "")).strip()
    return "-" if v in ("", "-", "?", "NA") else v


def kind(v):
    return "exact" if v.isdigit() else "missing" if v == "-" else "novel" if v.startswith("~") else "partial"


def compare(a, b):
    """-> (n exact-vs-exact differences, n other differences, identical_and_all_called)"""
    ex = oth = 0
    for x, y in zip(a, b):
        if x == y and x != "-":
            continue
        if kind(x) == "exact" and kind(y) == "exact":
            ex += 1
        else:
            oth += 1
    return ex, oth, ex == 0 and oth == 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True); ap.add_argument("--pubmlst", required=True)
    a = ap.parse_args()
    S, P = f"{a.out}/samples.tsv", f"{a.out}/pairs.tsv"
    for f in (S, P):
        b = f.replace(".tsv", ".prefilter.tsv")
        if not os.path.exists(b):
            shutil.copy(f, b)
    scol, samples = read(S.replace(".tsv", ".prefilter.tsv"))
    pcol, pairs = read(P.replace(".tsv", ".prefilter.tsv"))
    _, prof = read(a.pubmlst)
    st, al = {}, {}
    for r in prof:
        sid = re.sub(r"\.(fna|fasta|fa)$", "", r["species_id"])
        st[sid] = r["sequence_type"].strip() if r["sequence_type"].strip().isdigit() else ""
        al[sid] = tuple(norm(r[k]) for k in sorted(k for k in r if k.startswith("allele")))
    keep, report = [], []
    for p in pairs:
        i, q = p["index"], p["recurrent"]
        si, sq = st.get(i, ""), st.get(q, "")
        if p.get("status", "ok") != "ok":
            report.append([p["pair_id"], i, q, si, sq, "", "", p.get("status", ""), "dropped: incomplete pair"]); continue
        pi, pq = al.get(i), al.get(q)
        if si and sq:
            ok, why = si == sq, ("same ST" if si == sq else f"different ST ({si} vs {sq})")
        elif pi is None or pq is None:
            ok, why = True, "no MLST row (kept, review)"
        else:
            ex, oth, same = compare(pi, pq)
            if same:
                ok, why = True, "same allele profile (novel ST)"
            elif ex:
                ok, why = False, f"different allele profile ({ex} exact allele(s) differ)"
            else:
                ok, why = True, f"unresolved: {oth} novel/partial/missing allele(s) differ (kept, review)"
        report.append([p["pair_id"], i, q, si or "-", sq or "-", "/".join(pi or ()), "/".join(pq or ()), why,
                       "kept" if ok else "dropped: recurrent -> control"])
        if ok:
            keep.append(p)
    still_index = {p["index"] for p in keep}
    still_rec = {p["recurrent"] for p in keep}
    changed = 0
    for r in samples:
        s = r["sample"]
        if r["role"] == "recurrent" and s not in still_rec:
            r["role"], r["pair_index_id"] = "control", "-"; changed += 1
        elif r["role"] == "index" and s not in still_index:
            r["role"], r["pair_index_id"] = "control", "-"; changed += 1
    write(S, scol, samples); write(P, pcol, keep)
    with open(f"{a.out}/pair_st_filter.tsv", "w") as fh:
        fh.write("pair_id\tindex\trecurrent\tindex_ST\trecurrent_ST\tindex_alleles\trecurrent_alleles\tst_check\tdecision\n")
        for r in report:
            fh.write("\t".join(r) + "\n")

    # --- isolates without a named ST: identical profiles + SLV of named STs -----------------
    cohort = {r["sample"]: r for r in samples}
    named = collections.defaultdict(set)
    for s in cohort:
        if st.get(s):
            named[st[s]].add(al[s])
    unk = [s for s in cohort if s in al and not st.get(s)]
    byprof = collections.defaultdict(list)
    for s in unk:
        byprof[al[s]].append(s)
    with open(f"{a.out}/unknown_st_profiles.tsv", "w") as fh:
        fh.write("sample\trole\tpair_index_id\talleles\tidentical_profile_isolates\tSLV_of_named_STs_in_cohort\n")
        for s in sorted(unk, key=lambda x: (al[x], x)):
            same = [x for x in byprof[al[s]] if x != s]
            slv = sorted({t for t, ps in named.items() for p_ in ps if sum(compare(al[s], p_)[:2]) <= 1},
                         key=lambda t: int(t))
            fh.write(f"{s}\t{cohort[s]['role']}\t{cohort[s].get('pair_index_id', '')}\t{'/'.join(al[s])}\t"
                     f"{','.join(same) or '-'}\t{','.join(slv) or '-'}\n")
    n_drop = sum(r[8].startswith("dropped: recurrent") for r in report)
    n_inc = sum(r[8] == "dropped: incomplete pair" for r in report)
    c = collections.Counter(r[7].split(" (")[0].split(":")[0] for r in report)
    multi = {}
    for p in keep:
        multi.setdefault(p["index"], []).append(p["recurrent"])
    multi = {k: v for k, v in multi.items() if len(v) > 1}
    print(f"pairs: {len(pairs)} -> kept {len(keep)} (dropped {n_drop} different ST/profile, {n_inc} incomplete); "
          f"roles changed to control: {changed}")
    print("  " + "; ".join(f"{k}: {v}" for k, v in c.most_common()))
    print(f"isolates without a named ST: {len(unk)} ({sum(len(v) > 1 for v in byprof.values())} identical-profile sets) "
          f"-> unknown_st_profiles.tsv")
    if multi:
        print("index isolates with >1 same-ST recurrent (all kept):", multi)


if __name__ == "__main__":
    main()
