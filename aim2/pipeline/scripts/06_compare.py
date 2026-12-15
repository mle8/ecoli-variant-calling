#!/usr/bin/env python3
"""Final step: collect and compare.

1. ST-group cohort distances (gubbins-masked and unmasked snp-dists), REF_ taxa removed.
2. Index/recurrent pairs: (a) dviONT calls of the recurrent reads vs the index gbff -> variant
   counts by type and replicon (chromosome vs plasmid); (b) when both isolates are in the same
   ST group, their differing sites read directly from the group alignment (same reference
   coordinates for both) and how many of those gubbins masked as recombination.
Outputs in <out>/results/ (tsv + st_snp_summary.xlsx).
"""
import argparse, collections, glob, gzip, os, re, warnings
import pandas as pd

warnings.filterwarnings("ignore")


def read_tsv(p, **kw):
    try:
        return pd.read_csv(p, sep="\t", dtype=str, **kw)
    except (OSError, pd.errors.EmptyDataError):
        return pd.DataFrame()


# ---------------------------------------------------------------- cohort distances
def cohort_distances(S):
    rows = []
    for g in sorted(glob.glob(f"{S}/gubbins/*/")):
        G = os.path.basename(g.rstrip("/"))
        d = {}
        for k in ("unmasked", "masked"):
            p = f"{g}{G}.{k}.snpdists.molten.tsv"
            if not os.path.exists(p):
                continue
            for line in open(p):
                f = line.rstrip("\n").split("\t")
                if len(f) < 3 or f[0] == f[1] or f[0].startswith("REF_") or f[1].startswith("REF_"):
                    continue
                key = tuple(sorted(f[:2]))
                d.setdefault(key, {})[k] = int(f[2])
        for (a, b), v in d.items():
            rows.append({"st_group": G, "sample1": a, "sample2": b,
                         "unmasked": v.get("unmasked"), "masked": v.get("masked")})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- pairs
def gbff_chrom(path):
    best = ("", 0)
    with open(path) as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                f = line.split()
                try:
                    bp = int(f[f.index("bp") - 1])
                except (ValueError, IndexError):
                    continue
                if bp > best[1]:
                    best = (f[1], bp)
    return best[0]


def read_report(p):
    df = read_tsv(p)
    if df.empty:
        return df
    df["POS"] = df["POS"].astype(int)
    return df


def read_recomb(gff):
    regs = []
    if not os.path.exists(gff):
        return regs
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        m = re.search(r'taxa="([^"]*)"', f[8])
        regs.append((int(f[3]), int(f[4]), set(m.group(1).split()) if m else set()))
    return regs


def read_fasta_subset(path, wanted):
    seqs, h, buf = {}, None, []
    if not os.path.exists(path):
        return seqs
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if h in wanted:
                    seqs[h] = "".join(buf)
                h = line[1:].split()[0]; buf = []
            elif h in wanted:
                buf.append(line.strip().upper())
    if h in wanted:
        seqs[h] = "".join(buf)
    return seqs


def cohort_pair_sites(S, pairs):
    """Index/recurrent differences read straight from the ST-group alignment, where every
    isolate is already on the reference's coordinates (no liftover needed).
    A site counts when both bases are A/C/G/T in the unmasked alignment; it is 'masked'
    when gubbins blanked it ('-') in either taxon of the pair."""
    by_group = collections.defaultdict(list)
    for idx, rec, G in pairs:
        by_group[G].append((idx, rec))
    summary, sites = {}, []
    for G, prs in by_group.items():
        want = {x for p in prs for x in p}
        un = read_fasta_subset(f"{S}/aln/{G}/{G}.aln.fasta", want)
        mk = read_fasta_subset(f"{S}/gubbins/{G}/{G}.masked.aln.fasta", want)
        regs = read_recomb(f"{S}/gubbins/{G}/{G}.recombination_predictions.gff")
        for idx, rec in prs:
            if not os.path.exists(f"{S}/aln/{G}/{G}.aln.fasta"):
                summary[(idx, rec)] = {"cohort_note": f"{G} not analysed (< min group size, no reference, or < 3 isolates with reads)"}
                continue
            if idx not in un or rec not in un:
                summary[(idx, rec)] = {"cohort_note": "index and/or recurrent not in the group alignment (no reads or > 25% masked)"}
                continue
            a, b = un[idx], un[rec]
            ma, mb = mk.get(idx), mk.get(rec)
            n_un = n_mask = 0
            for i, (x, y) in enumerate(zip(a, b)):
                if x != y and x in "ACGT" and y in "ACGT":
                    n_un += 1
                    masked = bool(ma and mb and (ma[i] not in "ACGT" or mb[i] not in "ACGT"))
                    n_mask += masked
                    pos = i + 1
                    pr = [f"{s}-{e}" for s, e, tx in regs if s <= pos <= e and (idx in tx or rec in tx)]
                    sites.append({"st_group": G, "index": idx, "recurrent": rec, "ref_pos": pos,
                                  "index_base": x, "recurrent_base": y, "masked_by_gubbins": int(masked),
                                  "recombination_regions": ";".join(pr)})
            summary[(idx, rec)] = {"cohort_pair_snps_unmasked": n_un,
                                   "cohort_pair_snps_masked_by_gubbins": n_mask if mk else None,
                                   "cohort_pair_snps_after_masking": n_un - n_mask if mk else None}
    return summary, pd.DataFrame(sites)


def clair3_counts(vcf, chrom, keep):
    """Raw Clair3 merge_output: non-reference calls by replicon x SNP/indel, FILTER in keep;
    LowQual counted separately so the effect of dviONT's processing is visible."""
    c = {}
    if not os.path.exists(vcf):
        return c
    for line in gzip.open(vcf, "rt"):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        gt = dict(zip(f[8].split(":"), f[9].split(":"))).get("GT", "1") if len(f) > 9 else "1"
        if not any(x.isdigit() and x != "0" for x in gt.replace("|", "/").split("/")):
            continue
        rep = "chrom" if f[0] == chrom or (chrom == "" and "chromosome" in f[0].lower()) else "plasmid"
        t = "snps" if all(len(a) == len(f[3]) for a in f[4].split(",")) else "indels"
        k = f"clair3_{rep}_{t}" if f[6] in keep else (f"clair3_{f[6]}_{rep}_{t}" if f[6] != "RefCall" else None)
        if k:
            c[k] = c.get(k, 0) + 1
    return c


def pairs_table(O, S, cd, keep=("PASS", "LowQual")):
    pj = read_tsv(f"{O}/pair_jobs.tsv")
    if pj.empty:
        return pd.DataFrame(), pd.DataFrame()
    gm = read_tsv(f"{S}/groups/group_members.tsv")
    grp = dict(zip(gm["sample"], gm["group"])) if not gm.empty else {}
    dist = {}
    for _, r in cd.iterrows():
        dist[(r["sample1"], r["sample2"])] = (r["st_group"], r["unmasked"], r["masked"])
    out = []
    for _, x in pj.iterrows():
        P, idx, rec, gbff = x["pair_id"], x["index"], x["query"], x["index_gbff"]
        chrom = gbff_chrom(gbff) if os.path.exists(gbff) else ""
        rp = f"{O}/pairs/{P}/recurrent/{rec}_dviont_report.tsv"
        rr = read_report(rp)
        row = {"pair_id": P, "index": idx, "recurrent": rec, "index_chromosome": chrom,
               "recurrent_called": int(os.path.exists(rp)),
               "index_group": grp.get(idx, ""), "recurrent_group": grp.get(rec, "")}
        if row["recurrent_called"]:
            row["pair_variants_total"] = len(rr)
        if not rr.empty:
            if chrom not in set(rr["CHROM"]):       # dviONT may name records by accession, not LOCUS
                alt = [c for c in rr["CHROM"].unique() if "chromosome" in c.lower()]
                if alt:
                    chrom = alt[0]
                elif rr.groupby("CHROM")["POS"].max().max() > 1_000_000:
                    chrom = rr.groupby("CHROM")["POS"].max().idxmax()
                row["index_chromosome"] = chrom
            rr["replicon"] = rr["CHROM"].map(lambda c: "chromosome" if c == chrom else "plasmid/other")
            for (rep, t), n in rr.groupby(["replicon", "TYPE"]).size().items():
                row[f"{rep}_{t}"] = int(n)
        row.update(clair3_counts(f"{O}/pairs/{P}/recurrent/clair3/merge_output.vcf.gz", row["index_chromosome"] or chrom, keep))
        row["pair_chrom_snps"] = int(((rr["replicon"] == "chromosome") & rr["TYPE"].str.upper().isin(["SNP", "MNP"])).sum()) if not rr.empty else (0 if row["recurrent_called"] else None)
        k = tuple(sorted((idx, rec)))
        if k in dist:
            row["cohort_st_group"], row["cohort_unmasked"], row["cohort_masked"] = dist[k]
        out.append(row)
    pt = pd.DataFrame(out)
    same = [(r["index"], r["recurrent"], r["index_group"]) for _, r in pt.iterrows()
            if r["index_group"] and r["index_group"] == r["recurrent_group"]]
    summ, sites = cohort_pair_sites(S, same)
    for col in ("cohort_pair_snps_unmasked", "cohort_pair_snps_masked_by_gubbins", "cohort_pair_snps_after_masking", "cohort_note"):
        pt[col] = [summ.get((i, r), {}).get(col) for i, r in zip(pt["index"], pt["recurrent"])]
    pt.loc[pt["index_group"] != pt["recurrent_group"], "cohort_note"] = "index and recurrent in different ST groups (or not grouped)"
    return pt, sites


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--scheme-dir", default="")
    ap.add_argument("--keep-filters", default="PASS,LowQual", help="FILTER values counted as raw Clair3 calls in the pair table")
    a = ap.parse_args()
    O = a.out; S = a.scheme_dir or O; R = f"{S}/results"; os.makedirs(R, exist_ok=True)
    sheets = {}
    for n in ("group_summary", "groups_discarded", "mash_gated_out", "references", "pair_st_check", "no_mlst"):
        sheets[n] = read_tsv(f"{S}/groups/{n}.tsv")
    st = [read_tsv(p).assign(group=os.path.basename(os.path.dirname(p))) for p in glob.glob(f"{S}/aln/*/aln_stats.tsv")]
    sheets["aln_stats"] = pd.concat(st, ignore_index=True) if st else pd.DataFrame()
    sens = [read_tsv(p).assign(group=os.path.basename(os.path.dirname(p))) for p in glob.glob(f"{S}/aln/*/*.genotype.sensitivity_af.tsv")]
    if sens:
        sheets["sensitivity_af"] = pd.concat(sens, ignore_index=True)
    cd = cohort_distances(S)
    roles = read_tsv(f"{O}/samples.tsv")
    if not cd.empty and not roles.empty:
        rmap = dict(zip(roles["sample"], roles["role"])); imap = dict(zip(roles["sample"], roles["pair_index_id"]))
        cd["role1"] = cd["sample1"].map(rmap); cd["role2"] = cd["sample2"].map(rmap)
        cd["pair_type"] = ["Within patient" if (imap.get(a) == b or imap.get(b) == a or (imap.get(a) not in ("-", "", None) and imap.get(a) == imap.get(b)))
                           else "Between patients" for a, b in zip(cd["sample1"], cd["sample2"])]
    sheets["st_cohort_distances"] = cd
    pt, vt = pairs_table(O, S, cd, tuple(a.keep_filters.split(",")) + (".",))
    sheets["pairs"] = pt
    for n, df in sheets.items():
        df.to_csv(f"{R}/{n}.tsv", sep="\t", index=False)
    if not vt.empty:
        vt.to_csv(f"{R}/pair_sites_in_cohort_alignment.tsv", sep="\t", index=False)
    with pd.ExcelWriter(f"{R}/st_snp_summary.xlsx") as xw:
        for n, df in sheets.items():
            (df if len(df) < 1_000_000 else df.head(1_000_000)).to_excel(xw, sheet_name=n[:31], index=False)
    print(f"cohort pairs: {len(cd)}  pairs: {len(pt)}")


if __name__ == "__main__":
    main()
