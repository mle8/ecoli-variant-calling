#!/usr/bin/env python3
"""Phase 2 step 1: ST groups (mode st = exact ST [default]; slv / slv_mash optional), Mash gate
around each group reference, breakdown, reference choice,
and the job lists for dviONT. Standard library only.

Inputs : samples.tsv + pairs.tsv, pubMLST results, CheckM2 quality_report.tsv,
         mash all-vs-all chromosome distances.
Outputs (in <out>/groups):
  group_members.tsv     sample -> group, ST, role, reads, CheckM2, reference flags
  group_summary.tsv     one row per group: size, roles, STs, max internal allele difference, kept?
  mash_gated_out.tsv    members dropped because their mash distance to the reference > --mash-gate
  groups_discarded.tsv  groups with < MIN_GROUP isolates (recorded, not analysed)
  references.tsv        chosen reference per kept group + why candidates ahead of it failed
  <G>/ref.fasta         reference chromosome only
  call_jobs.tsv         group, sample, reads, ref  (stage: dviONT call array)
  group_list.tsv        kept groups (stage: alignment + gubbins arrays)
  pair_jobs.tsv         pair, recurrent sample, reads, index gbff (stage: pair calling array)
  pair_st_check.tsv     ST concordance of every index/recurrent pair
  no_mlst.tsv           isolates without a usable pubMLST profile
and <out>/counts.env.
"""
import argparse, os, re, statistics, collections



def tsv(path):
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def allele_val(x):
    """normalised allele call: '14' exact, '~1095' novel (closest 1095), '14?' partial, None missing.
    pubMLST 'adk(14)' and mlst '14' give the same token, so identical profiles compare equal
    whichever tool typed them; two different novel alleles at a locus no longer look identical."""
    m = re.search(r"\(([^)]*)\)", x or "")
    v = (m.group(1) if m else (x or "")).strip()
    return None if v in ("", "-", "?", "NA") else v


def read_pubmlst(path):
    prof = {}
    for r in tsv(path):
        sid = re.sub(r"\.(fna|fasta|fa)$", "", r.get("species_id", ""))
        al = [allele_val(r[k]) for k in sorted(k for k in r if k.startswith("allele"))]
        st = r.get("sequence_type", "").strip()
        prof[sid] = {"ST": st if st.isdigit() else "", "alleles": tuple(al), "species": r.get("species", ""),
                     "raw": [r[k] for k in sorted(k for k in r if k.startswith("allele"))]}
    return prof


def diff(a, b):
    """loci that differ; a missing call counts as a difference (cannot show identity)"""
    return sum(1 for x, y in zip(a, b) if x is None or y is None or x != y)


def read_mash(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 3:
                continue
            a = os.path.basename(f[0]).rsplit(".", 1)[0]
            b = os.path.basename(f[1]).rsplit(".", 1)[0]
            d[(a, b)] = float(f[2])
    return d


def main():
    ap = argparse.ArgumentParser()
    for k in ("--out", "--pubmlst", "--checkm2", "--mash"):
        ap.add_argument(k, required=True)
    ap.add_argument("--scheme-dir", default="", help="per-scheme output dir (groups/ goes here); default --out")
    ap.add_argument("--min-group", type=int, default=5)
    ap.add_argument("--min-completeness", type=float, default=99)
    ap.add_argument("--max-contamination", type=float, default=2)
    ap.add_argument("--min-chrom", type=int, default=4500000)
    ap.add_argument("--require-circular", type=int, default=1)
    ap.add_argument("--require-qc", type=int, default=1)
    ap.add_argument("--groups-file", default="", help="mode external: TSV sample<TAB>group (HierCC level, PopPUNK cluster, ...)")
    ap.add_argument("--min-pairs", type=int, default=0, help="keep a group only with >= this many within-patient index/recurrent pairs inside it")
    ap.add_argument("--mode", choices=["st", "slv", "slv_mash", "external"], default="st",
                    help="st: exact ST; slv: single-linkage <=1 allele; slv_mash: SLV links only within --mash-gate")
    ap.add_argument("--mash-gate", type=float, default=0.005,
                    help="members whose chromosome mash distance to the group reference exceeds this are left out")
    ap.add_argument("--reuse-calls", default="",
                    help="TSV ref_sample<TAB>sample of dviONT calls that exist or are already planned by earlier "
                         "schemes; a passing reference candidate that already covers members is preferred over the "
                         "medoid (fewer new calls; nested HC / SLV / PopPUNK groups share one reference)")
    ap.add_argument("--reuse-min-frac", type=float, default=0.25,
                    help="reuse a reference only if it already covers >= this fraction of the group's members")
    a = ap.parse_args()
    SCH = a.scheme_dir or a.out
    G = os.path.join(SCH, "groups"); os.makedirs(G, exist_ok=True)
    REFS = os.path.join(a.out, "refs"); os.makedirs(REFS, exist_ok=True)

    samples = {r["sample"]: r for r in tsv(os.path.join(a.out, "samples.tsv"))}
    pairs = tsv(os.path.join(a.out, "pairs.tsv"))
    prof = read_pubmlst(a.pubmlst)
    ck = {}
    if os.path.exists(a.checkm2):
        for r in tsv(a.checkm2):
            ck[r["Name"]] = (float(r["Completeness"]), float(r["Contamination"]))
    mash = read_mash(a.mash) if os.path.exists(a.mash) else {}
    mash = {(x, y): v for (x, y), v in mash.items()}
    mash = {(x.replace("_chromosome", ""), y.replace("_chromosome", "")): v for (x, y), v in mash.items()}

    # --- pair ST concordance -------------
    excluded = {}
    with open(os.path.join(G, "pair_st_check.tsv"), "w") as fh:
        fh.write("pair_id\tindex\trecurrent\tindex_ST\trecurrent_ST\tallele_diff\tstatus\n")
        for p in pairs:
            i, r = p["index"], p["recurrent"]
            pi, pr = prof.get(i), prof.get(r)
            if not pi or not pr:
                st = "no pubMLST"; dd = ""
            else:
                dd = diff(pi["alleles"], pr["alleles"])
                st = ("same ST" if pi["ST"] and pi["ST"] == pr["ST"] else
                      "same novel profile" if not pi["ST"] and pi["raw"] == pr["raw"] else f"{dd} allele(s) differ")
            fh.write(f"{p['pair_id']}\t{i}\t{r}\t{pi['ST'] if pi else ''}\t{pr['ST'] if pr else ''}\t{dd}\t{st}\n")

    # --- single-linkage SLV grouping ---------------------------------------------------
    ids = [s for s in samples if s in prof and s not in excluded
           and sum(v is not None for v in prof[s]["alleles"]) >= 6]          # >= 6 loci called (exact or novel)
    with open(os.path.join(G, "no_mlst.tsv"), "w") as fh:
        fh.write("sample\treason\n")
        for s in samples:
            if s in excluded:
                fh.write(f"{s}\t{excluded[s]}\n")
            elif s not in prof:
                fh.write(f"{s}\tno pubMLST row\n")
            elif s not in ids:
                fh.write(f"{s}\tfewer than 6 typed alleles ({','.join(prof[s]['raw'])})\n")
    parent = {s: s for s in ids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[ry] = rx
    profs = collections.defaultdict(list)
    for s in ids:
        profs[prof[s]["alleles"]].append(s)
    for members_ in profs.values():                      # identical profiles always group
        for s in members_[1:]:
            union(members_[0], s)
    novel_rows = []
    if a.mode == "st":                                   # exact ST (named STs; novel profiles by profile)
        by_st = collections.defaultdict(list)
        for s in ids:
            if prof[s]["ST"]:
                by_st[prof[s]["ST"]].append(s)
        for m_ in by_st.values():
            for s in m_[1:]:
                union(m_[0], s)
        # Novel profiles (pubMLST ST "-": a novel/inexact allele such as mdh(~1095), or a new
        # combination of known alleles) join the named ST they are a single-locus variant of.
        # Several candidates (e.g. 131 / 14261 / 8189 differ only at the locus that is novel) ->
        # the ST whose members have the lowest median mash distance. Logged in novel_assigned.tsv.
        st_prof = {st: prof[m_[0]]["alleles"] for st, m_ in by_st.items()}
        for s in ids:
            if prof[s]["ST"]:
                continue
            al = prof[s]["alleles"]
            hits = [st for st, p_ in st_prof.items() if diff(al, p_) <= 1]
            med = {}
            for st in hits:
                dd = sorted(mash[(s, m)] for m in by_st[st] if (s, m) in mash)
                med[st] = dd[len(dd) // 2] if dd else None
            pick = None
            if len(hits) == 1:
                pick, how = hits[0], "only single-locus-variant ST"
            elif hits and any(v is not None for v in med.values()):
                pick = min((v, st) for st, v in med.items() if v is not None)[1]
                how = "nearest by median mash among SLV STs"
            else:
                how = "no SLV named ST: own group" if not hits else "ambiguous, no mash: own group"
            novel_rows.append([s, ";".join(prof[s]["raw"]),
                               ",".join(f"{st}({med[st]:.5f})" if med.get(st) is not None else st for st in hits) or "-",
                               pick or "-", how])
            if pick:
                union(by_st[pick][0], s)
    else:
        keys = list(profs)
        for x in range(len(keys)):
            for y in range(x + 1, len(keys)):
                if diff(keys[x], keys[y]) > 1:
                    continue
                if a.mode == "slv":
                    union(profs[keys[x]][0], profs[keys[y]][0])
                else:                                    # slv_mash: SLV link only between isolates within the gate
                    for p in profs[keys[x]]:
                        for q in profs[keys[y]]:
                            if mash.get((p, q), 1.0) <= a.mash_gate:
                                union(p, q)
    comp = collections.defaultdict(list)
    for s in ids:
        comp[find(s)].append(s)
    groups = sorted(comp.values(), key=lambda m: (-len(m), sorted(m)[0]))
    ext_name = {}
    if a.mode == "external":                              # groups given (HierCC / PopPUNK), no MLST needed
        eg = collections.defaultdict(list)
        for r in tsv(a.groups_file):
            sid = r["sample"]
            if sid in samples and sid not in excluded and r.get("group", "") not in ("", "-", "NA"):
                eg[r["group"]].append(sid)
        groups = sorted(eg.values(), key=lambda m: (-len(m), sorted(m)[0]))
        ext_name = {id(m): g for g, m in eg.items()}
        ids = [s for m in groups for s in m]
    _blank = {"ST": "", "alleles": (), "raw": []}
    have_calls = collections.defaultdict(set)          # reference -> samples already called / planned against it
    if a.reuse_calls and os.path.exists(a.reuse_calls):
        for line in open(a.reuse_calls):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] != "ref_sample":
                have_calls[f[0]].add(f[1])

    summ, members, refs, call_jobs, kept, gate_rows = [], [], [], [], [], []
    for gi, mem in enumerate(groups, 1):
        sts = collections.Counter(prof.get(s, _blank)["ST"] or "novel" for s in mem)
        top = sts.most_common(1)[0][0]
        gid = f"{ext_name[id(mem)]}" if a.mode == "external" else f"G{gi:03d}_ST{top}"
        maxd = max((diff(prof[x]["alleles"], prof[y]["alleles"]) for x in mem for y in mem if x in prof and y in prof), default=0)
        mset = set(mem)
        n_pairs = sum(1 for p in pairs if p.get("status", "ok") == "ok" and p["index"] in mset and p["recurrent"] in mset)
        roles = collections.Counter(samples[s]["role"] for s in mem)
        with_reads = [s for s in mem if samples[s]["ont_reads"] != "-"]
        keep = len(mem) >= a.min_group and n_pairs >= a.min_pairs
        row = {"group": gid, "n": len(mem), "n_index": roles.get("index", 0), "n_recurrent": roles.get("recurrent", 0),
               "n_control": roles.get("control", 0), "n_unknown_role": roles.get("unknown", 0),
               "n_with_ont_reads": len(with_reads), "STs": ";".join(f"{k}:{v}" for k, v in sts.most_common()),
               "max_allele_diff_within": maxd, "n_within_pairs": n_pairs, "kept": int(keep), "reference": "",
               "n_mash_gated_out": 0, "n_analysed": 0, "note": ""}
        # reference: most central by median mash distance among candidates that pass
        if keep:
            med = {}
            for s in mem:
                ds = [mash[(s, t)] for t in mem if t != s and (s, t) in mash]
                med[s] = statistics.median(ds) if ds else float("inf")
            why, chosen, passing = [], None, []
            for s in sorted(mem, key=lambda x: (med[x], x)):
                r = samples[s]; c = ck.get(s)
                fails = []
                if c is None: fails.append("no CheckM2")
                else:
                    if c[0] < a.min_completeness: fails.append(f"completeness {c[0]}")
                    if c[1] > a.max_contamination: fails.append(f"contamination {c[1]}")
                if int(r["chrom_bp"]) < a.min_chrom: fails.append(f"chromosome {r['chrom_bp']} bp")
                if a.require_circular and r["chrom_topology"] != "circular": fails.append(f"chromosome {r['chrom_topology'] or 'topology unknown'}")
                if a.require_qc and r["qc_no_pilon"] != "1": fails.append("pilon headers (not QC'd)")
                if med[s] == float("inf"): fails.append("no mash distances")
                if fails:
                    why.append(f"{s}({';'.join(fails)})")
                    continue
                if chosen is None:
                    chosen, n_ahead = s, len(why)
                passing.append(s)
            reuse_note = ""
            if chosen and have_calls:
                ng = lambda r_: sum(1 for t in mem if t != r_ and mash.get((r_, t), 1.0) > a.mash_gate)
                best = max(((len(have_calls[r_] & mset), -med[r_], r_) for r_ in passing if r_ in have_calls), default=None)
                if best and best[2] != chosen and best[0] >= a.reuse_min_frac * len(mem) and ng(best[2]) <= ng(chosen):
                    reuse_note = f"reference reused ({best[0]}/{len(mem)} members already called; medoid was {chosen})"
                    chosen = best[2]
            if chosen:
                why = why[:n_ahead]
            if chosen:
                gated = [s for s in mem if s != chosen and mash.get((chosen, s), 1.0) > a.mash_gate]
                for s in gated:
                    gate_rows.append([gid, s, prof.get(s, _blank)["ST"] or "novel", samples[s]["role"], chosen,
                                      round(mash.get((chosen, s), float("nan")), 5)])
                with_reads = [s for s in with_reads if s not in gated]
                row["n_mash_gated_out"] = len(gated)
                row["n_analysed"] = len(with_reads)
                if len(mem) - len(gated) < a.min_group:
                    row["note"] = f"< {a.min_group} isolates within mash {a.mash_gate} of the reference"
                    row["kept"] = 0
                    refs.append([gid, chosen, round(med[chosen], 6), samples[chosen]["chrom_bp"],
                                 ck[chosen][0], ck[chosen][1], len(why), " | ".join(why[:20])])
                    chosen = None
            if chosen:
                ref_fa = os.path.join(REFS, f"{chosen}.fasta")       # shared across schemes
                if not os.path.exists(ref_fa):
                    with open(samples[chosen]["chrom_fasta"]) as src, open(ref_fa, "w") as dst:
                        for line in src:
                            dst.write(f">{chosen}_chromosome\n" if line.startswith(">") else line)
                row["reference"] = chosen
                if reuse_note:
                    row["note"] = reuse_note
                refs.append([gid, chosen, round(med[chosen], 6), samples[chosen]["chrom_bp"],
                             ck[chosen][0], ck[chosen][1], len(why), " | ".join(why[:20])])
                if len(with_reads) < 3:
                    row["note"] = "fewer than 3 isolates with ONT reads: no gubbins"
                else:
                    kept.append([gid, chosen, len(with_reads)])
                    for s in with_reads:
                        call_jobs.append([gid, s, samples[s]["ont_reads"], ref_fa, chosen])
            elif not row["note"]:
                row["note"] = "no member passes reference criteria"
                refs.append([gid, "", "", "", "", "", len(why), " | ".join(why[:20])])
        else:
            row["note"] = f"discarded: < {a.min_group} isolates" if len(mem) < a.min_group else f"discarded: < {a.min_pairs} within-patient pairs"
        summ.append(row)
        for s in mem:
            c = ck.get(s, ("", ""))
            members.append([gid, s, prof.get(s, _blank)["ST"] or "novel", samples[s]["role"], samples[s]["pair_index_id"],
                            int(samples[s]["ont_reads"] != "-"), c[0], c[1], samples[s]["chrom_bp"],
                            samples[s]["chrom_topology"], samples[s]["qc_no_pilon"], int(row["reference"] == s)])

    def w(name, header, rows):
        with open(os.path.join(G, name), "w") as fh:
            fh.write("\t".join(header) + "\n")
            for r in rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
    h = list(summ[0].keys()) if summ else ["group"]
    w("group_summary.tsv", h, [[r[k] for k in h] for r in summ])
    w("groups_discarded.tsv", h, [[r[k] for k in h] for r in summ if not r["kept"]])
    w("group_members.tsv", ["group", "sample", "ST", "role", "pair_index_id", "has_ont_reads", "checkm2_completeness",
                            "checkm2_contamination", "chrom_bp", "chrom_topology", "qc_no_pilon", "is_reference"], members)
    w("references.tsv", ["group", "reference", "median_mash_dist", "chrom_bp", "completeness", "contamination",
                         "n_more_central_rejected", "rejected (reason)"], refs)
    w("call_jobs.tsv", ["group", "sample", "reads", "ref", "ref_sample"], call_jobs)
    w("mash_gated_out.tsv", ["group", "sample", "ST", "role", "reference", "mash_dist_to_reference"], gate_rows)
    w("novel_assigned.tsv", ["sample", "pubmlst_alleles", "slv_named_STs(median_mash)", "assigned_ST", "how"], novel_rows)
    w("group_list.tsv", ["group", "reference", "n_samples"], kept)

    pj = []
    for p in pairs:
        if p["status"] != "ok" or p["index_gbff"] == "-" or p["recurrent"] in excluded:
            continue
        if p["recurrent_reads"] != "-":
            pj.append([p["pair_id"], p["index"], p["recurrent"], "recurrent", p["recurrent_reads"], p["index_gbff"]])
    w("pair_jobs.tsv", ["pair_id", "index", "query", "kind", "reads", "index_gbff"], pj)
    with open(os.path.join(a.out, "pair_jobs.tsv"), "w") as fh:          # scheme-independent
        fh.write("pair_id\tindex\tquery\tkind\treads\tindex_gbff\n")
        for r in pj:
            fh.write("\t".join(map(str, r)) + "\n")

    with open(os.path.join(SCH, "counts.env"), "w") as fh:
        fh.write(f"N_CALLS={len(call_jobs)}\nN_GROUPS={len(kept)}\nN_PAIRJOBS={len(pj)}\n")
    nk = sum(r["kept"] for r in summ)
    print(f"mode: {a.mode}  mash gate: {a.mash_gate}")
    print(f"isolates grouped: {len(ids)} / {len(samples)} (no usable MLST: {len(samples) - len(ids)})")
    print(f"groups: {len(summ)}  (>= {a.min_group}: {nk}; discarded: {len(summ) - nk} groups / "
          f"{sum(r['n'] for r in summ if not r['kept'])} isolates)")
    for r in summ:
        if r["kept"] or r["n_mash_gated_out"]:
            print(f"  {r['group']:<16} n={r['n']:<4} idx={r['n_index']} rec={r['n_recurrent']} ctl={r['n_control']} "
                  f"reads={r['n_with_ont_reads']} gated_out={r['n_mash_gated_out']} analysed={r['n_analysed']} STs={r['STs']} maxdiff={r['max_allele_diff_within']} ref={r['reference'] or '-'} {r['note']}")
    print(f"dviONT calls: {len(call_jobs)} in {len(kept)} groups; pair jobs: {len(pj)}")
    if excluded:
        print("EXCLUDED:", excluded)


if __name__ == "__main__":
    main()
