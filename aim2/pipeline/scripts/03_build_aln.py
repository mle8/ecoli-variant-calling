#!/usr/bin/env python3
"""Per group: reference-length pseudo-alignment for gubbins (see cohort_genotype.py).

  * candidate SNP sites = every SNP called in any isolate of the group, from the chosen VCF source
      --vcf-source filtered : dviONT <S>_filtered.sorted.vcf.gz (falls back to clair3 if absent)
      --vcf-source clair3   : raw Clair3 clair3/merge_output.vcf.gz, FILTER in --keep-filters
  * every isolate is genotyped at every candidate site from its own BAM (reads with MAPQ >=
    --min-mapq): majority base if >= --min-af of >= --min-depth reads, else N
  * every other position: REF where >= --min-depth such reads cover it, else N
  Per-isolate concordance with its own calls and an AF-threshold sensitivity table
  (--sensitivity-af) are written next to the alignment.

The reference itself is the first taxon, named REF_<reference sample>.
Samples with > --max-masked of the reference masked are left out (listed in aln_stats.tsv).
Needs pysam (dviont env).
"""
import argparse, csv, os, sys


def read_fasta1(path):
    h, s = None, []
    for line in open(path):
        if line.startswith(">"):
            if h:
                break
            h = line[1:].split()[0]
        else:
            s.append(line.strip().upper())
    return h, "".join(s)


def pick_vcf(d, s, source):
    order = {"filtered": [("filtered", f"{d}/{s}_filtered.sorted.vcf.gz"), ("clair3", f"{d}/clair3/merge_output.vcf.gz")],
             "clair3": [("clair3", f"{d}/clair3/merge_output.vcf.gz")]}[source]
    for name, p in order:
        if os.path.exists(p):
            return name, p
    return "", None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--scheme-dir", required=True)
    ap.add_argument("--group", required=True)
    ap.add_argument("--min-depth", type=int, default=10)
    ap.add_argument("--max-masked", type=float, default=0.25)
    ap.add_argument("--vcf-source", choices=["filtered", "clair3"], default="filtered")
    ap.add_argument("--keep-filters", default="PASS,LowQual", help="clair3 source: comma-separated FILTER values to apply")
    ap.add_argument("--min-af", type=float, default=0.8)
    ap.add_argument("--min-mapq", type=int, default=5)
    ap.add_argument("--max-depth-factor", type=float, default=0)
    ap.add_argument("--sensitivity-af", default="0.7,0.9")
    ap.add_argument("--threads", type=int, default=1)
    a = ap.parse_args()
    G = a.group
    jobs = [l.rstrip("\n").split("\t") for l in open(f"{a.scheme_dir}/groups/call_jobs.tsv")][1:]
    jobs = [j for j in jobs if j[0] == G]
    samples = [j[1] for j in jobs]
    ref_path, ref_sample = jobs[0][3], jobs[0][4]
    chrom, ref = read_fasta1(ref_path)
    refname = chrom.replace("_chromosome", "")
    od = f"{a.scheme_dir}/aln/{G}"; os.makedirs(od, exist_ok=True)
    stats, seqs = [], [(f"REF_{refname}", ref)]
    keep = ("PASS", ".") if a.vcf_source == "filtered" else tuple(x for x in a.keep_filters.split(",") if x != "RefCall") + (".",)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import cohort_genotype as cg
    rows, srcs = [], {}
    for s in samples:
        d = f"{a.out}/calls/{ref_sample}/{s}"
        (src, vcf), bam = pick_vcf(d, s, a.vcf_source), f"{d}/{s}_aln_sort.bam"
        if not vcf or not os.path.exists(bam):
            stats.append([s, "", "", "", "", "", f"missing dviONT/{a.vcf_source} output", 0]); continue
        rows.append(f"{s}\t{bam}\t{vcf}"); srcs[s] = src
    with open(f"{od}/genotype_samples.tsv", "w") as fh:
        fh.write("\n".join(rows) + "\n")
    pre = f"{od}/{G}.genotype"
    args = ["--ref", ref_path, "--samples", f"{od}/genotype_samples.tsv", "--out-prefix", pre,
            "--keep-filters", ",".join(keep), "--min-depth", str(max(a.min_depth, 1)), "--min-af", str(a.min_af),
            "--min-mapq", str(a.min_mapq), "--max-depth-factor", str(a.max_depth_factor), "--threads", str(a.threads)]
    if a.sensitivity_af:
        args += ["--sensitivity-af", a.sensitivity_af]
    cg.main(args)
    gst = {r["sample"]: r for r in csv.DictReader(open(f"{pre}.genotype_stats.tsv"), delimiter="\t")}
    name = None
    for line in open(f"{pre}.aln.fasta"):
        if line.startswith(">"):
            name = line[1:].strip(); continue
        x = line.strip()
        r = gst.get(name, {})
        frac = float(r.get("frac_N") or 1)
        use = frac <= a.max_masked and len(x) == len(ref)
        note = [] if use else [f"masked fraction > {a.max_masked}"]
        if srcs.get(name) != a.vcf_source:
            note.append(f"{a.vcf_source} VCF missing; used {srcs.get(name)}")
        stats.append([name, srcs.get(name, ""), r.get("sites_alt", ""), "", r.get("n_lowdepth", ""), round(frac, 4),
                      "; ".join(note), int(use), r.get("sites_N_mixed", ""), r.get("clair3_snps", ""),
                      r.get("clair3_confirmed", ""), r.get("clair3_overturned_to_ref", ""), r.get("clair3_masked_N", ""),
                      r.get("alt_recovered_not_called", "")])
        if use:
            seqs.append((name, x))
    os.remove(f"{pre}.aln.fasta")          # the final alignment below (with REF_ row, masked samples dropped) replaces it
    if any(len(x) != len(ref) for _, x in seqs):
        sys.exit("ERROR: alignment length mismatch")
    with open(f"{od}/{G}.aln.fasta", "w") as fh:
        for n, x in seqs:
            fh.write(f">{n}\n" + "\n".join(x[i:i + 80] for i in range(0, len(x), 80)) + "\n")
    with open(f"{od}/aln_stats.tsv", "w") as fh:
        fh.write("sample\tvcf_source\tsnps_applied\tindels_masked\tlow_depth_masked\tfrac_N\tnote\tin_alignment"
                 + ("\tsites_N_mixed\tclair3_snps\tclair3_confirmed\tclair3_overturned_to_ref\tclair3_masked_N\talt_recovered_not_called"
                    if a.method == "genotype" else "") + "\n")
        for r in stats:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{G}: {len(seqs) - 1}/{len(samples)} samples in alignment ({len(ref)} bp, reference {refname}, "
          f"{a.vcf_source} VCFs, method {a.method})")
    if len(seqs) < 4:
        sys.exit(f"ERROR: {G} has fewer than 3 usable samples")


if __name__ == "__main__":
    main()
