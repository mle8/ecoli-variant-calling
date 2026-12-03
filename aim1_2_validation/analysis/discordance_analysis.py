#!/usr/bin/env python3
# Compare atomized outlier SNPs and review Illumina evidence and ONT structural context.
# Inputs: pair/reference identifiers, an index FASTA, two VCFs and both BAMs.
# Outputs: atomized VCFs, position/evidence tables, review loci and overlap summaries.

import argparse
import csv
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path


def require(name):
    if shutil.which(name) is None:
        raise RuntimeError(f"Required program not found on PATH: {name}")


def run(cmd, stdout=None):
    print("+", " ".join(map(str, cmd)), file=sys.stderr)
    if stdout is None:
        subprocess.run(list(map(str, cmd)), check=True)
    else:
        with Path(stdout).open("w") as handle:
            subprocess.run(list(map(str, cmd)), check=True, stdout=handle)


def ensure_fasta_index(reference):
    fai = Path(str(reference) + ".fai")
    if not fai.exists():
        run(["samtools", "faidx", reference])
    return fai


def ensure_bam_index(bam):
    bai = Path(str(bam) + ".bai")
    alt_bai = bam.with_suffix(".bai")
    if not bai.exists() and not alt_bai.exists():
        run(["samtools", "index", bam])


def normalize_atomize(input_vcf, reference, chromosome, prefix):
    atomized = Path(str(prefix) + ".atomized.vcf.gz")
    snps = Path(str(prefix) + ".atomized.chromosome.snps.vcf.gz")

    run([
        "bcftools", "norm",
        "-f", reference,
        "-a", "--atom-overlaps", ".",
        "-m", "-any",
        input_vcf,
        "-Oz", "-o", atomized,
    ])
    run(["bcftools", "index", "-f", "-t", atomized])

    run([
        "bcftools", "view",
        "-r", chromosome,
        "-v", "snps",
        "-m2", "-M2",
        "-f", "PASS,.",
        atomized,
        "-Oz", "-o", snps,
    ])
    run(["bcftools", "index", "-f", "-t", snps])
    return snps


def query_snps(vcf):
    result = subprocess.run(
        ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\n", str(vcf)],
        check=True,
        text=True,
        capture_output=True,
    )
    records = set()
    by_pos = defaultdict(set)
    for line in result.stdout.splitlines():
        if not line:
            continue
        chrom, pos, ref, alt = line.split("\t")
        pos = int(pos)
        if len(ref) != 1 or len(alt) != 1:
            raise ValueError(f"Non-SNP remained after filtering: {chrom}:{pos} {ref}>{alt}")
        records.add((chrom, pos, ref, alt))
        by_pos[(chrom, pos)].add((ref, alt))
    return records, by_pos


def allele_text(alleles):
    if not alleles:
        return "."
    return ";".join(f"{r}>{a}" for r, a in sorted(alleles))


def compare_callsets(dv_by_pos, sn_by_pos, outdir):
    rows = []
    discordant = []
    all_positions = sorted(set(dv_by_pos) | set(sn_by_pos))

    for chrom, pos in all_positions:
        dv = dv_by_pos.get((chrom, pos), set())
        sn = sn_by_pos.get((chrom, pos), set())
        if dv and sn:
            category = "exact_shared" if dv == sn else "same_position_different_allele"
        elif dv:
            category = "dviont_only"
        else:
            category = "snippy_only"

        row = (chrom, pos, category, allele_text(dv), allele_text(sn))
        rows.append(row)
        if category != "exact_shared":
            discordant.append(row)

    header = ["CHROM", "POS", "CATEGORY", "DVIONT_ALLELE", "SNIPPY_ALLELE"]
    for name, data in (
        ("all_comparison_positions.tsv", rows),
        ("discordant_positions.tsv", discordant),
    ):
        with (outdir / name).open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(header)
            writer.writerows(data)

    with (outdir / "discordant_positions.bed").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        for chrom, pos, category, dv, sn in discordant:
            writer.writerow([chrom, pos - 1, pos, category, dv, sn])

    return rows, discordant


def write_bed(rows, path):
    with path.open("w") as handle:
        for chrom, pos, *_ in rows:
            handle.write(f"{chrom}\t{pos - 1}\t{pos}\n")


def read_depth(path):
    values = {}
    with path.open() as handle:
        for line in handle:
            chrom, pos, depth = line.rstrip().split("\t")[:3]
            values[(chrom, int(pos))] = int(depth)
    return values


def parse_pileup_bases(text, reference_base):
    counts = Counter()
    i = 0
    while i < len(text):
        c = text[i]
        if c in ".,":
            counts[reference_base] += 1
            i += 1
        elif c.upper() in {"A", "C", "G", "T", "N"}:
            counts[c.upper()] += 1
            i += 1
        elif c == "^":
            i += 2
        elif c == "$":
            i += 1
        elif c in "+-":
            i += 1
            digits = ""
            while i < len(text) and text[i].isdigit():
                digits += text[i]
                i += 1
            if digits:
                i += int(digits)
        else:
            i += 1
    return counts


def read_mpileup(path):
    values = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                continue
            chrom = fields[0]
            pos = int(fields[1])
            ref = fields[2].upper()
            values[(chrom, pos)] = {
                "reported_depth": int(fields[3]),
                "counts": parse_pileup_bases(fields[4], ref),
            }
    return values


def parse_single_snp(text):
    parts = text.split(";")
    if len(parts) != 1 or ">" not in parts[0]:
        raise ValueError(f"Expected one atomized DviONT SNP allele, found: {text}")
    ref, alt = parts[0].split(">", 1)
    if len(ref) != 1 or len(alt) != 1:
        raise ValueError(f"Expected one-base SNP, found: {text}")
    return ref.upper(), alt.upper()


def classify_evidence(discordant, snippy_bam, reference, outdir, min_depth, min_mapq, min_baseq):
    dv_only = [row for row in discordant if row[2] == "dviont_only"]
    depth_bed = outdir / "dviont_only_sites.bed"
    raw_depth_file = outdir / "dviont_only_raw_depth.tsv"
    write_bed(dv_only, depth_bed)
    run(["samtools", "depth", "-aa", "-b", depth_bed, snippy_bam], raw_depth_file)
    raw_depth = read_depth(raw_depth_file)

    selected = [row for row in dv_only if raw_depth.get((row[0], row[1]), 0) >= min_depth]
    selected_bed = outdir / "dviont_only_depth10.bed"
    pileup_file = outdir / "dviont_only_depth10.mpileup"
    write_bed(selected, selected_bed)

    pileups = {}
    if selected:
        run([
            "samtools", "mpileup",
            "-aa", "-A", "-B", "-d", "0",
            "-q", str(min_mapq),
            "-Q", str(min_baseq),
            "-f", reference,
            "-l", selected_bed,
            snippy_bam,
        ], pileup_file)
        pileups = read_mpileup(pileup_file)

    evidence_by_pos = {}
    support_rows = []
    for chrom, pos, category, dv_allele, sn_allele in dv_only:
        depth = raw_depth.get((chrom, pos), 0)
        ref, alt = parse_single_snp(dv_allele)

        if depth < min_depth:
            evidence = "Limited Illumina raw depth <10x"
            usable = ref_count = alt_count = other_count = 0
            alt_fraction = None
            q20_depth = 0
        else:
            pileup = pileups.get((chrom, pos), {"reported_depth": 0, "counts": Counter()})
            counts = pileup["counts"]
            usable = sum(counts[b] for b in "ACGT")
            ref_count = counts[ref]
            alt_count = counts[alt]
            other_count = usable - ref_count - alt_count
            q20_depth = pileup["reported_depth"]
            alt_fraction = alt_count / usable if usable else None

            if usable == 0:
                evidence = "No usable high-quality Illumina bases"
            elif alt_fraction > 0.80:
                evidence = "High Illumina AF >0.80"
            elif alt_fraction >= 0.20:
                evidence = "Intermediate Illumina AF 0.20-0.80"
            else:
                evidence = "Low Illumina AF <0.20"

        evidence_by_pos[(chrom, pos)] = evidence
        support_rows.append([
            chrom, pos, ref, alt, depth, q20_depth, usable,
            ref_count, alt_count, other_count,
            "." if alt_fraction is None else f"{alt_fraction:.4f}",
            evidence,
        ])

    with (outdir / "dviont_only_illumina_evidence.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "contig", "position", "ref", "dviont_alt", "raw_illumina_depth",
            "q20_mpileup_depth", "usable_acgt_depth", "ref_count", "alt_count",
            "other_count", "alt_fraction", "evidence_class",
        ])
        writer.writerows(support_rows)

    all_evidence = []
    for chrom, pos, category, dv, sn in discordant:
        if category == "dviont_only":
            evidence = evidence_by_pos[(chrom, pos)]
        elif category == "snippy_only":
            evidence = "Snippy-only positions"
        else:
            evidence = "Same-position/different-ALT positions"
        all_evidence.append([chrom, pos, category, dv, sn, evidence])

    with (outdir / "discordant_evidence.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "CHROM", "POS", "CATEGORY", "DVIONT_ALLELE", "SNIPPY_ALLELE", "EVIDENCE_CLASS"
        ])
        writer.writerows(all_evidence)

    counts = Counter(row[-1] for row in all_evidence)
    order = [
        "Limited Illumina raw depth <10x",
        "No usable high-quality Illumina bases",
        "High Illumina AF >0.80",
        "Intermediate Illumina AF 0.20-0.80",
        "Low Illumina AF <0.20",
        "Snippy-only positions",
        "Same-position/different-ALT positions",
    ]
    with (outdir / "evidence_summary.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["evidence_class", "count", "percent_of_discordant_positions"])
        total = len(discordant)
        for label in order:
            n = counts[label]
            writer.writerow([label, n, f"{100*n/total:.2f}" if total else "0.00"])

    return evidence_by_pos


def cluster_discordant(discordant, outdir, max_gap, min_sites):
    by_chrom = defaultdict(list)
    for row in discordant:
        by_chrom[row[0]].append(row)

    blocks = []
    block_id = 0
    for chrom in sorted(by_chrom):
        rows = sorted(by_chrom[chrom], key=lambda x: x[1])
        current = []
        prev_end0 = None
        for row in rows:
            pos = row[1]
            start0, end0 = pos - 1, pos
            if current and start0 - prev_end0 > max_gap:
                block_id += 1
                blocks.append((block_id, current))
                current = []
            current.append(row)
            prev_end0 = end0
        if current:
            block_id += 1
            blocks.append((block_id, current))

    retained = [(bid, rows) for bid, rows in blocks if len(rows) >= min_sites]
    with (outdir / "discordant_blocks.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "block", "contig", "start", "end", "length_bp", "discordant_positions",
            "dviont_only", "snippy_only", "same_position_different_alt",
        ])
        for bid, rows in retained:
            start = min(r[1] for r in rows)
            end = max(r[1] for r in rows)
            c = Counter(r[2] for r in rows)
            writer.writerow([
                bid, rows[0][0], start, end, end-start+1, len(rows),
                c["dviont_only"], c["snippy_only"], c["same_position_different_allele"],
            ])

    with (outdir / "discordant_blocks_igv_loci.txt").open("w") as handle:
        for _, rows in retained:
            handle.write(f"{rows[0][0]}:{min(r[1] for r in rows)}-{max(r[1] for r in rows)}\n")

    return retained


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def add_break_signal(signals, chrom, start, end, reason):
    start = max(0, start)
    end = max(start + 1, end)
    signals.append((chrom, start, end, reason))


def structural_breaks(ont_bam, dv_only_rows, outdir, min_clip, min_indel, break_pad, merge_gap, snp_near_pad):
    signals = []
    proc = subprocess.Popen(["samtools", "view", str(ont_bam)], stdout=subprocess.PIPE, text=True)
    assert proc.stdout is not None

    for line in proc.stdout:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            continue
        flag = int(fields[1])
        chrom = fields[2]
        if chrom == "*" or fields[5] == "*":
            continue
        pos0 = int(fields[3]) - 1
        cigar = fields[5]
        ops = CIGAR_RE.findall(cigar)
        if not ops:
            continue

        ref_cursor = pos0
        for length_s, op in ops:
            length = int(length_s)
            if op in {"M", "D", "N", "=", "X"}:
                ref_cursor += length
        ref_end = ref_cursor

        tags = fields[11:]
        if (flag & 2048) or any(tag.startswith("SA:Z:") for tag in tags):
            add_break_signal(signals, chrom, pos0-break_pad, pos0+break_pad, "split_or_supplementary_alignment")
            add_break_signal(signals, chrom, ref_end-break_pad, ref_end+break_pad, "split_or_supplementary_alignment")

        first_len, first_op = ops[0]
        last_len, last_op = ops[-1]
        if first_op in {"S", "H"} and int(first_len) >= min_clip:
            add_break_signal(signals, chrom, pos0-break_pad, pos0+break_pad, "large_left_clip")
        if last_op in {"S", "H"} and int(last_len) >= min_clip:
            add_break_signal(signals, chrom, ref_end-break_pad, ref_end+break_pad, "large_right_clip")

        ref_cursor = pos0
        for length_s, op in ops:
            length = int(length_s)
            if op in {"M", "=", "X"}:
                ref_cursor += length
            elif op in {"D", "N"}:
                if length >= min_indel:
                    add_break_signal(
                        signals, chrom, ref_cursor-break_pad, ref_cursor+length+break_pad,
                        f"large_{op}_event_{length}bp",
                    )
                ref_cursor += length
            elif op == "I" and length >= min_indel:
                add_break_signal(
                    signals, chrom, ref_cursor-break_pad, ref_cursor+break_pad,
                    f"large_I_event_{length}bp",
                )

    if proc.wait() != 0:
        raise RuntimeError("samtools view failed while screening ONT structural context")

    signals.sort(key=lambda x: (x[0], x[1], x[2]))
    with (outdir / "structural_break_signals.bed").open("w") as handle:
        for row in signals:
            handle.write("\t".join(map(str, row)) + "\n")

    merged = []
    for chrom, start, end, reason in signals:
        if not merged or merged[-1][0] != chrom or start > merged[-1][2] + merge_gap:
            merged.append([chrom, start, end, {reason}])
        else:
            merged[-1][2] = max(merged[-1][2], end)
            merged[-1][3].add(reason)

    with (outdir / "structural_break_intervals.bed").open("w") as handle:
        for chrom, start, end, reasons in merged:
            handle.write(f"{chrom}\t{start}\t{end}\t{','.join(sorted(reasons))}\n")

    overlap_rows = []
    flagged = 0
    for chrom, pos, category, dv, sn in dv_only_rows:
        site0 = pos - 1
        hits = []
        for bchrom, start, end, reasons in merged:
            if bchrom != chrom:
                continue
            padded_start = max(0, start - snp_near_pad)
            padded_end = end + snp_near_pad
            if site0 < padded_end and pos > padded_start:
                hits.append((start, end, reasons))
        if hits:
            flagged += 1
            reasons = sorted(set().union(*(h[2] for h in hits)))
            intervals = ";".join(f"{h[0]+1}-{h[1]}" for h in hits)
            flag = "yes"
        else:
            reasons, intervals, flag = [], "none", "no"
        overlap_rows.append([
            chrom, pos, category, dv, sn, flag,
            ";".join(reasons) if reasons else "none", intervals,
        ])

    with (outdir / "dviont_only_structural_overlap.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "contig", "position", "discordance_category", "dviont_allele", "snippy_allele",
            "in_or_near_structural_break", "break_reasons", "break_intervals",
        ])
        writer.writerows(overlap_rows)

    total = len(dv_only_rows)
    with (outdir / "dviont_only_structural_overlap_summary.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "category", "total_dviont_only", "in_or_near_structural_break",
            "not_in_or_near_structural_break", "percent_in_or_near_structural_break",
        ])
        writer.writerow(["ALL", total, flagged, total-flagged, f"{100*flagged/total:.2f}" if total else "0.00"])

    return flagged, total


def optional_raw_snippy(raw_vcf, reference, selected_bed, support_table, outdir, min_depth, min_qual, min_af):
    if raw_vcf is None or not selected_bed.exists() or selected_bed.stat().st_size == 0:
        return

    atomized = outdir / "snippy_raw.atomized.vcf.gz"
    run([
        "bcftools", "norm", "-f", reference,
        "-a", "--atom-overlaps", ".", "-m", "-any",
        raw_vcf, "-Oz", "-o", atomized,
    ])
    run(["bcftools", "index", "-f", "-t", atomized])

    query = outdir / "snippy_raw.target_records.tsv"
    view = subprocess.Popen(
        ["bcftools", "view", "-T", str(selected_bed), str(atomized), "-Ou"],
        stdout=subprocess.PIPE,
    )
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER[\t%GT\t%DP\t%RO\t%AO]\n"
    with query.open("w") as handle:
        subprocess.run(["bcftools", "query", "-f", fmt], stdin=view.stdout, stdout=handle, check=True)
    if view.wait() != 0:
        raise RuntimeError("bcftools view failed for raw Snippy/FreeBayes VCF")

    records = defaultdict(list)
    with query.open() as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            while len(f) < 10:
                f.append(".")
            chrom, pos, ref, alt, qual, filt, gt, dp, ro, ao = f[:10]
            records[(chrom, int(pos), ref, alt)].append((qual, filt, gt, dp, ro, ao))

    rows = []
    with support_table.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if int(row["raw_illumina_depth"]) < min_depth:
                continue
            key = (row["contig"], int(row["position"]), row["ref"], row["dviont_alt"])
            exact = records.get(key, [])
            if not exact:
                rows.append([*key, "raw_absent", ".", ".", ".", ".", ".", ".", "."])
                continue

            def qval(record):
                try:
                    return float(record[0])
                except ValueError:
                    return -1
            qual, filt, gt, dp, ro, ao = max(exact, key=qval)
            reasons = []
            try:
                if float(qual) < min_qual:
                    reasons.append("QUAL")
            except ValueError:
                reasons.append("QUAL")
            try:
                if int(dp) < min_depth:
                    reasons.append("DP")
            except ValueError:
                reasons.append("DP")
            if gt not in {"1/1", "1|1"}:
                reasons.append("GT")
            try:
                ro_i = int(ro.split(",")[0])
                ao_i = int(ao.split(",")[0])
                af = ao_i / (ro_i + ao_i) if ro_i + ao_i else 0.0
                if af < min_af:
                    reasons.append("AF")
                af_text = f"{af:.4f}"
            except (ValueError, IndexError):
                af_text = "."
            status = "raw_present_filtered" if reasons else "raw_present_passes_basic_rules"
            rows.append([*key, status, qual, filt, gt, dp, ro, ao, af_text, ",".join(reasons) if reasons else "."])

    with (outdir / "raw_snippy_status.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "contig", "position", "ref", "dviont_alt", "raw_status", "QUAL", "FILTER",
            "GT", "DP", "RO", "AO", "AF", "failure_reasons",
        ])
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description="Secondary atomized discordance analysis for Aim 1.2 outlier pairs.")
    parser.add_argument("--pair", required=True)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--chromosome", required=True)
    parser.add_argument("--dviont-vcf", required=True, type=Path)
    parser.add_argument("--snippy-vcf", required=True, type=Path)
    parser.add_argument("--snippy-bam", required=True, type=Path)
    parser.add_argument("--ont-bam", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--raw-snippy-vcf", type=Path)

    parser.add_argument("--minimum-depth", type=int, default=10)
    parser.add_argument("--minimum-mapq", type=int, default=20)
    parser.add_argument("--minimum-baseq", type=int, default=20)
    parser.add_argument("--block-gap", type=int, default=500)
    parser.add_argument("--minimum-block-sites", type=int, default=10)
    parser.add_argument("--minimum-clip", type=int, default=100)
    parser.add_argument("--minimum-structural-indel", type=int, default=500)
    parser.add_argument("--break-pad", type=int, default=500)
    parser.add_argument("--break-merge-gap", type=int, default=1000)
    parser.add_argument("--snp-near-break-pad", type=int, default=500)
    parser.add_argument("--snippy-minimum-qual", type=float, default=100)
    parser.add_argument("--snippy-minimum-af", type=float, default=0.90)
    args = parser.parse_args()

    require("bcftools")
    require("samtools")
    args.output.mkdir(parents=True, exist_ok=True)

    for path in (args.reference, args.dviont_vcf, args.snippy_vcf, args.snippy_bam, args.ont_bam):
        if not path.exists() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty input: {path}")

    fai = ensure_fasta_index(args.reference)
    if not any(line.split("\t", 1)[0] == args.chromosome for line in fai.read_text().splitlines()):
        raise ValueError(f"Chromosome {args.chromosome!r} not found in {fai}")
    ensure_bam_index(args.snippy_bam)
    ensure_bam_index(args.ont_bam)

    vcfs_dir = args.output / "atomized_vcfs"
    vcfs_dir.mkdir(exist_ok=True)
    dv_snps = normalize_atomize(args.dviont_vcf, args.reference, args.chromosome, vcfs_dir / "dviont")
    sn_snps = normalize_atomize(args.snippy_vcf, args.reference, args.chromosome, vcfs_dir / "snippy")

    dv_records, dv_by_pos = query_snps(dv_snps)
    sn_records, sn_by_pos = query_snps(sn_snps)
    _, discordant = compare_callsets(dv_by_pos, sn_by_pos, args.output)

    classify_evidence(
        discordant, args.snippy_bam, args.reference, args.output,
        args.minimum_depth, args.minimum_mapq, args.minimum_baseq,
    )
    cluster_discordant(discordant, args.output, args.block_gap, args.minimum_block_sites)

    dv_only = [row for row in discordant if row[2] == "dviont_only"]
    flagged, structural_total = structural_breaks(
        args.ont_bam, dv_only, args.output,
        args.minimum_clip, args.minimum_structural_indel,
        args.break_pad, args.break_merge_gap, args.snp_near_break_pad,
    )

    optional_raw_snippy(
        args.raw_snippy_vcf, args.reference,
        args.output / "dviont_only_depth10.bed",
        args.output / "dviont_only_illumina_evidence.tsv",
        args.output, args.minimum_depth,
        args.snippy_minimum_qual, args.snippy_minimum_af,
    )

    categories = Counter(row[2] for row in discordant)
    exact_shared = sum(1 for pos in set(dv_by_pos) & set(sn_by_pos) if dv_by_pos[pos] == sn_by_pos[pos])
    summary = [
        f"Pair: {args.pair}",
        f"DviONT atomized SNP records: {len(dv_records)}",
        f"Snippy atomized SNP records: {len(sn_records)}",
        f"Exact shared positions: {exact_shared}",
        f"DviONT-only positions: {categories['dviont_only']}",
        f"Snippy-only positions: {categories['snippy_only']}",
        f"Same-position/different-ALT positions: {categories['same_position_different_allele']}",
        f"Total discordant positions: {len(discordant)}",
        f"DviONT-only in/near structural-break context: {flagged}/{structural_total} ({100*flagged/structural_total:.2f}%)" if structural_total else "DviONT-only structural context: NA",
    ]
    (args.output / "summary.txt").write_text("\n".join(summary) + "\n")
    print("\n".join(summary))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
