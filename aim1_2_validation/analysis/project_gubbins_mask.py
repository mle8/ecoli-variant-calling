#!/usr/bin/env python3
# Project DviONT-only sites to group coordinates and lift Gubbins mask intervals.
# Inputs: discordant-position TSV, pair-to-group PAF, Gubbins GFF and optional evidence TSV.
# Outputs: per-site overlap and summary TSVs, plus lifted pair-reference mask intervals.

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

CG_RE = re.compile(r"(\d+)([MID=X])")


def merge_intervals(intervals):
    intervals = sorted(intervals)
    merged = []
    for start, end in intervals:
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return [(s, e) for s, e in merged]


def read_gubbins_gff(path):
    intervals = defaultdict(list)
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                continue
            seqid = fields[0]
            start0 = int(fields[3]) - 1
            end0 = int(fields[4])
            intervals[seqid].append((start0, end0))

    # Gubbins output for these analyses is a single reference sequence named
    # SEQUENCE. Coordinates, rather than the literal sequence label, are what
    # must match the PAF target reference.
    merged = []
    for seqid, values in intervals.items():
        for start, end in merge_intervals(values):
            merged.append((seqid, start, end))
    return merged


def parse_paf(path):
    """Return matched CIGAR segments plus full PAF alignment spans."""
    segments = []
    spans = []
    with path.open() as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                raise ValueError(f"Malformed PAF line {line_number}")

            qname = f[0]
            qstart = int(f[2])
            qend = int(f[3])
            strand = f[4]
            tname = f[5]
            tstart = int(f[7])
            tend = int(f[8])
            spans.append((qname, qstart, qend, strand, tname, tstart, tend))

            cg = None
            for tag in f[12:]:
                if tag.startswith("cg:Z:"):
                    cg = tag[5:]
                    break

            if cg is None:
                # Fallback to one coarse segment. The supplied study PAFs include cg:Z.
                segments.append((qname, qstart, qend, strand, tname, tstart, tend))
                continue

            ops = CG_RE.findall(cg)
            if strand == "+":
                q = qstart
                t = tstart
                for length_s, op in ops:
                    length = int(length_s)
                    if op in {"M", "=", "X"}:
                        segments.append((qname, q, q + length, "+", tname, t, t + length))
                        q += length
                        t += length
                    elif op == "I":
                        q += length
                    elif op == "D":
                        t += length
            elif strand == "-":
                # Target is traversed forward while query is traversed from qend to qstart.
                q = qend
                t = tstart
                for length_s, op in ops:
                    length = int(length_s)
                    if op in {"M", "=", "X"}:
                        segments.append((qname, q - length, q, "-", tname, t, t + length))
                        q -= length
                        t += length
                    elif op == "I":
                        q -= length
                    elif op == "D":
                        t += length
            else:
                raise ValueError(f"Unexpected PAF strand {strand!r}")

    return segments, spans


def target_pos_for_query(segment, query_pos0):
    _, qstart, qend, strand, _, tstart, _ = segment
    if not (qstart <= query_pos0 < qend):
        return None
    if strand == "+":
        return tstart + (query_pos0 - qstart)
    return tstart + (qend - 1 - query_pos0)


def query_interval_for_target_overlap(segment, target_start0, target_end0):
    qname, qstart, qend, strand, tname, tstart, tend = segment
    os = max(target_start0, tstart)
    oe = min(target_end0, tend)
    if oe <= os:
        return None

    if strand == "+":
        qs = qstart + (os - tstart)
        qe = qstart + (oe - tstart)
    else:
        # Half-open query interval corresponding to target [os, oe).
        qs = qend - (oe - tstart)
        qe = qend - (os - tstart)
    return qname, qs, qe


def read_discordant(path):
    rows = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"CHROM", "POS", "CATEGORY", "DVIONT_ALLELE"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"{path} lacks required columns: {sorted(required)}")
        for row in reader:
            if row["CATEGORY"] == "dviont_only":
                rows.append({
                    "contig": row["CHROM"],
                    "position": int(row["POS"]),
                    "allele": row["DVIONT_ALLELE"],
                })
    return rows


def read_evidence(path):
    evidence = {}
    if path is None:
        return evidence
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            chrom = row.get("CHROM") or row.get("contig")
            pos = row.get("POS") or row.get("position")
            label = row.get("EVIDENCE_CLASS") or row.get("evidence_class")
            if chrom and pos and label:
                evidence[(chrom, int(pos))] = label
    return evidence


def in_mask(target_pos0, masks):
    return any(start <= target_pos0 < end for _, start, end in masks)


def main():
    parser = argparse.ArgumentParser(
        description="Project Aim 1.2 DviONT-only sites to the Aim 2 group reference and test Gubbins-mask overlap."
    )
    parser.add_argument("--pair", required=True)
    parser.add_argument("--discordant", required=True, type=Path)
    parser.add_argument("--paf", required=True, type=Path,
                        help="PAF with query=pair-specific reference and target=Aim 2 group reference")
    parser.add_argument("--gubbins-gff", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--evidence", type=Path,
                        help="Optional discordant_evidence.tsv from discordance_analysis.py")
    args = parser.parse_args()

    args.output.mkdir(parents=True, exist_ok=True)
    sites = read_discordant(args.discordant)
    evidence = read_evidence(args.evidence)
    masks = read_gubbins_gff(args.gubbins_gff)
    segments, spans = parse_paf(args.paf)

    by_query = defaultdict(list)
    for segment in segments:
        by_query[segment[0]].append(segment)
    spans_by_query = defaultdict(list)
    for span in spans:
        spans_by_query[span[0]].append(span)

    rows = []
    for site in sites:
        qpos0 = site["position"] - 1
        mappings = []
        for segment in by_query.get(site["contig"], []):
            tpos0 = target_pos_for_query(segment, qpos0)
            if tpos0 is not None:
                mappings.append((segment[4], tpos0))

        # Historical projection treated a site inside a PAF-aligned span as
        # projectable even if it fell in a short query-side insertion. Use the
        # exact CIGAR mapping when available, then fall back to the aligned span.
        if not mappings:
            for span in spans_by_query.get(site["contig"], []):
                _, qstart, qend, strand, tname, tstart, tend = span
                if strand == "-" and qstart <= qpos0 < qend:
                    tpos0 = tstart + (qend - 1 - qpos0)
                    if tstart <= tpos0 < tend:
                        mappings.append((tname, tpos0))

        # Remove exact duplicate mappings while retaining genuinely ambiguous ones.
        mappings = sorted(set(mappings))
        inside = any(in_mask(tpos0, masks) for _, tpos0 in mappings)
        target_text = ";".join(f"{name}:{pos0 + 1}" for name, pos0 in mappings) if mappings else "."
        label = evidence.get((site["contig"], site["position"]), ".")
        rows.append([
            args.pair,
            site["contig"],
            site["position"],
            site["allele"],
            len(mappings),
            target_text,
            bool(mappings),
            inside,
            label,
        ])

    overlap_path = args.output / f"{args.pair}_dviont_only_gubbins_mask_overlap.tsv"
    with overlap_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "pair", "contig", "position", "dviont_allele", "mapped_count",
            "group_ref_positions", "projectable", "inside_gubbins_mask", "evidence_class",
        ])
        writer.writerows(rows)

    # Lift the Gubbins mask itself into pair-reference coordinates for plotting.
    lifted = defaultdict(list)
    for _, mask_start, mask_end in masks:
        for segment in segments:
            projected = query_interval_for_target_overlap(segment, mask_start, mask_end)
            if projected is not None:
                qname, qs, qe = projected
                lifted[qname].append((qs, qe))

    lifted_path = args.output / f"{args.pair}_lifted_gubbins_mask_intervals_pair_reference.tsv"
    with lifted_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["contig", "start", "end"])
        for qname in sorted(lifted):
            for start0, end0 in merge_intervals(lifted[qname]):
                writer.writerow([qname, start0 + 1, end0])

    total = len(rows)
    projectable = sum(bool(row[6]) for row in rows)
    masked = sum(bool(row[7]) for row in rows)

    summary_path = args.output / f"{args.pair}_dviont_only_gubbins_mask_overlap_summary.tsv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "evidence_class", "total", "projectable", "in_gubbins_mask",
            "pct_mask_of_projectable", "pct_mask_of_total",
        ])

        def write_summary(label, subset):
            n = len(subset)
            p = sum(bool(row[6]) for row in subset)
            m = sum(bool(row[7]) for row in subset)
            writer.writerow([
                label, n, p, m,
                f"{100*m/p:.2f}" if p else "NA",
                f"{100*m/n:.2f}" if n else "NA",
            ])

        write_summary("ALL", rows)
        if evidence:
            labels = sorted({row[8] for row in rows if row[8] != "."})
            for label in labels:
                write_summary(label, [row for row in rows if row[8] == label])

    print(f"Pair: {args.pair}")
    print(f"DviONT-only positions: {total}")
    print(f"Projectable: {projectable}/{total}")
    print(f"Inside Gubbins mask: {masked}/{projectable} projectable")
    print(f"Overlap table: {overlap_path}")
    print(f"Lifted mask:   {lifted_path}")
    print(f"Summary:       {summary_path}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
