#!/usr/bin/env python3

import sys
import gzip
import re

def open_vcf(filename):
    if filename.endswith(".gz"):
        return gzip.open(filename, "rt")
    return open(filename, "r")

def write_vcf(filename):
    if filename.endswith(".gz"):
        return gzip.open(filename, "wt")
    return open(filename, "w")

def flip_genotype(gt):
    if gt == "0/0":
        return "1/1"
    elif gt == "1/1":
        return "0/0"
    elif gt == "0/1" or gt == "1/0":
        return gt  # Het stays same
    return gt  # Leave untouched for missing or complex

def inverse_vcf(in_vcf, out_vcf):
    with open_vcf(in_vcf) as fin, write_vcf(out_vcf) as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue

            fields = line.strip().split("\t")
            ref, alt = fields[3], fields[4]

            # Only flip simple biallelic SNPs and INDELs
            if "," in alt:
                fout.write(line)
                continue

            # Flip REF and ALT
            fields[3], fields[4] = alt, ref

            # Update FORMAT genotype field if present
            if len(fields) > 9:
                fmt = fields[8].split(":")
                samples = fields[9:]
                if "GT" in fmt:
                    gt_idx = fmt.index("GT")
                    new_samples = []
                    for s in samples:
                        parts = s.split(":")
                        parts[gt_idx] = flip_genotype(parts[gt_idx])
                        new_samples.append(":".join(parts))
                    fields[9:] = new_samples

            fout.write("\t".join(fields) + "\n")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: inverse_vcf.py input.vcf[.gz] output.vcf[.gz]", file=sys.stderr)
        sys.exit(1)

    inverse_vcf(sys.argv[1], sys.argv[2])
