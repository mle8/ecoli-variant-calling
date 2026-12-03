#!/usr/bin/env bash
# Run Snippy v4.0.2 on one recurrent Illumina sample using the DviONT index FASTA.
# Inputs: the same index FASTA and pair IDs, plus both trimmed recurrent FASTQs.
# Outputs: final and raw calls and read alignment under snippy/<index>_<recurrent>/.
set -euo pipefail

: "${INDEX:?Set the index isolate ID}"
: "${RECURRENT:?Set the recurrent isolate ID}"
: "${REFERENCE:?Set the index reference FASTA}"
: "${ILLUMINA_R1:?Set the trimmed recurrent read 1 FASTQ}"
: "${ILLUMINA_R2:?Set the trimmed recurrent read 2 FASTQ}"
: "${OUTDIR:?Set the output directory}"

THREADS="${THREADS:-8}"
PAIR="${INDEX}_${RECURRENT}"
test -r "$REFERENCE"
test -r "$ILLUMINA_R1"
test -r "$ILLUMINA_R2"
mkdir -p "$OUTDIR/snippy"

snippy --cpus "$THREADS" --outdir "$OUTDIR/snippy/$PAIR" \
    --ref "$REFERENCE" --R1 "$ILLUMINA_R1" --R2 "$ILLUMINA_R2"
