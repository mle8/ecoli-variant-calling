#!/usr/bin/env bash
# Run both thesis Clair3 models on one recurrent ONT sample with DviONT v0.3.1.
# Inputs: index FASTA, recurrent FASTQ, the two model directories, and pair IDs.
# Outputs: DviONT call directories under dviont_v430/ and dviont_v500/.
set -euo pipefail

: "${INDEX:?Set the index isolate ID}"
: "${RECURRENT:?Set the recurrent isolate ID}"
: "${REFERENCE:?Set the index reference FASTA}"
: "${ONT_READS:?Set the recurrent ONT FASTQ}"
: "${MODEL_V430:?Set the Clair3 v430 bacteria model directory}"
: "${MODEL_V500:?Set the Clair3 v500 model directory}"
: "${OUTDIR:?Set the output directory}"

THREADS="${THREADS:-8}"
PAIR="${INDEX}_${RECURRENT}"
SAMPLE="${RECURRENT}_vs_${INDEX}"

test -r "$REFERENCE"
test -r "$ONT_READS"
test -d "$MODEL_V430"
test -d "$MODEL_V500"
mkdir -p "$OUTDIR/dviont_v430" "$OUTDIR/dviont_v500"

dviont call -r "$REFERENCE" -i "$ONT_READS" \
    -o "$OUTDIR/dviont_v430/$PAIR" -s "$SAMPLE" -t "$THREADS" \
    --aligner minimap2 --preset ont-q20 \
    --model-name r1041_e82_400bps_sup_v430_bacteria_finetuned --model-path "$MODEL_V430"

dviont call -r "$REFERENCE" -i "$ONT_READS" \
    -o "$OUTDIR/dviont_v500/$PAIR" -s "$SAMPLE" -t "$THREADS" \
    --aligner minimap2 --preset ont-q20 \
    --model-name r1041_e82_400bps_sup_v500 --model-path "$MODEL_V500"
