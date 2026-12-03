#!/bin/bash

# Compare a reference region against the index reference and recurrent assembly.
# Inputs: locus name, contig, inclusive bounds, two FASTAs and an output directory.
# Outputs: extracted FASTA, BLAST tables/databases, and a regional Minimap2 PAF.
# Usage: regional_blast.sh NAME CONTIG START END REFERENCE RECURRENT_ASSEMBLY OUTDIR

NAME="$1"
CONTIG="$2"
START="$3"
END="$4"
REF="$5"
ASM="$6"
OUTDIR="$7"

mkdir -p "$OUTDIR/$NAME"
DIR="$OUTDIR/$NAME"
QUERY="$DIR/$NAME.fa"

samtools faidx "$REF" "${CONTIG}:${START}-${END}" > "$QUERY"

makeblastdb -in "$REF" -dbtype nucl -parse_seqids -out "$DIR/reference_db" >/dev/null
makeblastdb -in "$ASM" -dbtype nucl -parse_seqids -out "$DIR/recurrent_assembly_db" >/dev/null

blastn -task blastn -query "$QUERY" -db "$DIR/reference_db" \
  -evalue 1e-10 -word_size 11 -dust no \
  -outfmt '6 qseqid qlen sseqid slen pident length mismatch gapopen qstart qend sstart send sstrand evalue bitscore qcovhsp' \
  > "$DIR/${NAME}_vs_reference.tsv"

blastn -task blastn -query "$QUERY" -db "$DIR/recurrent_assembly_db" \
  -evalue 1e-10 -word_size 11 -dust no \
  -outfmt '6 qseqid qlen sseqid slen pident length mismatch gapopen qstart qend sstart send sstrand evalue bitscore qcovhsp' \
  > "$DIR/${NAME}_vs_recurrent_assembly.tsv"

minimap2 -x asm20 -c --cs=long "$ASM" "$QUERY" > "$DIR/${NAME}_vs_recurrent_assembly.paf"
