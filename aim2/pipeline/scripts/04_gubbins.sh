#!/usr/bin/env bash
# Per (scheme, group) row of gubbins_jobs.tsv (VCF source from <scheme>/vcf_source): pseudo-alignment -> gubbins -> masked alignment
# -> snp-dists on the unmasked and gubbins-masked alignments (matrix + molten).
set -uo pipefail
. "$1"; . "$CONDA_SH"
i=${LSB_JOBINDEX:?run as an LSF array element}
T=${LSB_DJOB_NUMPROC:-8}
IFS=$'\t' read -r SCH G < <(awk -v i="$i" 'NR==i+1' "$OUT/gubbins_jobs.tsv")
A="$SCH/aln/$G"; W="$SCH/gubbins/$G"; mkdir -p "$W"
log() { echo "[$(date +%T)] $(basename "$SCH")/$G: $*"; }

SRC=$(cat "$SCH/vcf_source" 2>/dev/null || echo filtered)
MD=$MIN_DEPTH; [ "$SRC" = clair3 ] && MD=${CLAIR3_MIN_DEPTH:-$MIN_DEPTH}
if [ ! -s "$A/$G.aln.fasta" ]; then
    conda activate "$ENV_DVIONT"
    python "$PIPE/scripts/03_build_aln.py" --out "$OUT" --scheme-dir "$SCH" --group "$G" --min-depth "$MD" \
        --vcf-source "$SRC" --keep-filters "${CLAIR3_KEEP_FILTERS:-PASS,LowQual}" \
        --min-af "${GENO_MIN_AF:-0.8}" --min-mapq "${GENO_MIN_MAPQ:-5}" \
        --max-depth-factor "${GENO_MAX_DEPTH_FACTOR:-0}" --sensitivity-af "${GENO_SENS_AF:-0.7,0.9}" --threads "$T" || { log "alignment failed"; exit 2; }
fi

conda activate "$ENV_GUBBINS"
cd "$W" || exit 1
if [ ! -s "$G.recombination_predictions.gff" ]; then
    log "gubbins"
    run_gubbins.py --prefix "$G" --threads "$T" "$A/$G.aln.fasta" > gubbins.log 2>&1 || { log "gubbins FAILED (gubbins.log)"; exit 3; }
fi
mask_gubbins_aln.py --aln "$A/$G.aln.fasta" --gff "$G.recombination_predictions.gff" --out "$G.masked.aln.fasta" \
    > mask.log 2>&1 || { log "masking FAILED (mask.log)"; exit 4; }

conda activate "$ENV_SNPDISTS"
for k in unmasked masked; do
    aln="$A/$G.aln.fasta"; [ $k = masked ] && aln="$G.masked.aln.fasta"
    snp-dists -b "$aln" > "$G.$k.snpdists.tsv"
    snp-dists -m "$aln" > "$G.$k.snpdists.molten.tsv"
done
log "done"
