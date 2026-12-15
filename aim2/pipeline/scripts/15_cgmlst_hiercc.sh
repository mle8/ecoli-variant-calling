#!/usr/bin/env bash
# cgMLST + HierCC:
#   chewBBACA v3.5.3 AlleleCall, Chewie-NS E. coli schema, supplied Prodigal training file,
#   --pm single, --no-inferred  ->  ExtractCgMLST (95/99/100 %)  ->  pHierCC v1.24 on cgMLST99
#   (allowed missing 0.01)  ->  HCCeval (100-allele steps; NMI / silhouette for level choice).
# The cgMLST core and the HierCC clusters are computed from the genomes in samples.tsv.
# Output: $OUT/hiercc/  (cgMLST99.tsv, hiercc.HierCC.gz, hcceval/, chewbbaca/)
set -uo pipefail
. "$1"; . "$CONDA_SH"
T=${LSB_DJOB_NUMPROC:-16}
H="$OUT/hiercc"; mkdir -p "$H"
log() { echo "[$(date +%T)] hiercc: $*"; }
[ -d "${CHEWBBACA_SCHEMA:-}" ] || { log "CHEWBBACA_SCHEMA not set / not a folder"; exit 2; }
# Prodigal training file: CHEWBBACA_PTF, else the .trn shipped with the schema (DownloadSchema puts it in the
# schema folder); if none is found, AlleleCall falls back to the training file recorded in the schema config
PTF=${CHEWBBACA_PTF:-$(find "$CHEWBBACA_SCHEMA" -maxdepth 2 -name '*.trn' 2>/dev/null | head -1)}
PTF_ARG=(); [ -s "$PTF" ] && PTF_ARG=(--ptf "$PTF") || log "no .trn found -- using the schema's own training file"
awk -F'\t' 'NR>1 {print $3}' "$OUT/samples.tsv" > "$H/genomes.txt"
log "$(wc -l < "$H/genomes.txt") genomes to call; schema $CHEWBBACA_SCHEMA; ptf $PTF"

conda activate "$ENV_CHEWBBACA"
if [ ! -s "$H/chewbbaca/results_alleles.tsv" ] && [ -s "$H/genomes.txt" ]; then
    rm -rf "$H/chewbbaca"
    chewBBACA.py AlleleCall -i "$H/genomes.txt" -g "$CHEWBBACA_SCHEMA" -o "$H/chewbbaca" ${PTF_ARG[@]+"${PTF_ARG[@]}"} \
        --cpu "$T" --pm single --no-inferred > "$H/allelecall.log" 2>&1 || { log "AlleleCall FAILED (allelecall.log)"; exit 3; }
    f=$(find "$H/chewbbaca" -name results_alleles.tsv | head -1); [ "$f" = "$H/chewbbaca/results_alleles.tsv" ] || cp "$f" "$H/chewbbaca/results_alleles.tsv"
fi
ALL="$H/chewbbaca/results_alleles.tsv"
if [ ! -s "$H/cgMLST99.tsv" ]; then
    rm -rf "$H/cgmlst"
    chewBBACA.py ExtractCgMLST -i "$ALL" -o "$H/cgmlst" --t 0.95 0.99 1 > "$H/extract.log" 2>&1 \
        || { log "ExtractCgMLST FAILED"; exit 4; }
    conda activate "$ENV_PY"
    f=$(ls "$H"/cgmlst/cgMLST99*.tsv "$H"/cgmlst/*99*/cgMLST*.tsv 2>/dev/null | head -1)
    python "$PIPE/scripts/15b_profile_subset.py" --profile "$f" --out "$H/cgMLST99.tsv" \
        || { log "profile build FAILED"; exit 5; }
fi
conda activate "$ENV_PHIERCC"
if [ ! -s "$H/hiercc.HierCC.gz" ]; then
    pHierCC -p "$H/cgMLST99.tsv" -o "$H/hiercc" -n "$T" -m "${HIERCC_MISSING:-0.01}" > "$H/phiercc.log" 2>&1 \
        || { log "pHierCC FAILED (phiercc.log)"; exit 6; }
fi
mkdir -p "$H/hcceval"
[ -s "$H/hcceval/hcceval.done" ] || { HCCeval -p "$H/cgMLST99.tsv" -c "$H/hiercc.HierCC.gz" -o "$H/hcceval/hcceval" -n "$T" \
    > "$H/hcceval.log" 2>&1 && touch "$H/hcceval/hcceval.done" || log "HCCeval failed (non-fatal; levels from HC_LEVELS)"; }
log "done: $H/hiercc.HierCC.gz"
