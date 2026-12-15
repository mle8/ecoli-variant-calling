#!/usr/bin/env bash
# dviONT call for one (reference, sample) row of call_jobs_all.tsv (unique across grouping
# schemes, so a sample called against the same reference twice is called once).
# Output: calls/<reference sample>/<sample>/. Re-runnable: skipped when the final VCF exists.
set -uo pipefail
. "$1"; . "$CONDA_SH"
i=${LSB_JOBINDEX:?run as an LSF array element}
T=${LSB_DJOB_NUMPROC:-8}
IFS=$'\t' read -r G S READS REF < <(awk -v i="$i" 'NR==i+1' "$OUT/call_jobs_all.tsv")
[ -n "${S:-}" ] || { echo "no row $i"; exit 1; }
D="$OUT/calls/$G/$S"
if [ -s "$D/${S}_filtered.sorted.vcf.gz" ] || [ -s "$D/clair3/merge_output.vcf.gz" -a -s "$D/${S}_dviont_report.tsv" ]; then
    echo "$G/$S done"; exit 0; fi
mkdir -p "$(dirname "$D")"
conda activate "$ENV_DVIONT"
MP=(); [ -n "${CLAIR3_MODEL_PATH:-}" ] && MP=(-p "$CLAIR3_MODEL_PATH")
echo "[$(date +%T)] dviont call $G $S"
dviont call -o "$D" -r "$REF" -i "$READS" -t "$T" -s "$S" -m "$CLAIR3_MODEL" ${MP[@]+"${MP[@]}"} \
    --preset "$DVIONT_PRESET" --aligner minimap2 || { echo "dviont FAILED $G $S"; exit 2; }
echo "[$(date +%T)] done"
