#!/usr/bin/env bash
# Lineage-aware SNP analysis: cohort dviONT calls, SNP distances per grouping scheme.
#   bash submit.sh phase1 [st.conf]   CheckM2 (optional) + mash
#   bash submit.sh phase2 [st.conf]   ST groups (login) -> dviONT calls -> alignment + gubbins
#                                     + snp-dists ; comparison
#   DRY_RUN=1 bash submit.sh phase2   groups + job lists only, nothing submitted
#   STEPS="gubbins compare" bash submit.sh phase2   resubmit some steps (finished work is skipped)
set -euo pipefail
PHASE="${1:?usage: submit.sh phase1|typing|phase2 [config]}"
PIPE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); export PIPE
CONF_IN="${2:-$PIPE/st.conf}"; CONF=$(cd "$(dirname "$CONF_IN")" && pwd)/$(basename "$CONF_IN")
set -a; . "$CONF"; set +a
mkdir -p "$OUT/logs"
cp "$CONF" "$OUT/st.conf"
printf "PIPE='%s'\nset -a; . '%s'; set +a\nPIPE='%s'\n" "$PIPE" "$OUT/st.conf" "$PIPE" > "$OUT/run.env"
E="$OUT/run.env"; S="$PIPE/scripts"
jid() { sed -n 's/^Job <\([0-9]*\)>.*/\1/p'; }
sub() {  # NAME RANGE CORES MEM WALL QUEUE DEP CMD...
    local name=$1 range=$2 n=$3 mem=$4 wall=$5 q=$6 dep=$7; shift 7
    local arr=""; [ -n "$range" ] && arr="[$range]%$CONCURRENT"
    local args=(-J "${name}${arr}" -q "$q" -n "$n" -M "$mem" -R "rusage[mem=$mem]" -R "span[hosts=1]"
                -W "$wall" -o "$OUT/logs/${name}.%J.%I.out" -e "$OUT/logs/${name}.%J.%I.err")
    [ -n "$dep" ] && args+=(-w "$dep")
    bsub "${args[@]}" "$*" | tee /dev/stderr | jid
}
dep() { local d=""; for j in "$@"; do [ -n "$j" ] && d="${d:+$d && }ended($j)"; done; echo "$d"; }
. "$CONDA_SH" || true

if [ "$PHASE" = phase1 ]; then
    # Inputs prepared by the user: $OUT/samples.tsv, $OUT/pairs.tsv, $OUT/chrom/<sample>.fasta
    # (one chromosome per isolate) and the MLST table $PUBMLST.
    # samples.tsv columns: sample file_id fna gbff chrom_fasta chrom_bp n_contigs total_bp chrom_topology
    #                      qc_no_pilon ont_reads reads_note role pair_index_id record_id mash_input
    # pairs.tsv columns:   pair_id index recurrent index_gbff index_reads recurrent_reads status
    for f in "$OUT/samples.tsv" "$OUT/pairs.tsv" "$PUBMLST"; do
        [ -s "$f" ] || { echo "ERROR: missing input $f"; exit 1; }; done
    if [ "${DRY_RUN:-0}" = 1 ]; then echo "DRY_RUN: inputs found, nothing submitted"; exit 0; fi
    if [ "${RUN_CHECKM2:-0}" = 1 ]; then
        sub st_checkm2 "" $CHECKM2_CORES $CHECKM2_MEM $CHECKM2_WALL $QUEUE "" \
            "source $CONDA_SH; conda activate $ENV_CHECKM2; checkm2 predict -i $FNA_DIR -x fna -o $OUT/checkm2 -t $CHECKM2_CORES --database_path $CHECKM2_DB --force"
        CHECKM2_REPORT="$OUT/checkm2/quality_report.tsv"
    else echo "CheckM2 not run here (RUN_CHECKM2=0); phase2 reads $CHECKM2_REPORT"; fi
    sub st_mash "" $MASH_CORES $MASH_MEM $MASH_WALL $QUEUE "" \
        "source $CONDA_SH; conda activate $ENV_MASH; mkdir -p $OUT/mash; mash sketch -p $MASH_CORES -s 10000 -o $OUT/mash/chrom $OUT/chrom/*.fasta && mash dist -p $MASH_CORES $OUT/mash/chrom.msh $OUT/mash/chrom.msh > $OUT/mash/mash_dist.tsv"
    echo "phase1 submitted. When mash (and CheckM2) are done and pubMLST covers all isolates: bash submit.sh phase2"
    exit 0
fi

if [ "$PHASE" = typing ]; then
    # cgMLST/HierCC + PopPUNK on every isolate in samples.tsv -> $OUT/typing/<scheme>.tsv
    J1=""; J2=""
    [ "${RUN_HIERCC:-1}" = 1 ] && J1=$(sub st_hiercc "" ${HIERCC_CORES:-16} ${HIERCC_MEM:-64} ${HIERCC_WALL:-24:00} $QUEUE "" bash "$S/15_cgmlst_hiercc.sh" "$E")
    [ "${RUN_POPPUNK:-1}" = 1 ] && J2=$(sub st_poppunk "" ${POPPUNK_CORES:-16} ${POPPUNK_MEM:-64} ${POPPUNK_WALL:-12:00} $QUEUE "" bash "$S/16_poppunk.sh" "$E")
    sub st_typing_groups "" 1 8 "4:00" $QUEUE "$(dep $J1 $J2)" \
        "source $CONDA_SH; conda activate $ENV_PY; python $S/17_typing_groups.py --out $OUT --levels '${HC_LEVELS:-400 1500 1700 2000 2200}' --min-isolates ${HC_MIN_ISOLATES:-20} --min-pairs ${HC_MIN_PAIRS:-5}" > /dev/null
    echo "typing submitted -> $OUT/hiercc, $OUT/poppunk, $OUT/typing (then add hcNNN / poppunk to GROUP_SCHEMES for phase2)"
    exit 0
fi

[ "$PHASE" = phase2 ] || { echo "unknown phase $PHASE"; exit 1; }
[ -s "$OUT/pubmlst_merged.tsv" ] && PUBMLST="$OUT/pubmlst_merged.tsv"          # pubMLST + mlst for new isolates
[ -s "$OUT/checkm2_merged.tsv" ] && CHECKM2_REPORT="$OUT/checkm2_merged.tsv"   # + CheckM2 for new isolates
echo "MLST table: $PUBMLST"
if [ "${PAIR_ST_FILTER:-1}" = 1 ]; then python3 "$S/00c_pair_st_filter.py" --out "$OUT" --pubmlst "$PUBMLST"; fi
if [ ! -s "${CHECKM2_REPORT:-}" ]; then
    CHECKM2_REPORT=$( { ls "$OUT/checkm2/quality_report.tsv" 2>/dev/null; find "$RUN" -maxdepth 3 -name '*quality_report*.tsv' 2>/dev/null; } | head -1 )
fi
echo "CheckM2 report: ${CHECKM2_REPORT:-NONE}"
for f in "$OUT/samples.tsv" "$CHECKM2_REPORT" "$OUT/mash/mash_dist.tsv" "$PUBMLST"; do
    [ -s "$f" ] || { echo "ERROR: missing $f (phase1 not finished?)"; exit 1; }; done
n_mlst=$(($(wc -l < "$PUBMLST") - 1)); n_s=$(($(wc -l < "$OUT/samples.tsv") - 1))
if [ "$n_mlst" -lt "$n_s" ]; then echo "WARNING: pubMLST has $n_mlst rows for $n_s samples -- isolates without a row are left ungrouped"; fi
if [ "${DRY_RUN:-0}" = 1 ]; then echo "(DRY_RUN: grouping only)"; fi
SCHEME_NAMES=()
printf "scheme_dir\tgroup\n" > "$OUT/gubbins_jobs.tsv"; printf "ref_sample\tsample\treads\tref\n" > "$OUT/call_jobs_all.tmp"
for spec in $GROUP_SCHEMES; do
    mode=${spec%%:*}; gate=${spec#*:}; [ "$gate" = "$spec" ] && gate=1
    SCH="$OUT/schemes/$mode"; mkdir -p "$SCH/groups"
    echo "== scheme $mode (mash gate $gate)"
    XARGS=(--mode "$mode")
    case "$mode" in
        hc[0-9]*|poppunk)       # HierCC level / PopPUNK cluster membership from `submit.sh typing`
            [ -s "$OUT/typing/$mode.tsv" ] || { echo "ERROR: $OUT/typing/$mode.tsv missing (run: bash submit.sh typing)"; exit 1; }
            XARGS=(--mode external --groups-file "$OUT/typing/$mode.tsv" --min-pairs "${EXT_MIN_PAIRS:-5}")
            ;;
    esac
    MG=$MIN_GROUP; case "$mode" in hc[0-9]*|poppunk) MG=${EXT_MIN_ISOLATES:-20};; esac
    # reference reuse (REF_REUSE=1): calls that exist on disk + calls planned by the schemes above
    RARGS=()
    if [ "${REF_REUSE:-1}" = 1 ]; then
        { printf "ref_sample\tsample\n"; [ -d "$OUT/calls" ] && find -L "$OUT/calls" -mindepth 2 -maxdepth 2 -type d 2>/dev/null \
              | awk -F/ '{print $(NF-1)"\t"$NF}'; tail -n +2 "$OUT/call_jobs_all.tmp" | cut -f1,2; } > "$OUT/calls_known.tsv"
        RARGS=(--reuse-calls "$OUT/calls_known.tsv" --reuse-min-frac "${REF_REUSE_MIN_FRAC:-0.25}")
    fi
    python3 "$S/01_group.py" --out "$OUT" --scheme-dir "$SCH" "${XARGS[@]}" ${RARGS[@]+"${RARGS[@]}"} --mash-gate "$gate" \
        --pubmlst "$PUBMLST" --checkm2 "$CHECKM2_REPORT" \
        --mash "$OUT/mash/mash_dist.tsv" --min-group "$MG" --min-completeness "$REF_MIN_COMPLETENESS" \
        --max-contamination "$REF_MAX_CONTAMINATION" --min-chrom "$REF_MIN_CHROM_BP" \
        --require-circular "$REF_REQUIRE_CIRCULAR" --require-qc "$REF_REQUIRE_QC" | tee "$SCH/groups/group_report.txt"
    awk -F'\t' 'NR>1{print $5"\t"$2"\t"$3"\t"$4}' "$SCH/groups/call_jobs.tsv" >> "$OUT/call_jobs_all.tmp"
    for src in ${VCF_SOURCES:-filtered}; do
        D="$SCH"; [ "$src" != filtered ] && D="${SCH}_$src"
        if [ "$D" != "$SCH" ]; then rm -rf "$D/groups"; mkdir -p "$D"; cp -r "$SCH/groups" "$D/groups"; fi
        echo "$src" > "$D/vcf_source"
        SCHEME_NAMES+=("$(basename "$D")")
        awk -F'\t' -v s="$D" 'NR>1{print s"\t"$1}' "$SCH/groups/group_list.tsv" >> "$OUT/gubbins_jobs.tsv"
    done
done
# unique (reference, sample) calls across schemes; the job array holds only calls not already done
{ head -1 "$OUT/call_jobs_all.tmp"; tail -n +2 "$OUT/call_jobs_all.tmp" | sort -u; } > "$OUT/call_jobs_unique.tsv"; rm -f "$OUT/call_jobs_all.tmp"
N_UNIQ=$(($(wc -l < "$OUT/call_jobs_unique.tsv") - 1))
{ head -1 "$OUT/call_jobs_unique.tsv"
  tail -n +2 "$OUT/call_jobs_unique.tsv" | while IFS=$'\t' read -r G_ S_ R_ F_; do
      D_="$OUT/calls/$G_/$S_"
      [ -s "$D_/${S_}_filtered.sorted.vcf.gz" ] || [ -s "$D_/clair3/merge_output.vcf.gz" -a -s "$D_/${S_}_dviont_report.tsv" ] \
          || printf "%s\t%s\t%s\t%s\n" "$G_" "$S_" "$R_" "$F_"; done; } > "$OUT/call_jobs_all.tsv"
N_CALLS=$(($(wc -l < "$OUT/call_jobs_all.tsv") - 1)); N_GUB=$(($(wc -l < "$OUT/gubbins_jobs.tsv") - 1))
echo "dviONT (reference, sample) calls needed: $N_UNIQ; already done: $((N_UNIQ - N_CALLS)); to run: $N_CALLS"
echo "unique dviONT calls: $N_CALLS | gubbins groups (all schemes): $N_GUB"
if [ "${DRY_RUN:-0}" = 1 ]; then echo "DRY_RUN: review $OUT/schemes/*/groups/"; exit 0; fi
STEPS="${STEPS:-calls gubbins compare}"
J1=""; J2=""
if [[ $STEPS == *calls* && $N_CALLS -gt 0 ]]; then J1=$(sub st_call "1-$N_CALLS" $CALL_CORES $CALL_MEM $CALL_WALL $QUEUE "" bash "$S/02_call.sh" "$E"); fi
if [[ $STEPS == *gubbins* && $N_GUB -gt 0 ]]; then J2=$(sub st_gubbins "1-$N_GUB" $GUB_CORES $GUB_MEM $GUB_WALL $LONG_QUEUE "$(dep $J1)" bash "$S/04_gubbins.sh" "$E"); fi
if [[ $STEPS == *compare* ]]; then
    CMD="source $CONDA_SH; conda activate $ENV_PY"
    for n in "${SCHEME_NAMES[@]}"; do CMD="$CMD; python $S/06_compare.py --out $OUT --scheme-dir $OUT/schemes/$n --keep-filters ${CLAIR3_KEEP_FILTERS:-PASS,LowQual}"; done
    CMD="$CMD; python $S/07_compare_schemes.py --out $OUT --schemes ${SCHEME_NAMES[*]}"
    J4=$(sub st_compare "" $CMP_CORES $CMP_MEM $CMP_WALL $QUEUE "$(dep $J2)" "$CMD")
    if [ "${NOTIFY_EMAIL:-off}" != off ]; then bsub -J "st_done" -q "$QUEUE" -W 4:00 -n 1 -w "ended($J4)" -N -u "$NOTIFY_EMAIL" \
        -o "$OUT/logs/done.%J.out" "ls -l $OUT/scheme_comparison $OUT/schemes/*/results" > /dev/null; fi
fi
echo "phase2 submitted: $N_CALLS dviONT calls, $N_GUB gubbins groups -> $OUT/schemes/*/results, $OUT/scheme_comparison"
