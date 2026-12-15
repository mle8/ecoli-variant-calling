#!/usr/bin/env bash
# PopPUNK clusters for every isolate. Two modes:
#  POPPUNK_DB set   : poppunk_assign against that pre-built database (e.g. PopPUNK's published
#                     E. coli database "escherichia_coli_v2_refs"; labels comparable to other studies)
#  POPPUNK_DB empty : fit PopPUNK on this cohort's own QC'd assemblies (create-db -> DBSCAN -> refine);
#                     cohort-specific strain clusters, no download needed
# Mapping references are NOT affected: they are always chosen from the cohort fna/gbff (01_group.py).
# Output: $OUT/poppunk/clusters.csv (Taxon,Cluster)
set -uo pipefail
. "$1"; . "$CONDA_SH"
T=${LSB_DJOB_NUMPROC:-16}
P="$OUT/poppunk"; mkdir -p "$P"
awk -F'\t' 'NR>1 {print $1"\t"$3}' "$OUT/samples.tsv" > "$P/assemblies.txt"
conda activate "$ENV_POPPUNK"
if [ -s "$P/clusters.csv" ]; then echo "done already"; exit 0; fi
if [ -d "${POPPUNK_DB:-}" ]; then
    echo "mode: assign vs $POPPUNK_DB"
    rm -rf "$P/assign"
    poppunk_assign --db "$POPPUNK_DB" --query "$P/assemblies.txt" --output "$P/assign" --threads "$T" ${POPPUNK_ARGS:-} \
        > "$P/poppunk_assign.log" 2>&1 || { echo "poppunk_assign FAILED (poppunk_assign.log)"; exit 3; }
    cp "$P/assign/assign_clusters.csv" "$P/clusters.csv"
else
    echo "mode: fit on cohort assemblies (no POPPUNK_DB)"
    cd "$P" || exit 1
    [ -s db/db.h5 ] || poppunk --create-db --r-files assemblies.txt --output db --threads "$T" > create_db.log 2>&1 \
        || { echo "create-db FAILED"; exit 3; }
    poppunk --qc-db --ref-db db --output db_qc --threads "$T" --qc-keep > qc_db.log 2>&1 || true   # report only
    [ -d db_dbscan ] || poppunk --fit-model dbscan --ref-db db --output db_dbscan --threads "$T" > fit_dbscan.log 2>&1 \
        || { echo "dbscan fit FAILED"; exit 4; }
    [ -d db_refine ] || poppunk --fit-model refine --ref-db db --model-dir db_dbscan --output db_refine --threads "$T" \
        > fit_refine.log 2>&1 || { echo "refine FAILED"; exit 5; }
    f=$(ls db_refine/*clusters.csv 2>/dev/null | head -1); [ -s "$f" ] || { echo "no refined clusters file"; exit 6; }
    cp "$f" clusters.csv
fi
echo "done: $(($(wc -l < "$P/clusters.csv") - 1)) isolates in $(tail -n +2 "$P/clusters.csv" | cut -d, -f2 | sort -u | wc -l) clusters"
