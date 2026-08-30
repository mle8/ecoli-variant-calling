#!/bin/bash

FLYER_ROOT="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/basecalled_runs/EcVC_P2S_Run5_04172026_MinhLe/flyer_out"
OUT_TSV="$FLYER_ROOT/run5_flyer_qc_summary.tsv"

echo "Writing summary to: $OUT_TSV"
echo -e "sample\tst\tmean_coverage\tstddev_coverage\tcontig_info" > "$OUT_TSV"

find "$FLYER_ROOT" -type f -name "*_qc.txt" | sort | while read -r qc; do
    sample="$(basename "$qc" _qc.txt)"

    contigs=$(awk -F'[,: ]+' '
        /^Contig:/ {
            if (out != "") out = out ";"
            out = out $2 ":" $5
        }
        END { print out }
    ' "$qc")

    st=$(awk '/^MLST:/{getline; print $3}' "$qc")
    mean_cov=$(awk -F':' '/^Mean Coverage Depth:/{gsub(/^[ \t]+/, "", $2); print $2}' "$qc")
    sd_cov=$(awk -F':' '/^Standard Deviation:/{gsub(/^[ \t]+/, "", $2); print $2}' "$qc")

    printf "%s\t%s\t%s\t%s\t%s\n" \
        "$sample" "$st" "$mean_cov" "$sd_cov" "$contigs" >> "$OUT_TSV"
done

echo "✅ Done. Summary TSV: $OUT_TSV"