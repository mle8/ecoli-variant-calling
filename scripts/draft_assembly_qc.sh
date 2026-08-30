#!/usr/bin/env bash

set -euo pipefail

BASE_DIR="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/basecalled_runs/EcVC_P2S_Run4_03042026_MinhLe/EcVC_P2S_Run4_03042026_MinhLe_demux_fastq_files/flyer_no_meta_out"
OUT_FILE="${BASE_DIR}/run4_draft_assembly_summary_no_meta.tsv"

# Header
printf "sample\tcontig_count\ttotal_length\tlongest_contig\tchromosome_ge_4.5Mb\tcircular_contig_count\tlargest_contig_circular\tcontig_details\n" > "$OUT_FILE"

find "$BASE_DIR" -type f -name "*_draft_assembly_info.txt" | sort | while read -r file; do
    sample=$(basename "$file" "_draft_assembly_info.txt")

    awk -v sample="$sample" '
    BEGIN {
        FS="\t"
        contig_count = 0
        total_length = 0
        longest_contig = 0
        circular_contig_count = 0
        largest_contig_circular = "NA"
        contig_details = ""
    }

    # Skip header and comment lines
    /^#/ { next }
    NF < 4 { next }

    {
        seq_name = $1
        len = $2 + 0
        cov = $3
        circ = $4

        contig_count++
        total_length += len

        if (circ == "Y") {
            circular_contig_count++
        }

        if (len > longest_contig) {
            longest_contig = len
            largest_contig_circular = circ
        }

        detail = seq_name ":" len ":circ=" circ
        if (contig_details == "") {
            contig_details = detail
        } else {
            contig_details = contig_details ";" detail
        }
    }

    END {
        chromosome_ge_4Mb = (longest_contig >= 4500000 ? "Y" : "N")

        print sample "\t" \
              contig_count "\t" \
              total_length "\t" \
              longest_contig "\t" \
              chromosome_ge_4Mb "\t" \
              circular_contig_count "\t" \
              largest_contig_circular "\t" \
              contig_details
    }' "$file" >> "$OUT_FILE"
done

echo "Done. Summary written to: $OUT_FILE"