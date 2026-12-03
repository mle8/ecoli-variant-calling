#!/bin/bash

BASE=/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies

RECURSIVE_DIR=${BASE}/recursive_cgmlst_final_loci2750
SUMMARY=${RECURSIVE_DIR}/recursive_cgmlst_summary.tsv
GROUPS_DIR=${RECURSIVE_DIR}/recursive_groups

META=${BASE}/metadata.tsv

FASTA_DIR=${BASE}/fasta_files
FASTQ_DIR=${BASE}/fastq_files   # change if needed

OUT=${BASE}/variant_calling
mkdir -p "$OUT"

LOG=${OUT}/prepare_variant_calling_inputs.log
MISSING_META=${OUT}/missing_metadata.tsv
MISSING_FASTA=${OUT}/missing_fasta.tsv
MISSING_FASTQ=${OUT}/missing_fastq.tsv
COPIED=${OUT}/copied_files.tsv

echo "Starting at $(date)" > "$LOG"
echo -e "group_id\tdecision\tfull_id" > "$MISSING_META"
echo -e "group_id\tdecision\tfull_id" > "$MISSING_FASTA"
echo -e "group_id\tdecision\tfull_id\tclean_id" > "$MISSING_FASTQ"
echo -e "group_id\tdecision\ttype\tsource\tdestination" > "$COPIED"

# Simple lookup table:
# metadata.tsv column 5 = full_id
# metadata.tsv column 1 = clean id
MAP=${OUT}/full_id_to_clean_id.tsv
awk -F'\t' 'NR > 1 && $5 != "" && $5 != "NA" {print $5 "\t" $1}' "$META" > "$MAP"

# Included stop categories
awk -F'\t' '
NR > 1 &&
($5 == "STOP_PRIMARY" ||
 $5 == "STOP_EXPLORATORY" ||
 $5 == "STOP_TERMINAL_SIZE" ||
 $5 == "STOP_MAX_DEPTH" ||
 $5 == "STOP_SMALL" ||
 $5 == "STOP_PAIR_POOR") {
    print $1 "\t" $5
}
' "$SUMMARY" | while IFS=$'\t' read -r group_id decision; do

    ids_file="${GROUPS_DIR}/${group_id}/ids.txt"

    if [[ ! -f "$ids_file" ]]; then
        echo "WARNING: missing ids.txt for ${group_id}" | tee -a "$LOG"
        continue
    fi

    dest_base="${OUT}/${decision}/${group_id}"
    dest_fasta="${dest_base}/fasta_files"
    dest_fastq="${dest_base}/fastq_files"
    mkdir -p "$dest_fasta" "$dest_fastq"

    echo "Processing ${group_id} (${decision})" | tee -a "$LOG"

    while read -r full_id; do
        [[ -z "$full_id" ]] && continue

        # Look up clean ID from metadata map
        clean_id=$(awk -F'\t' -v q="$full_id" '$1 == q {print $2; exit}' "$MAP")

        if [[ -z "$clean_id" ]]; then
            echo -e "${group_id}\t${decision}\t${full_id}" >> "$MISSING_META"
        fi

        # Copy FASTA by full_id
        fasta_found=0
        for ext in fasta fa fna fas; do
            fasta="${FASTA_DIR}/${full_id}.${ext}"
            if [[ -f "$fasta" ]]; then
                cp -n "$fasta" "$dest_fasta/"
                echo -e "${group_id}\t${decision}\tfasta\t${fasta}\t${dest_fasta}/$(basename "$fasta")" >> "$COPIED"
                fasta_found=1
                break
            fi
        done

        if [[ "$fasta_found" -eq 0 ]]; then
            echo -e "${group_id}\t${decision}\t${full_id}" >> "$MISSING_FASTA"
        fi

		# Copy FASTQ by clean_id
		if [[ -n "$clean_id" ]]; then
			fastq_found=0

			while IFS= read -r fq; do
				[[ -e "$fq" || -L "$fq" ]] || continue

				# cp -P preserves the symlink itself.
				# If you want to copy the actual FASTQ content instead, use plain cp instead of cp -P.
				cp -P -n "$fq" "$dest_fastq/"

				echo -e "${group_id}\t${decision}\tfastq\t${fq}\t${dest_fastq}/$(basename "$fq")" >> "$COPIED"
				fastq_found=1
			done < <(find "$FASTQ_DIR" \( -type f -o -type l \) \( \
				-name "${clean_id}*.fastq.gz" -o \
				-name "*${clean_id}*.fastq.gz" -o \
				-name "${clean_id}*.fq.gz" -o \
				-name "*${clean_id}*.fq.gz" \
			\))

			if [[ "$fastq_found" -eq 0 ]]; then
				echo -e "${group_id}\t${decision}\t${full_id}\t${clean_id}" >> "$MISSING_FASTQ"
			fi
		fi
    done < "$ids_file"

done

echo "Finished at $(date)" | tee -a "$LOG"

echo "Missing metadata: $MISSING_META" | tee -a "$LOG"
echo "Missing FASTA: $MISSING_FASTA" | tee -a "$LOG"
echo "Missing FASTQ: $MISSING_FASTQ" | tee -a "$LOG"
echo "Copied files: $COPIED" | tee -a "$LOG"