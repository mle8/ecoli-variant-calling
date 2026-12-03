#!/bin/bash

# Directory containing your FASTA files
HOME_DIR="/rsrch8/home/hlth_prof/mle8/"
INPUT_DIR="$HOME_DIR/Thesis_Project/Ec_assemblies/assembly_subset"
OUTPUT="mlst_results.tsv"

# Write header
echo -e "Sample\tScheme\tST\tAlleles" > "$OUTPUT"

# Loop through all .fasta or .fa files
for file in "$INPUT_DIR"/*.fasta "$INPUT_DIR"/*.fa "$INPUT_DIR"/*.fna; do
    [ -e "$file" ] || continue  # skip if no matching files
    result=$(mlst "$file")
    echo -e "$result" >> "$OUTPUT"
done

echo "✅ MLST results written to $OUTPUT"

