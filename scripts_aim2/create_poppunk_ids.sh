FASTA_DIR="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/fasta_files"
OUT_DIR="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies"
OUT="${OUT_DIR}/id.txt"

mkdir -p "$OUT_DIR"

find "$FASTA_DIR" -maxdepth 1 -type f \
  \( -name "*.fa" -o -name "*.fasta" -o -name "*.fna" -o \
     -name "*.fa.gz" -o -name "*.fasta.gz" -o -name "*.fna.gz" \) \
  | sort -V \
  | awk 'BEGIN{OFS="\t"} {
      path=$0
      name=$0
      sub(/^.*\//, "", name)
      sub(/\.gz$/, "", name)
      sub(/\.(fa|fasta|fna)$/, "", name)
      print name, path
    }' > "$OUT"

echo "Created: $OUT"
wc -l "$OUT"
head "$OUT"