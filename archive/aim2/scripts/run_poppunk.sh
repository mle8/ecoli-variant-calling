DB="/rsrch8/home/hlth_prof/mle8/Thesis_Project/poppunk_db/escherichia_coli_v2_refs"
QUERY="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/id.txt"
OUT="/rsrch8/home/hlth_prof/mle8/Thesis_Project/poppunk_db/ecvc_poppunk_assign"

poppunk_assign \
  --db "$DB" \
  --query "$QUERY" \
  --output "$OUT" \
  --threads 16 \
  --overwrite