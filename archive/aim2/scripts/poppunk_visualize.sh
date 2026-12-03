DB="/rsrch8/home/hlth_prof/mle8/Thesis_Project/poppunk_db/escherichia_coli_v2_refs"
QDB="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/ecvc_poppunk_assign"
INFO="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/ecvc_poppunk_assign/poppunk_hiercc_overlay.with_evaluable.csv"
INCLUDE="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/ecvc_poppunk_assign/ecvc_query_samples.txt"
VIZ_QUERY="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies/ecvc_poppunk_viz_query_only"

poppunk_visualise \
  --ref-db "$DB" \
  --query-db "$QDB" \
  --output "$VIZ_QUERY" \
  --grapetree \
  --microreact \
  --phandango \
  --tree both \
  --include-files "$INCLUDE" \
  --info-csv "$INFO" \
  --threads 16 \
  --overwrite