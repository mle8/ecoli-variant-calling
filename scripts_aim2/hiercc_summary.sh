#/bin/bash

BASE=/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies

# python summarize_all_hiercc_groups.py \
  # --hiercc ${BASE}/phiercc_out/cgMLST95/cgMLST95_HierCC.with_original_ids.tsv \
  # --eval ${BASE}/phiercc_out/cgMLST95/cgMLST95_HierCC_eval.tsv \
  # --metadata ${BASE}/metadata.tsv \
  # --outdir ${BASE}/hiercc_group_support/cgMLST95_all \
  # --panel cgMLST95 \
  # --hc-mode all \
  # --min-size 1

# python summarize_all_hiercc_groups.py \
  # --hiercc ${BASE}/phiercc_out/cgMLST99/cgMLST99_HierCC.with_original_ids.tsv \
  # --eval ${BASE}/phiercc_out/cgMLST99/cgMLST99_HierCC_eval.tsv \
  # --metadata ${BASE}/metadata.tsv \
  # --outdir ${BASE}/hiercc_group_support/cgMLST99_all \
  # --panel cgMLST99 \
  # --hc-mode all \
  # --min-size 1
  
# python collapse_hiercc_candidate_groups.py \
  # --summary ${BASE}/hiercc_group_support/cgMLST95_all/group_summary_all_hc_levels.tsv \
  # --outdir ${BASE}/hiercc_group_support/cgMLST95_candidates \
  # --min-size 20 \
  # --min-pairs 5

# python collapse_hiercc_candidate_groups.py \
  # --summary ${BASE}/hiercc_group_support/cgMLST99_all/group_summary_all_hc_levels.tsv \
  # --outdir ${BASE}/hiercc_group_support/cgMLST99_candidates \
  # --min-size 20 \
  # --min-pairs 5

python select_hiercc_levels_by_hcceval.py \
  --hiercc ${BASE}/phiercc_out/cgMLST95/cgMLST95_HierCC.with_original_ids.tsv \
  --eval ${BASE}/phiercc_out/cgMLST95/cgMLST95_HierCC_eval.tsv \
  --metadata ${BASE}/metadata.tsv \
  --outdir ${BASE}/hiercc_group_support/cgMLST95_hcceval_selected \
  --panel cgMLST95 \
  --nmi-threshold 0.90 \
  --block-mode complete \
  --min-isolates 20 \
  --min-pairs 5

python select_hiercc_levels_by_hcceval.py \
  --hiercc ${BASE}/phiercc_out/cgMLST99/cgMLST99_HierCC.with_original_ids.tsv \
  --eval ${BASE}/phiercc_out/cgMLST99/cgMLST99_HierCC_eval.tsv \
  --metadata ${BASE}/metadata.tsv \
  --outdir ${BASE}/hiercc_group_support/cgMLST99_hcceval_selected \
  --panel cgMLST99 \
  --nmi-threshold 0.90 \
  --block-mode complete \
  --min-isolates 20 \
  --min-pairs 5