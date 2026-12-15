#!/usr/bin/env bash
# Login node, once: create missing envs, check the ones that should already exist.
set -uo pipefail
PIPE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); export PIPE
set -a; . "${1:-$PIPE/st.conf}"; set +a
. "$CONDA_SH"; MM=$(command -v mamba || echo conda)
have() { conda env list | awk '{print $1}' | grep -qx "$1"; }
have "$ENV_MASH" || { echo "creating $ENV_MASH"; $MM create -y -n "$ENV_MASH" -c conda-forge -c bioconda mash; }
have "${ENV_MLST:-mlst}" || { echo "creating ${ENV_MLST:-mlst}"; $MM create -y -n "${ENV_MLST:-mlst}" -c conda-forge -c bioconda mlst; }
[ "${RUN_HIERCC:-0}" = 1 ] && { have "${ENV_CHEWBBACA:-chewbbaca}" || { echo "creating chewbbaca 3.5.3"; $MM create -y -n "${ENV_CHEWBBACA:-chewbbaca}" -c conda-forge -c bioconda chewbbaca=3.5.3; }
  have "${ENV_PHIERCC:-phiercc}" || { echo "creating pHierCC"; $MM create -y -n "${ENV_PHIERCC:-phiercc}" -c conda-forge python=3.9 pip numpy pandas scipy numba scikit-learn click && conda run -n "${ENV_PHIERCC:-phiercc}" pip install "pHierCC==1.24" || conda run -n "${ENV_PHIERCC:-phiercc}" pip install pHierCC; }; }
[ "${RUN_POPPUNK:-0}" = 1 ] && { have "${ENV_POPPUNK:-poppunk}" || { echo "creating poppunk 2.7.8"; $MM create -y -n "${ENV_POPPUNK:-poppunk}" -c conda-forge -c bioconda poppunk=2.7.8 pp-sketchlib=2.1.5 || $MM create -y -n "${ENV_POPPUNK:-poppunk}" -c conda-forge -c bioconda poppunk; }; }
have "$ENV_PY" || { echo "creating $ENV_PY"; $MM create -y -n "$ENV_PY" -c conda-forge python=3.11 pandas scipy openpyxl matplotlib; }
CK=(); [ "${RUN_CHECKM2:-0}" = 1 ] && CK=("$ENV_CHECKM2")
for e in "$ENV_MASH" ${CK[@]+"${CK[@]}"} "$ENV_DVIONT" "$ENV_GUBBINS" "$ENV_SNPDISTS" "$ENV_PY"; do
    have "$e" && echo "ok   $e" || echo "MISSING env: $e"; done
conda run -n "$ENV_DVIONT" bash -c 'dviont --version; command -v samtools minimap2 bcftools' || echo "check dviont_env"
conda run -n "$ENV_GUBBINS" bash -c 'command -v run_gubbins.py mask_gubbins_aln.py' || echo "gubbins: run_gubbins.py / mask_gubbins_aln.py not found"
conda run -n "$ENV_MASH" mash --version || echo "check mash env"
conda run -n "$ENV_SNPDISTS" snp-dists -v || true
conda run -n "${ENV_MLST:-mlst}" bash -c 'mlst --version; mlst --list | tr " " "\n" | grep -x "${MLST_SCHEME:-ecoli_achtman_4}"' || echo "check mlst env / scheme name (mlst --list)"
conda run -n "$ENV_PY" python -c "import pandas, scipy, openpyxl; print('python env ok')" || echo "ENV_PY needs pandas scipy openpyxl"
conda run -n "$ENV_PY" python -c "import sklearn" 2>/dev/null || { echo "adding scikit-learn to $ENV_PY (AMI for HC vs PopPUNK)"; $MM install -y -n "$ENV_PY" -c conda-forge scikit-learn; }
[ "${RUN_HIERCC:-0}" = 1 ] && { conda run -n "${ENV_CHEWBBACA:-chewbbaca}" chewBBACA.py --version || echo "check chewbbaca env"; conda run -n "${ENV_PHIERCC:-phiercc}" bash -c 'command -v pHierCC HCCeval' || echo "check phiercc env (pHierCC / HCCeval)"; [ -d "${CHEWBBACA_SCHEMA:-}" ] && echo "ok   chewBBACA schema: $CHEWBBACA_SCHEMA" || echo "CHEWBBACA_SCHEMA not set / missing"; }
[ "${RUN_POPPUNK:-0}" = 1 ] && { conda run -n "${ENV_POPPUNK:-poppunk}" poppunk_assign --version || echo "check poppunk env"; [ -d "${POPPUNK_DB:-}" ] && echo "ok   PopPUNK DB: $POPPUNK_DB" || echo "POPPUNK_DB not set / missing (escherichia_coli_v2_refs)"; }
conda run -n "$ENV_PY" python -c "import matplotlib" 2>/dev/null || echo "note: no matplotlib in $ENV_PY -- plots skipped"
if [ "${RUN_CHECKM2:-0}" = 1 ]; then [ -s "$CHECKM2_DB" ] || echo "CheckM2 DB not at $CHECKM2_DB"
else [ -s "$CHECKM2_REPORT" ] && echo "ok   CheckM2 report: $CHECKM2_REPORT" || echo "CheckM2 report not at $CHECKM2_REPORT (phase2 also searches under \$RUN)"; fi
