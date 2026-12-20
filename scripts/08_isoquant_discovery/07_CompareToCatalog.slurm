#!/usr/bin/env bash
#SBATCH --job-name=cwow08_cmp
#SBATCH --output=logs/07_compare_%x_%j.out
#SBATCH --error=logs/07_compare_%x_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=6:00:00
# Step 07: cross-validate novel isoforms between IsoQuant (08) and the curated CWOW catalog
# (07, candidate CMP_CANDIDATE) / the full IsoMatch merge. See 07_CompareToCatalog.py.
#   sbatch 07_CompareToCatalog.slurm pilot
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${1:?usage: sbatch 07_CompareToCatalog.slurm <pilot|cohort>}
CMP_CANDIDATE=${CMP_CANDIDATE:-permissive}
CAT=${CAND_DIR}/${CMP_CANDIDATE}/${PREFIX}.${CMP_CANDIDATE}
COMB=${IQ_COMB_DIR}/${SET}
DEC=${IQ_QC_DIR}/${SET}/structural_filter/isoquant_${SET}.structural_decisions.tsv.gz
OUT=${IQ_CMP_DIR}/${SET}
[[ -e ${IQ_QC_DIR}/${SET}/.done ]] || { echo "Run 06 first" >&2; exit 1; }
[[ -e ${CAND_DIR}/${CMP_CANDIDATE}/.done ]] || { echo "07 candidate ${CMP_CANDIDATE} not built" >&2; exit 1; }
if [[ -e ${OUT}/.done ]]; then log "${SET} comparison finished"; exit 0; fi
activate_env "${ENV_PY}"
python 07_CompareToCatalog.py --set "${SET}" \
  --isoquant-gtf "${COMB}/isoquant.${SET}.transcript_models.gtf.gz" --audit "${COMB}/isoquant.${SET}.audit.tsv.gz" \
  --decisions "${DEC}" --catalog-gtf "${CAT}.gtf.gz" --catalog-classification "${CAT}.sqanti3_classification.tsv.gz" \
  --inclusion "${CAT}.inclusion_table.tsv.gz" --merged-gtf "${MERGED_GTF}" --gencode-gtf "${GENCODE_GTF}" \
  --outdir "${OUT}"
touch "${OUT}/.done"
cat "${OUT}/isoquant.${SET}.summary.json" | head -40
