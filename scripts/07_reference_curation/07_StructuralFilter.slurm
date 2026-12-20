#!/usr/bin/env bash
#SBATCH --job-name=cwow07_filter
#SBATCH --output=logs/07_filter_%j.out
#SBATCH --error=logs/07_filter_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=4:00:00
# Steps 07 + 09: structural filter of each finished SQANTI3 run, then the composition check
# (fl10_s10 run vs the fl3_s3 run). Labels with existing decisions are skipped.
# Submit from scripts/07_reference_curation:  sbatch 07_StructuralFilter.slurm [labels...]
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
activate_env "${ENV_PY}"
mkdir -p "${FILTER_DIR}"
LABELS=("$@")
[[ ${#LABELS[@]} -gt 0 ]] || LABELS=("${SQ3_SCENARIO}" "${SQ3_CHECK_SCENARIO}")

for L in "${LABELS[@]}"; do
  D=${SQ3_DIR}/${L}
  if [[ ! -f ${D}/.done ]]; then log "SQANTI3 ${L} not finished; skipping"; continue; fi
  if [[ -s ${FILTER_DIR}/${L}.structural_decisions.tsv.gz ]]; then log "${L} already filtered"; continue; fi
  log "Structural filter: ${L}"
  python 07_StructuralFilter.py --classification "${D}/${PREFIX}.${L}_classification.txt" \
    --junctions "${D}/${PREFIX}.${L}_junctions.txt" --sj-support "${SJ_SUPPORT}" \
    --audit "${EVAL_DIR}/${PREFIX}.par_adjusted_audit.tsv.gz" \
    --input-ids "${SQ3_DIR}/inputs/${L}.transcript_ids.txt" \
    --gtf "${SQ3_DIR}/inputs/${L}.gtf" \
    --rules "${FILTER_RULES}" --label "${L}" --outdir "${FILTER_DIR}"
done

A=${SQ3_SCENARIO}; B=${SQ3_CHECK_SCENARIO}
if [[ -s ${FILTER_DIR}/${A}.structural_decisions.tsv.gz && -s ${FILTER_DIR}/${B}.structural_decisions.tsv.gz ]]; then
  log "Step 09: composition check ${B} vs ${A}"
  python 09_CompositionCheck.py \
    --large-classification "${SQ3_DIR}/${A}/${PREFIX}.${A}_classification.txt" \
    --small-classification "${SQ3_DIR}/${B}/${PREFIX}.${B}_classification.txt" \
    --large-decisions "${FILTER_DIR}/${A}.structural_decisions.tsv.gz" \
    --small-decisions "${FILTER_DIR}/${B}.structural_decisions.tsv.gz" \
    --outdir "${FILTER_DIR}/composition_check_${B}_vs_${A}"
fi
