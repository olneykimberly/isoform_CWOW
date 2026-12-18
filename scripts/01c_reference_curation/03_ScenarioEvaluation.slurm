#!/usr/bin/env bash
#SBATCH --job-name=cwow01c_eval
#SBATCH --output=logs/03_eval_%j.out
#SBATCH --error=logs/03_eval_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=4:00:00
# Steps 02 + 03: chrY PAR resolution (GTF only, ~2 min) then one streaming pass over the
# 4.4 GB unfiltered FL matrix evaluating every scenario in config.sh (~30-60 min).
# Each step is skipped when its outputs already exist.
# Submit from scripts/01c_reference_curation:  sbatch 03_ScenarioEvaluation.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
activate_env "${ENV_PY}"
mkdir -p "${PAR_DIR}" "${EVAL_DIR}"

if [[ ! -s ${PAR_DIR}/par_transcript_map.tsv ]]; then
  log "Step 02: resolving chrY PAR transcripts"
  python 02_ResolvePAR.py --merged-gtf "${MERGED_GTF}" --outdir "${PAR_DIR}" --wobble "${ISOMATCH_WOBBLE}"
fi

SCEN_ARGS=()
for s in ${SCENARIOS}; do SCEN_ARGS+=(--scenario "$s"); done
log "Step 03: scenario evaluation (${SCENARIOS})"
python 03_ScenarioEvaluation.py --counts "${COUNTS}" --audit "${AUDIT}" \
  --par-map "${PAR_DIR}/par_transcript_map.tsv" --metadata "${METADATA}" --manifest "${MANIFEST}" \
  --expected-samples "${EXPECTED_SAMPLES}" "${SCEN_ARGS[@]}" --write-counts "${SQ3_SCENARIO}" \
  --prefix "${PREFIX}" --outdir "${EVAL_DIR}"
log "Done. Figures: Rscript 04_ScenarioEvaluation_Figures.R (or source it in Posit)"
