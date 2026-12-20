#!/usr/bin/env bash
#SBATCH --job-name=cwow08_comb
#SBATCH --output=logs/05_combine_%x_%j.out
#SBATCH --error=logs/05_combine_%x_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=4:00:00
# Step 05: combine the IsoQuant chunks of a read set (see 05_CombineChunks.py).
#   sbatch 05_CombineChunks.slurm pilot
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${1:?usage: sbatch 05_CombineChunks.slurm <pilot|cohort>}
OUT=${IQ_COMB_DIR}/${SET}
if [[ -e ${OUT}/.done ]]; then log "${SET} already combined: ${OUT}"; exit 0; fi
activate_env "${ENV_PY}"
python 05_CombineChunks.py --set "${SET}" --run-dir "${IQ_RUN_DIR}/${SET}" \
  --chunks "${IQ_SAMPLES_DIR}/chunks_${SET}.tsv" --samples "${IQ_SAMPLES_DIR}/samples_${SET}.tsv" \
  --gencode-gtf "${GENCODE_GTF}" --outdir "${OUT}"
touch "${OUT}/.done"
cat "${OUT}/isoquant.${SET}.summary.json" | head -30
