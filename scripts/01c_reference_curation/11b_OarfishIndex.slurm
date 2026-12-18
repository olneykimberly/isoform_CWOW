#!/usr/bin/env bash
#SBATCH --job-name=cwow01c_oarfidx
#SBATCH --output=logs/11b_index_%A_%a.out
#SBATCH --error=logs/11b_index_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=6:00:00
#SBATCH --array=1-3
# Step 11b: one Oarfish index per row of references.tsv (candidate x index set: XX, XY, and
# XY_catalog_only for the sex-check reference = 3 rows with the single fl3_s3 candidate; 11a logs the count), built
# once and reused by every pilot task. Existing indexes are kept.
# Submit from scripts/01c_reference_curation after 11a:  sbatch 11b_OarfishIndex.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
activate_env "${ENV_OARFISH}"
ROW=$(awk -F'\t' -v i="${SLURM_ARRAY_TASK_ID:-1}" 'NR==i+1' "${PILOT_DIR}/references.tsv")
[[ -n ${ROW} ]] || { echo "No reference row ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }
IFS=$'\t' read -r REF ISET FASTA INDEX <<< "${ROW}"
if [[ -e ${INDEX}.done ]]; then log "Index exists: ${INDEX}"; exit 0; fi
mkdir -p "$(dirname "${INDEX}")"
log "Indexing ${REF} ${ISET}: ${FASTA}"
python "${SCRIPT_DIR}/run_timed.py" "${INDEX}.build_stats.json" -- \
  oarfish --only-index --annotated "${FASTA}" --index-out "${INDEX}" \
  --seq-tech pac-bio-hifi --threads "${SLURM_CPUS_PER_TASK:-16}"
oarfish --version > "${INDEX}.oarfish_version.txt"
touch "${INDEX}.done"
cat "${INDEX}.build_stats.json"
