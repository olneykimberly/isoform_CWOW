#!/usr/bin/env bash
#SBATCH --job-name=qc_CWOWsamples
#SBATCH --output=logs/qc_CWOWsamples_%j.out
#SBATCH --error=logs/qc_CWOWsamples_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=5:00:00

set -euo pipefail

# ------------------------------------------------------------------------------
# Environment Setup
# ------------------------------------------------------------------------------
CONDA_BASE=$(conda info --base 2>/dev/null || echo "${HOME}/miniconda3")
source "${CONDA_BASE}/etc/profile.d/conda.sh"
set +u
conda activate isomatch_qc_env
set -u

export PATH="${HOME}/.cargo/bin:${PATH}"

cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"   # submit from scripts/04_isomatch_merge
mkdir -p logs
# Paths for the Python script (repository-relative and site-specific): ../cwow_config.sh
source ../cwow_config.sh
export GC_DIR GC_RESULTS ISO XY_LEGACY_FASTA GENCODE_GTF

echo "[$(date)] Starting Post-Merge QC Analysis on using ${SLURM_CPUS_PER_TASK} threads..."

# Execute Python QC script
python 04_Scalable_PostMergeQC_with_sr.py

echo "[$(date)] QC Analysis complete!"