#!/usr/bin/env bash
#SBATCH --job-name=cwow_snakemake
#SBATCH --output=logs/snakemake_%j.out
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
# Snakemake controller: a small, long job that submits every rule as its own SLURM job
# (workflow/profiles/slurm) and waits for them. Submit from the repository root:
#   sbatch workflow/run_snakemake.slurm                              default target below
#   sbatch workflow/run_snakemake.slurm all                          any target(s)
#   sbatch workflow/run_snakemake.slurm grandcanyon_rerun_jsons -n   extra Snakemake options after the target
# Stop it with scancel: running rule jobs are cancelled too; resubmit to continue (finished jobs are kept).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
[[ -f workflow/Snakefile ]] || { echo "Submit from the repository root" >&2; exit 1; }
source /tgen_labs/jfryer/kolney/tools/miniconda3/etc/profile.d/conda.sh
set +u; conda activate snakemake_cwow; set -u
[[ $# -gt 0 ]] || set -- grandcanyon_rerun_jsons
echo "[$(date '+%F %T')] snakemake $* on $(hostname)"
snakemake "$@" --profile workflow/profiles/slurm --rerun-triggers mtime
echo "[$(date '+%F %T')] done"
