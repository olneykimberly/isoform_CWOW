#!/usr/bin/env bash
#SBATCH --job-name=cwow01_summary
#SBATCH --output=logs/05_summary_%j.out
#SBATCH --error=logs/05_summary_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2:00:00
# Step 05: summary of the alignment + manifest of all 276 donors' STAR BAMs / SJ files (RA_MANIFEST):
# donors aligned by 04 get the new files, the others their original starAligned_SCC files.
# Pass --allow-incomplete for a partial summary:
#   sbatch 05_Summarize.slurm                      after all donors of samples_${SET}.tsv finished
#   sbatch 05_Summarize.slurm --allow-incomplete   e.g. after the first test donor
#   SET=all sbatch 05_Summarize.slurm              when every donor was aligned (SET=all in 03/04)
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
activate_env "${ENV_RA}"
OLD_ARGS=(); [[ -d ${OLD_STAR_DIR} ]] && OLD_ARGS=(--old-star-dir "${OLD_STAR_DIR}")
python 05_Summarize.py --samples "${RA_SAMPLES}/samples_${SET:-males}.tsv" --donor-sj-files "${DONOR_SJ_FILES}" \
  "${OLD_ARGS[@]}" --new-star-dir "${NEW_STAR_DIR}" --gencode-gtf "${GENCODE_GTF}" \
  --manifest "${RA_MANIFEST}" --outdir "${RA_SUMMARY}" "$@"
