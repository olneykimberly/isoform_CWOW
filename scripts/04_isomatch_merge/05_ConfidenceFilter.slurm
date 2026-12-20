#!/usr/bin/env bash
#SBATCH --job-name=confFilter_CWOW
#SBATCH --output=logs/confFilter_CWOW_%j.out
#SBATCH --error=logs/confFilter_CWOW_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=1:30:00

# Step 4: cohort confidence filter of the with_sr IsoMatch merge.
# Run after 03_PostMergeQC.slurm. Writes
#   results/04_isomatch_merge/04_confidence_filter_with_sr_n276/<scenario>/CWOW_with_sr_n276.*
# which the R scripts read through confidence_filter_file() in cwow_plot_functions.R.

set -euo pipefail

CONDA_BASE=$(conda info --base 2>/dev/null || echo "${HOME}/miniconda3")
source "${CONDA_BASE}/etc/profile.d/conda.sh"
set +u
conda activate isomatch_qc_env
set -u

cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"   # submit from scripts/04_isomatch_merge
source ../cwow_config.sh                                        # ISO = results/04_isomatch_merge
mkdir -p logs

MERGED_GTF="${ISO}/02_out_CWOWSamplesCohort/CWOWSamplesCohort.merged.gtf.gz"
CLASSIFICATION="${ISO}/02_out_CWOWSamplesCohort/CWOWSamplesCohort_post_merge_classified.classification.txt.gz"
COUNTS="${ISO}/03_qc_results_CWOWSamplesCohort_with_sr/with_sr_merged_raw_count_matrix_unfiltered.tsv"
MANIFEST="${ISO}/manifest_allSamples.txt"
OUTDIR="${ISO}/04_confidence_filter_with_sr_n276"
N_SAMPLES=$(cut -f1 "${MANIFEST}" | grep -c .)

# NAME:MIN_FL_READS:MIN_SAMPLES -- a transcript passes when it has
# >= MIN_FL_READS FL reads in >= MIN_SAMPLES samples.
SCENARIOS=(
  fl1_s1:1:1        # any FL support: essentially the unfiltered catalog
  fl2_s2:2:2
  fl3_s3:3:3        # default scenario in the R scripts
  fl5_s5:5:5
  fl10_s10:10:10
  fl20_s20:20:20
)
SCEN_ARGS=()
for s in "${SCENARIOS[@]}"; do SCEN_ARGS+=(--scenario "$s"); done

echo "[$(date)] Confidence filter: ${N_SAMPLES} samples, scenarios: ${SCENARIOS[*]}"

# No structural-category restriction: categories are recorded in the audit and
# in each filter_summary.json. To restrict, add e.g.
#   --allowed-categories full-splice_match incomplete-splice_match novel_in_catalog novel_not_in_catalog
# (labels must match the classification file exactly).
python 05_CohortConfidenceFilter_with_sr.py \
  --merged-gtf "${MERGED_GTF}" \
  --counts "${COUNTS}" \
  --classification "${CLASSIFICATION}" \
  --sample-manifest "${MANIFEST}" \
  --expected-samples "${N_SAMPLES}" \
  --outdir "${OUTDIR}" \
  --prefix CWOW_with_sr_n276 \
  "${SCEN_ARGS[@]}"

echo "[$(date)] Done."
cat "${OUTDIR}/CWOW_with_sr_n276.scenario_summary.tsv"
