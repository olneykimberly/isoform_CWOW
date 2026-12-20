#!/usr/bin/env bash
#SBATCH --job-name=isomatch_merge
#SBATCH --output=logs/isomatch_merge_%j.out
#SBATCH --error=logs/isomatch_merge_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=72G
#SBATCH --time=12:00:00

set -e
set -o pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"   # submit from scripts/04_isomatch_merge
source ../cwow_config.sh                                        # ROOT, ISO, GC_DIR, GC_RESULTS, genomes

## Change to your conda environment used for this
# ------------------------------------------------------------------------------
# 1. Environment & Path Initialization
# ------------------------------------------------------------------------------
CONDA_BASE=$(conda info --base 2>/dev/null || echo "${HOME}/miniconda3")
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate isomatch_qc_env

set -u

# Ensure user Cargo binaries are in PATH for isomatch
export PATH="${HOME}/.cargo/bin:${PATH}"

## Make sure the paths are correct

# Output directory and reference genome (from ../cwow_config.sh)
WORKDIR="${ISO}"   # results/04_isomatch_merge
REF_GENOME="${XY_LEGACY_FASTA}"   # genome of the original run; chrX/autosomes identical in all CWOW genomes
MANIFEST_FILE="${WORKDIR}/manifest_allSamples.txt"
RUN_LOG="${WORKDIR}/run_summary.tsv"
MAX_THREADS=${SLURM_CPUS_PER_TASK:-42}

mkdir -p "${WORKDIR}/logs"
cd "${WORKDIR}"

# The manifest is written by 01_GTFPreprocessing.slurm; run that first.
if [[ ! -s "${MANIFEST_FILE}" ]]; then
    echo "[ERROR] Manifest missing or empty: ${MANIFEST_FILE}" >&2
    echo "        Run 01_GTFPreprocessing.slurm before merging." >&2
    exit 1
fi
echo "[$(date)] Manifest: ${MANIFEST_FILE} ($(wc -l < "${MANIFEST_FILE}") samples)"
if [[ -s "${WORKDIR}/skipped_samples.tsv" ]] && (( $(wc -l < "${WORKDIR}/skipped_samples.tsv") > 1 )); then
    echo "[WARNING] Samples excluded by GTFPreprocessing (see ${WORKDIR}/skipped_samples.tsv):" >&2
    tail -n +2 "${WORKDIR}/skipped_samples.tsv" | cut -f1 >&2
fi

echo -e "Cohort_Name\tNum_Files\tWall_Time\tPeak_RAM_GB\tExit_Code" > "${RUN_LOG}"

# ------------------------------------------------------------------------------
# 2. Optimized Merge Execution Function
# ------------------------------------------------------------------------------
run_merge() {
    local cohort_name="$1"
    local manifest="$2"
    local out_dir="${WORKDIR}/02_out_${cohort_name}"
    local log_file="${WORKDIR}/logs/${cohort_name}_time.log"
    
    mkdir -p "${out_dir}"
    local num_files
    num_files=$(wc -l < "${manifest}")

    echo "[$(date)] Executing merging of ${cohort_name} on ${num_files} samples using ${MAX_THREADS} threads on Gemini..."

    # Read GTF paths from manifest.
    # Capture the exit code explicitly: under "set -e" a bare failing command
    # would end the script before the failure is logged.
    local exit_code=0
    # GNU time records wall time / peak RAM; run untimed if it is not installed.
    local time_cmd=()
    if [[ -x /usr/bin/time ]]; then
        time_cmd=(/usr/bin/time -v)
    else
        echo "[WARNING] /usr/bin/time not found; wall time and peak RAM will not be recorded." >&2
    fi
    "${time_cmd[@]}" isomatch merge \
        --out "${out_dir}/${cohort_name}" \
        --ref-fa "${REF_GENOME}" \
        --tss-wob 150 \
        --tes-wob 150 \
        $(awk '{print $2}' "${manifest}") 2> "${log_file}" || exit_code=$?
    
    # Extract GNU time metrics
    local peak_kb
    peak_kb=$(grep "Maximum resident set size" "${log_file}" | awk '{print $6}' || true)
    peak_kb=${peak_kb:-0}
    local peak_gb
    peak_gb=$(awk "BEGIN {print ${peak_kb}/1024/1024}")
    local wall_time
    wall_time=$(grep "Elapsed (wall clock)" "${log_file}" | awk '{print $8}' || true)

    echo -e "${cohort_name}\t${num_files}\t${wall_time}\t${peak_gb}\t${exit_code}" >> "${RUN_LOG}"
    echo "[$(date)] Merge completed with exit code ${exit_code} (Peak RAM: ${peak_gb} GB)."
    if (( exit_code != 0 )); then
        echo "[ERROR] isomatch merge failed; see ${log_file}" >&2
        return "${exit_code}"
    fi
}

# Execute merge on the generated manifest
## Cohort name sets the output folder (02_out_<name>). 04_Scalable_PostMergeQC_with_sr.py
## expects "CWOWSamplesCohort"; change both together if you rename it.
run_merge "CWOWSamplesCohort" "${MANIFEST_FILE}"

echo "=================================================="
echo "Gemini Benchmark Summary:"
cat "${RUN_LOG}"
echo "=================================================="
