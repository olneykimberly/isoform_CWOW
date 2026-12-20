#!/usr/bin/env bash
#SBATCH --job-name=gtf_prep
#SBATCH --output=logs/gtf_prep_%j.out
#SBATCH --error=logs/gtf_prep_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --partition=compute

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"   # submit from scripts/04_isomatch_merge
source ../cwow_config.sh                                        # ROOT, ISO, GC_DIR, GC_RESULTS, genomes

# ------------------------------------------------------------------------------
# 1. Conda Environment Initialization
# ------------------------------------------------------------------------------
CONDA_BASE=$(conda info --base 2>/dev/null || echo "${HOME}/miniconda3")
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate isomatch_qc_env

mkdir -p logs

# ------------------------------------------------------------------------------
# 2. Directory & Path Setup
# ------------------------------------------------------------------------------
export PATH="${HOME}/.cargo/bin:${PATH}"

REF_FA="${XY_LEGACY_FASTA}"   # genome of the original run; chrX/autosomes identical in all CWOW genomes
# Sample list: tab-separated with a header; sample IDs are read from the column
# named SAMPLE_COL and must be full sample IDs (e.g. CWOW_NA99167-LBD-S).
# The with_sr completion table lists every cohort sample.
SAMPLE_LIST="${GC_DIR}/SQANTI3_with_sr_completion_check/SQANTI3_with_sr_all_samples.tsv"   # step 02
SAMPLE_COL="sample_id"
DATA_BASE_DIR="${GC_RESULTS}"   # per-sample GrandCanyon outputs (step 02)

# Only SQANTI3 runs WITH short-read support (sqanti3_with_sr) are merged.
# A sample is merged only if BOTH files below exist and are non-empty;
# otherwise it is SKIPPED (excluded from the merge and listed in
# ${OUTPUT_DIR}/skipped_samples.tsv) rather than failing the run.
#   <sample>.sqanti3_with_sr_rescued.gtf                 -> merge input
#   <sample>.sqanti3_with_sr_rescued_classification.txt  -> post-merge QC input
WITH_SR_GTF_SUFFIX=".sqanti3_with_sr_rescued.gtf"
WITH_SR_CLASS_SUFFIX=".sqanti3_with_sr_rescued_classification.txt"

OUTPUT_DIR="${ISO}/"   # results/04_isomatch_merge
OUTPUT_DIR="${OUTPUT_DIR%/}"
SORTED_DIR="${OUTPUT_DIR}/01_sorted_gtfs"
STATUS_DIR="${OUTPUT_DIR}/01_sorted_gtfs_status"

mkdir -p "${SORTED_DIR}" "${STATUS_DIR}"

# Use the number of CPUs allocated by Slurm.
MAX_JOBS=${SLURM_CPUS_PER_TASK:-16}

# ------------------------------------------------------------------------------
# 3. Convert and Sort One Sample
# ------------------------------------------------------------------------------
process_sample() {
    local sample_id="$1"
    local project_id
    local sample_dir
    local raw_gtf
    local class_file
    local final_gtf
    local tmp_gtf
    local status_file

    status_file="${STATUS_DIR}/${sample_id}.status"
    rm -f "${status_file}"

    # Build the exact expected paths (no wildcard search, so the standard
    # long-read-only SQANTI3 outputs can never be picked up by mistake).
    # Layout: <base>/<project>/<project>/rna/isoforms/isoseq/<sample>/<sample><suffix>
    # where <project> is the sample ID up to the first "-" (e.g. CWOW_NA99167).
    project_id="${sample_id%%-*}"
    sample_dir="${DATA_BASE_DIR}/${project_id}/${project_id}/rna/isoforms/isoseq/${sample_id}"
    raw_gtf="${sample_dir}/${sample_id}${WITH_SR_GTF_SUFFIX}"
    class_file="${sample_dir}/${sample_id}${WITH_SR_CLASS_SUFFIX}"

    if [[ ! -s "${raw_gtf}" ]]; then
        echo "  [SKIP] ${sample_id}: with_sr rescued GTF missing or empty: ${raw_gtf}" >&2
        printf "SKIPPED\tMissing or empty with_sr rescued GTF: %s\n" "${raw_gtf}" > "${status_file}"
        return 0
    fi

    if [[ ! -s "${class_file}" ]]; then
        echo "  [SKIP] ${sample_id}: with_sr rescued classification missing or empty: ${class_file}" >&2
        printf "SKIPPED\tMissing or empty with_sr rescued classification: %s\n" "${class_file}" > "${status_file}"
        return 0
    fi

    echo "  -> ${sample_id}: selected ${raw_gtf}"

    final_gtf="${SORTED_DIR}/${sample_id}.sorted.gtf"
    tmp_gtf="${final_gtf}.tmp.${SLURM_JOB_ID:-$$}.${BASHPID}"

    # Remove stale temporary output from this invocation if present.
    rm -f "${tmp_gtf}"

    # Write to a temporary file first. The final filename is created only after
    # gffread + sort finish successfully and produce a non-empty result.
    if ! gffread "${raw_gtf}" -g "${REF_FA}" -T -o - | sort -k1,1 -k4,4n > "${tmp_gtf}"; then
        echo "  [ERROR] gffread/sort failed for sample: ${sample_id}" >&2
        rm -f "${tmp_gtf}"
        printf "FAILED\tgffread/sort failed\n" > "${status_file}"
        return 1
    fi

    if [[ ! -s "${tmp_gtf}" ]]; then
        echo "  [ERROR] Sorted GTF is empty for sample: ${sample_id}" >&2
        rm -f "${tmp_gtf}"
        printf "FAILED\tSorted GTF was empty\n" > "${status_file}"
        return 1
    fi

    # Atomic rename: manifest can never see a partially written final file.
    mv -f "${tmp_gtf}" "${final_gtf}"

    printf "SUCCESS\t%s\n" "${final_gtf}" > "${status_file}"
    echo "  [OK] ${sample_id}: ${final_gtf}"
}

export -f process_sample
export DATA_BASE_DIR REF_FA SORTED_DIR STATUS_DIR WITH_SR_GTF_SUFFIX WITH_SR_CLASS_SUFFIX

# ------------------------------------------------------------------------------
# 4. Read Sample IDs
# ------------------------------------------------------------------------------
echo "[$(date)] Reading sample IDs from ${SAMPLE_LIST}..."

COL_IDX=$(head -n 1 "${SAMPLE_LIST}" | tr -d '\r' | awk -F'\t' -v name="${SAMPLE_COL}" '{
    for (i=1; i<=NF; i++) {
        clean_val = $i
        gsub(/^[" ]+|[" ]+$/, "", clean_val)
        if (clean_val == name) { print i; exit }
    }
}')

if [[ -z "${COL_IDX}" ]]; then
    echo "[ERROR] Could not find column '${SAMPLE_COL}' in ${SAMPLE_LIST}" >&2
    exit 1
fi

echo "[$(date)] Found '${SAMPLE_COL}' at column index ${COL_IDX}."

# IMPORTANT: process substitution (< <(...)) keeps this while loop in the
# current shell. Do NOT replace it with "... | while read ..." because then
# the loop runs in a subshell and the final wait cannot reliably wait for its jobs.
mapfile -t SAMPLE_IDS < <(
    tail -n +2 "${SAMPLE_LIST}" | tr -d '\r' | awk -F'\t' -v col="${COL_IDX}" '{
        sample_val = $col
        gsub(/^[" ]+|[" ]+$/, "", sample_val)
        if (length(sample_val) > 0) print sample_val
    }'
)

dup_ids=$(printf '%s\n' "${SAMPLE_IDS[@]}" | sort | uniq -d)
if [[ -n "${dup_ids}" ]]; then
    echo "[ERROR] Duplicate sample IDs in ${SAMPLE_LIST}: ${dup_ids}" >&2
    exit 1
fi

if (( ${#SAMPLE_IDS[@]} == 0 )); then
    echo "[ERROR] No sample IDs were found in ${SAMPLE_LIST}" >&2
    exit 1
fi

echo "[$(date)] Step 1: Processing ${#SAMPLE_IDS[@]} samples with up to ${MAX_JOBS} concurrent jobs..."

# Remove status files from a previous run so stale successes cannot be reused.
rm -f "${STATUS_DIR}"/*.status

# ------------------------------------------------------------------------------
# 5. Launch Background Jobs and ACTUALLY Wait for All of Them
# ------------------------------------------------------------------------------
pids=()
pid_samples=()

for sample_id in "${SAMPLE_IDS[@]}"; do
    echo "  -> Starting sample: ${sample_id}"
    process_sample "${sample_id}" &
    pids+=("$!")
    pid_samples+=("${sample_id}")

    # Throttle to MAX_JOBS active processes.
    while (( $(jobs -rp | wc -l) >= MAX_JOBS )); do
        sleep 0.5
    done
done

# Wait on every PID individually so failures are captured without set -e
# terminating before we can report all failed samples.
failed=0
for i in "${!pids[@]}"; do
    if ! wait "${pids[$i]}"; then
        echo "[ERROR] Sample failed: ${pid_samples[$i]}" >&2
        failed=$((failed + 1))
    fi
done

echo "[$(date)] All background sample jobs have finished."

# ------------------------------------------------------------------------------
# 6. Validate Every Requested Sample Before Manifest Creation
# ------------------------------------------------------------------------------
validation_failed=0
successful_gtfs=()
skipped_samples=()
SKIPPED_FILE="${OUTPUT_DIR}/skipped_samples.tsv"
TMP_SKIPPED="${SKIPPED_FILE}.tmp.${SLURM_JOB_ID:-$$}"
printf "sample_id\treason\n" > "${TMP_SKIPPED}"

for sample_id in "${SAMPLE_IDS[@]}"; do
    status_file="${STATUS_DIR}/${sample_id}.status"

    if [[ ! -s "${status_file}" ]]; then
        echo "[ERROR] No completion status found for sample: ${sample_id}" >&2
        validation_failed=$((validation_failed + 1))
        continue
    fi

    status=$(cut -f1 "${status_file}")

    if [[ "${status}" == "SKIPPED" ]]; then
        reason=$(cut -f2- "${status_file}")
        printf "%s\t%s\n" "${sample_id}" "${reason}" >> "${TMP_SKIPPED}"
        skipped_samples+=("${sample_id}")
        continue
    fi

    if [[ "${status}" != "SUCCESS" ]]; then
        reason=$(cut -f2- "${status_file}")
        echo "[ERROR] ${sample_id}: ${reason}" >&2
        validation_failed=$((validation_failed + 1))
        continue
    fi

    sorted_gtf=$(cut -f2- "${status_file}")

    if [[ ! -s "${sorted_gtf}" ]]; then
        echo "[ERROR] ${sample_id}: expected sorted GTF is missing or empty: ${sorted_gtf}" >&2
        validation_failed=$((validation_failed + 1))
        continue
    fi

    successful_gtfs+=("${sorted_gtf}")
done

if (( failed > 0 || validation_failed > 0 )); then
    echo "[ERROR] GTF preprocessing did not complete successfully for all samples." >&2
    echo "        Background job failures: ${failed}" >&2
    echo "        Validation failures:     ${validation_failed}" >&2
    echo "        Manifest will NOT be created from an incomplete run." >&2
    rm -f "${TMP_SKIPPED}"
    exit 1
fi

mv -f "${TMP_SKIPPED}" "${SKIPPED_FILE}"

if (( ${#successful_gtfs[@]} == 0 )); then
    echo "[ERROR] No samples have complete with_sr outputs; nothing to merge." >&2
    exit 1
fi

echo "[$(date)] Step 1 complete: ${#successful_gtfs[@]} of ${#SAMPLE_IDS[@]} samples have non-empty sorted with_sr GTFs."
if (( ${#skipped_samples[@]} > 0 )); then
    echo "[WARNING] ${#skipped_samples[@]} sample(s) SKIPPED (no complete with_sr outputs) and excluded from the merge:" >&2
    printf '          %s\n' "${skipped_samples[@]}" >&2
    echo "          Details: ${SKIPPED_FILE}" >&2
fi

# ------------------------------------------------------------------------------
# 7. Generate Manifest ONLY From Successfully Validated Outputs
# ------------------------------------------------------------------------------
echo "[$(date)] Step 2: Generating manifest..."

MANIFEST="${OUTPUT_DIR}/manifest_allSamples.txt"
TMP_MANIFEST="${MANIFEST}.tmp.${SLURM_JOB_ID:-$$}"
> "${TMP_MANIFEST}"

for sorted_gtf in "${successful_gtfs[@]}"; do
    actual_id=$(basename "${sorted_gtf}" .sorted.gtf)
    printf "%s\t%s\n" "${actual_id}" "${sorted_gtf}" >> "${TMP_MANIFEST}"
done

manifest_count=$(wc -l < "${TMP_MANIFEST}")
expected_count=${#successful_gtfs[@]}

if (( manifest_count != expected_count )); then
    echo "[ERROR] Manifest has ${manifest_count} entries but ${expected_count} samples were expected." >&2
    rm -f "${TMP_MANIFEST}"
    exit 1
fi

# Publish manifest atomically only after it passes validation.
mv -f "${TMP_MANIFEST}" "${MANIFEST}"

echo "[$(date)] Step 2 complete."
echo "Manifest: ${MANIFEST}"
echo "Samples in manifest: ${manifest_count}"
echo "Samples skipped (no complete with_sr outputs): ${#skipped_samples[@]} (see ${SKIPPED_FILE})"
