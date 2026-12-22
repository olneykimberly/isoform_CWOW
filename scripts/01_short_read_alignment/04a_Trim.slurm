#!/usr/bin/env bash
#SBATCH --job-name=cwow01_trim
#SBATCH --output=logs/04a_trim_%A_%a.out
#SBATCH --error=logs/04a_trim_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=4:00:00
# Step 04a: one donor: bbduk trim only, for donors whose original STAR alignment is kept (the XX
# females, sr_source=original). Same bbduk command, adapters (ADAPTERS) and BBDUK_ARGS as the trim
# block of 04_TrimAlign.slurm, and the same output files (trim_1, trim_2, <NPID>_trimmed.done), so
# every donor's trimmed FASTQ is comparable (input to transcript-level short-read quantification).
# Trimmed FASTQ are kept; the raw FASTQ are deleted afterwards unless KEEP_RAW_FASTQ=1.
# Rows come from samples_all.tsv (01 with --set all; females follow the 185 males):
#   SET=all sbatch --array=186-276%20 04a_Trim.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${SET:-all}
activate_env "${ENV_RA}"
TID=${SLURM_ARRAY_TASK_ID:?run as an array}
CPUS=${SLURM_CPUS_PER_TASK:-8}
TSV=${RA_SAMPLES}/samples_${SET}.tsv
get() { awk -F'\t' -v i="${TID}" -v c="$1" 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR>1 && $1==i{print $h[c]}' "${TSV}"; }
NPID=$(get npid); RUN=$(get run)
R1=$(get raw_1); R2=$(get raw_2); T1=$(get trim_1); T2=$(get trim_2)
[[ -n ${NPID} ]] || { echo "No row ${TID} in ${TSV}" >&2; exit 1; }
DONE=${T1%_R1.fastq.gz}.done
if [[ -e ${DONE} ]]; then log "${NPID} already trimmed: ${T1}"; exit 0; fi
[[ -e ${R1%_1.fastq.gz}.done ]] || { echo "${RUN} not downloaded (03)" >&2; exit 1; }
mkdir -p "${TRIM_FQ_DIR}"
SCR=${TMPDIR:-/scratch/${USER}}/cwow01_trim_${SLURM_JOB_ID:-$$}_${TID}
mkdir -p "${SCR}"; trap 'rm -rf "${SCR}"' EXIT

# ---- trim (identical to 04_TrimAlign.slurm)
log "${NPID}: bbduk"
bbduk.sh -Xmx8g threads="${CPUS}" in1="${R1}" in2="${R2}" out1="${SCR}/t1.fq.gz" out2="${SCR}/t2.fq.gz" \
  ref="${ADAPTERS}" ${BBDUK_ARGS} 2> "${SCR}/bbduk.log"
P1=$(($(zcat "${SCR}/t1.fq.gz" | wc -l) / 4)); P2=$(($(zcat "${SCR}/t2.fq.gz" | wc -l) / 4))
[[ ${P1} -eq ${P2} && ${P1} -gt 0 ]] || { echo "${NPID}: trimmed mates differ (${P1} vs ${P2} reads)" >&2; exit 1; }
mv "${SCR}/t1.fq.gz" "${T1}"; mv "${SCR}/t2.fq.gz" "${T2}"; cp "${SCR}/bbduk.log" "${T1%_R1.fastq.gz}.bbduk.log"
touch "${DONE}"
log "${NPID}: ${P1} trimmed pairs -> ${TRIM_FQ_DIR}"
[[ ${KEEP_RAW_FASTQ} == 1 ]] || { rm -f "${R1}" "${R2}"; log "raw FASTQ removed (re-downloadable from SRA)"; }
