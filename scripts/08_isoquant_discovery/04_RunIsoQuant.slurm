#!/usr/bin/env bash
#SBATCH --job-name=cwow08_iq
#SBATCH --output=logs/04_isoquant_%x_%A_%a.out
#SBATCH --error=logs/04_isoquant_%x_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=192G
#SBATCH --time=48:00:00
# Step 04: IsoQuant 4.2.0 transcript discovery + quantification on one chromosome chunk of a
# read set. All donors of the set are ONE experiment (one GTF, per-donor counts); reads come
# from the 03 genome BAMs; GENCODE v38 guides the reference-based assignment; short-read STAR
# BAMs (if IQ_USE_SHORT_READS=1) correct splice sites. One array task per chunks_<set>.tsv row.
#   sbatch --array=1 04_RunIsoQuant.slurm pilot              (1 chunk)
#   sbatch --array=1-12 04_RunIsoQuant.slurm cohort          (after the pilot is reviewed)
# Restartable: an unfinished chunk is continued with --resume (finished stages are skipped);
# resubmit the same task if it hits the time limit. A finished chunk (.done) is skipped.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${1:?usage: sbatch --array=... 04_RunIsoQuant.slurm <pilot|cohort>}
activate_env "${ENV_IQ}"
CHUNK=${SLURM_ARRAY_TASK_ID:-1}
CPUS=${SLURM_CPUS_PER_TASK:-32}
IQ_BIN=$(command -v isoquant || command -v isoquant.py)
YAML=${IQ_SAMPLES_DIR}/${SET}.isoquant.yaml
SAMPLES=${IQ_SAMPLES_DIR}/samples_${SET}.tsv
CHUNKS=${IQ_SAMPLES_DIR}/chunks_${SET}.tsv
OUT=${IQ_RUN_DIR}/${SET}/chunk_${CHUNK}
for f in "${YAML}" "${SAMPLES}" "${CHUNKS}" "${REF_FASTA}" "${GENEDB}.done"; do
  [[ -e $f ]] || { echo "Missing $f (run 01 / 02)" >&2; exit 1; }
done
if [[ -e ${OUT}/.done ]]; then log "${SET} chunk ${CHUNK} already finished"; exit 0; fi
missing=$(awk -F'\t' 'NR>1{print $NF}' "${SAMPLES}" | while read -r b; do [[ -e ${b}.done ]] || echo "$b"; done | wc -l)
[[ ${missing} -eq 0 ]] || { echo "${missing} donor BAM(s) not aligned yet (03)" >&2; exit 1; }
N_CHUNKS=$(($(wc -l < "${CHUNKS}") - 1))
CHROMS=$(awk -F'\t' -v i="${CHUNK}" 'NR>1 && $1==i{print $3}' "${CHUNKS}")
[[ -n ${CHROMS} ]] || { echo "No chunk ${CHUNK} in ${CHUNKS}" >&2; exit 1; }
CHR_OPT=()
if [[ ${N_CHUNKS} -gt 1 ]]; then read -r -a CHR_OPT <<< "--process_only_chr ${CHROMS}"; fi
mkdir -p "$(dirname "${OUT}")"

if [[ -d ${OUT} && -n $(ls -A "${OUT}" 2>/dev/null) ]]; then
  log "Resuming ${SET} chunk ${CHUNK}"
  CMD=("${IQ_BIN}" --resume -o "${OUT}" -t "${CPUS}")
else
  log "${SET} chunk ${CHUNK}/${N_CHUNKS}: $(($(wc -l < "${SAMPLES}") - 1)) donors; chromosomes: ${CHROMS:0:200}"
  # shellcheck disable=SC2086
  CMD=("${IQ_BIN}" --yaml "${YAML}" --reference "${REF_FASTA}" --genedb "${GENEDB}" \
       ${IQ_ARGS} "${CHR_OPT[@]}" -t "${CPUS}" -o "${OUT}")
fi
printf '%q ' "${CMD[@]}" > "${OUT}.command.txt" 2>/dev/null || true
python "${CURATION_SCRIPTS}/run_timed.py" "${OUT}.run_stats.json" -- "${CMD[@]}"

GTF=${OUT}/${SET}/${SET}.transcript_models.gtf
[[ -s ${GTF} ]] || { echo "IsoQuant wrote no ${GTF}" >&2; exit 1; }
"${IQ_BIN}" --version > "${OUT}/isoquant_version.txt" 2>&1 || true
touch "${OUT}/.done"
log "Done: $(grep -c $'\ttranscript\t' "${GTF}") transcript models in ${GTF}"
