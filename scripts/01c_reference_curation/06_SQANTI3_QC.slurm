#!/usr/bin/env bash
#SBATCH --job-name=cwow01c_sq3
#SBATCH --output=logs/06_sqanti3_%x_%j.out
#SBATCH --error=logs/06_sqanti3_%x_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=48:00:00
# Step 06: cohort-level SQANTI3 6.0.1 QC of a PAR-resolved transcript set (no rescue).
#   sbatch --job-name=sq3_smoke  --cpus-per-task=8 --mem=48G --time=8:00:00 06_SQANTI3_QC.slurm smoke
#   sbatch 06_SQANTI3_QC.slurm fl3_s3                      # main run (resources set after smoke)
#   sbatch --cpus-per-task=8 --mem=64G --time=24:00:00 06_SQANTI3_QC.slurm fl10_s10   # composition check
# Inputs: unmasked GENCODE primary assembly (REF_FASTA; PARs are resolved at the transcript level, 02), GENCODE v38, refTSS v3.1 (CAGE), polyA motif list,
# PolyASite 2.0 atlas, cohort-summed STAR junctions (00b). --fl_count is NOT passed (bug in
# the public 6.0.1 tag; cohort FL is joined in 07). ORF prediction and isoAnnotLite are off.
# Restartable: a finished label (.done) is skipped; an unfinished output folder is moved aside.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
LABEL=${1:?usage: sbatch 06_SQANTI3_QC.slurm <smoke|fl3_s3|fl10_s10>}
CPUS=${SLURM_CPUS_PER_TASK:-8}
IN=${SQ3_DIR}/inputs
OUT=${SQ3_DIR}/${LABEL}
mkdir -p "${IN}" "${LOG_DIR}"

for f in "${REF_FASTA}" "${GENCODE_GTF}" "${REFTSS_BED}" "${POLYA_MOTIFS}" "${POLYASITE_BED}" "${COMBINED_SJ}"; do
  [[ -s $f ]] || { echo "Missing $f: run 00b_PrepareReferences.slurm" >&2; exit 1; }
done
[[ -f ${EVAL_DIR}/.done ]] || { echo "Run 03_ScenarioEvaluation.slurm first" >&2; exit 1; }
if [[ -f ${OUT}/.done ]]; then log "${LABEL} already complete: ${OUT}"; exit 0; fi

# Inputs (one GTF pass writes all three; skipped if present; locked so that
# concurrently submitted labels do not build them twice)
(
  flock 9
  if [[ ! -s ${IN}/${LABEL}.gtf ]]; then
    activate_env "${ENV_PY}"
    python 05_PrepareSQANTI3Input.py --merged-gtf "${MERGED_GTF}" --par-map "${PAR_DIR}/par_transcript_map.tsv" \
      --audit "${EVAL_DIR}/${PREFIX}.par_adjusted_audit.tsv.gz" \
      --set "${SQ3_SCENARIO}:${SQ3_SCENARIO}" --set "${SQ3_CHECK_SCENARIO}:${SQ3_CHECK_SCENARIO}" \
      --smoke "smoke:${SQ3_SCENARIO}:${SQ3_SMOKE_N}" --outdir "${IN}"
  fi
) 9> "${IN}/.prepare.lock"
[[ -s ${IN}/${LABEL}.gtf ]] || { echo "No input GTF for label ${LABEL}" >&2; exit 1; }

if [[ -d ${OUT} ]]; then
  mv "${OUT}" "${OUT}.incomplete_$(date +%Y%m%d_%H%M%S)"
  log "Moved an unfinished ${LABEL} run aside"
fi
mkdir -p "${OUT}"
activate_env "${ENV_SQ3}"
python "${SQ3_SRC}/sqanti3_qc.py" --version > "${OUT}/sqanti3_version.txt" 2>&1
log "SQANTI3 QC ${LABEL}: $(grep -c . "${IN}/${LABEL}.transcript_ids.txt") transcripts, ${CPUS} CPUs"
python "${SCRIPT_DIR}/run_timed.py" "${OUT}/run_stats.json" -- \
  python "${SQ3_SRC}/sqanti3_qc.py" \
    --isoforms "${IN}/${LABEL}.gtf" \
    --refGTF "${GENCODE_GTF}" \
    --refFasta "${REF_FASTA}" \
    --CAGE_peak "${REFTSS_BED}" \
    --polyA_motif_list "${POLYA_MOTIFS}" \
    --polyA_peak "${POLYASITE_BED}" \
    --coverage "${COMBINED_SJ}" \
    --sites ATAC,GCAG,GTAG --window 20 \
    --cpus "${CPUS}" --chunks "${CPUS}" \
    --report skip \
    -o "${PREFIX}.${LABEL}" -d "${OUT}"

CLS=${OUT}/${PREFIX}.${LABEL}_classification.txt
[[ -s ${CLS} ]] || { echo "SQANTI3 produced no classification" >&2; exit 1; }
n_in=$(grep -c . "${IN}/${LABEL}.transcript_ids.txt")
n_out=$(($(wc -l < "${CLS}") - 1))
log "Classification rows: ${n_out} (input ${n_in})"
[[ ${n_in} -eq ${n_out} ]] || log "WARNING: ${n_in} input vs ${n_out} classified transcripts; 07 reports the difference"
cat "${OUT}/run_stats.json"
touch "${OUT}/.done"
