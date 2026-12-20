#!/usr/bin/env bash
#SBATCH --job-name=cwow08_sq3
#SBATCH --output=logs/06_novelqc_%x_%j.out
#SBATCH --error=logs/06_novelqc_%x_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00
# Step 06: judge IsoQuant's NOVEL models with exactly the evidence and rules used for the CWOW
# catalog in 07, so the two arms are comparable:
#   SQANTI3 6.0.1 (unmasked primary assembly, GENCODE v38, refTSS CAGE, polyA motifs,
#   PolyASite 2.0, cohort-summed short-read STAR junctions of all 276 donors), then 07's
#   07_StructuralFilter.py with structural_filter_rules.json (v1.1). Read support for the
#   long-read reproducibility check comes from IsoQuant's per-donor counts (05 audit).
#   sbatch 06_NovelQC.slurm pilot
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${1:?usage: sbatch 06_NovelQC.slurm <pilot|cohort>}
CPUS=${SLURM_CPUS_PER_TASK:-16}
COMB=${IQ_COMB_DIR}/${SET}
IN=${COMB}/isoquant.${SET}.novel.gtf
IDS=${COMB}/isoquant.${SET}.novel.transcript_ids.txt
OUT=${IQ_QC_DIR}/${SET}
SQ=${OUT}/sqanti3
LABEL=isoquant_${SET}
[[ -e ${COMB}/.done ]] || { echo "Run 05 first" >&2; exit 1; }
for f in "${REF_FASTA}" "${GENCODE_GTF}" "${REFTSS_BED}" "${POLYA_MOTIFS}" "${POLYASITE_BED}" "${COMBINED_SJ}" "${SJ_SUPPORT}"; do
  [[ -s $f ]] || { echo "Missing $f (07 00b)" >&2; exit 1; }
done
if [[ -e ${OUT}/.done ]]; then log "${SET} novel QC finished"; exit 0; fi
mkdir -p "${OUT}"

if [[ ! -e ${SQ}/.done ]]; then
  [[ -d ${SQ} ]] && mv "${SQ}" "${SQ}.incomplete_$(date +%Y%m%d_%H%M%S)"
  mkdir -p "${SQ}"
  activate_env "${ENV_SQ3}"
  log "SQANTI3 on $(grep -c . "${IDS}") novel IsoQuant models"
  python "${CURATION_SCRIPTS}/run_timed.py" "${SQ}/run_stats.json" -- \
    python "${SQ3_SRC}/sqanti3_qc.py" --isoforms "${IN}" --refGTF "${GENCODE_GTF}" --refFasta "${REF_FASTA}" \
      --CAGE_peak "${REFTSS_BED}" --polyA_motif_list "${POLYA_MOTIFS}" --polyA_peak "${POLYASITE_BED}" \
      --coverage "${COMBINED_SJ}" --sites ATAC,GCAG,GTAG --window 20 \
      --cpus "${CPUS}" --chunks "${CPUS}" --report skip -o "${LABEL}" -d "${SQ}"
  [[ -s ${SQ}/${LABEL}_classification.txt ]] || { echo "SQANTI3 produced no classification" >&2; exit 1; }
  touch "${SQ}/.done"
fi

activate_env "${ENV_PY}"
python "${CURATION_SCRIPTS}/07_StructuralFilter.py" \
  --classification "${SQ}/${LABEL}_classification.txt" --junctions "${SQ}/${LABEL}_junctions.txt" \
  --sj-support "${SJ_SUPPORT}" --audit "${COMB}/isoquant.${SET}.audit.tsv.gz" --input-ids "${IDS}" \
  --gtf "${IN}" --rules "${FILTER_RULES}" --label "${LABEL}" --outdir "${OUT}/structural_filter"
touch "${OUT}/.done"
