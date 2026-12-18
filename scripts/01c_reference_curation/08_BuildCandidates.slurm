#!/usr/bin/env bash
#SBATCH --job-name=cwow01c_build
#SBATCH --output=logs/08_build_%j.out
#SBATCH --error=logs/08_build_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=6:00:00
# Step 08: permissive / moderate / stringent candidate references (CANDIDATES in config.sh),
# each with a female (XX) and male (XY, + chrY GENCODE supplement) Oarfish FASTA.
# Needs 00b (chrY supplement) and 07/09.
# For candidates stricter than SQ3_SCENARIO, refuses to reuse its structural decisions unless
# the 09 composition check found them reusable (set FORCE_REUSE=1 to override knowingly).
# Finished candidates (.done) are skipped.
# Submit from scripts/01c_reference_curation:  sbatch 08_BuildCandidates.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
activate_env "${ENV_PY}"
A=${SQ3_SCENARIO}; B=${SQ3_CHECK_SCENARIO}
CHECK=${FILTER_DIR}/composition_check_${B}_vs_${A}/composition_check.json
# The check is needed only when a candidate uses a stricter scenario than the SQANTI3 run.
NEED_CHECK=0
for c in ${CANDIDATES}; do [[ ${c#*:} == "${A}" ]] || NEED_CHECK=1; done
if [[ ${NEED_CHECK} == 1 && ${FORCE_REUSE:-0} != 1 ]]; then
  [[ -s ${CHECK} ]] || { echo "Missing ${CHECK}: run the ${B} SQANTI3 check and 07_StructuralFilter.slurm" >&2; exit 1; }
  python -c "import json,sys; v=json.load(open('${CHECK}')); print(v); sys.exit(0 if v['reuse_justified'] else 1)" \
    || { echo "Composition check does not justify reuse; inspect ${CHECK}" >&2; exit 1; }
fi
CARGS=()
for c in ${CANDIDATES}; do CARGS+=(--candidate "$c"); done
python 08_BuildCandidates.py --merged-gtf "${MERGED_GTF}" --par-map "${PAR_DIR}/par_transcript_map.tsv" \
  --audit "${EVAL_DIR}/${PREFIX}.par_adjusted_audit.tsv.gz" \
  --counts "${EVAL_DIR}/${PREFIX}.par_adjusted.${A}.counts.tsv.gz" \
  --decisions "${FILTER_DIR}/${A}.structural_decisions.tsv.gz" \
  --classification "${SQ3_DIR}/${A}/${PREFIX}.${A}_classification.txt" \
  --genome "${REF_FASTA}" --gffread "$(command -v gffread)" "${CARGS[@]}" \
  --gencode-gtf "${GENCODE_GTF}" --y-supplement-gtf "${Y_SUPP_GTF}" --y-supplement-fa "${Y_SUPP_FA}" --y-supplement-genes "${Y_SUPP_GENES}" \
  --max-n-fraction "${MAX_N_FRACTION}" --prefix "${PREFIX}" --outdir "${CAND_DIR}"
for c in ${CANDIDATES}; do n=${c%%:*}; cat "${CAND_DIR}/${n}/${PREFIX}.${n}.summary.json" | head -20; done
