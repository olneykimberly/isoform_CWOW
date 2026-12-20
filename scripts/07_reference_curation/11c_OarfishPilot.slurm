#!/usr/bin/env bash
#SBATCH --job-name=cwow07_oarfish
#SBATCH --output=logs/11c_oarfish_%A_%a.out
#SBATCH --error=logs/11c_oarfish_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=48:00:00
# Step 11c: one Oarfish quantification per row of tasks.tsv (array task = task_id).
#   Test one task first:   sbatch --array=1 11c_OarfishPilot.slurm
#   Then the rest:         sbatch --array=2-$(($(wc -l < ${PILOT_DIR}/tasks.tsv)-1)) 11c_OarfishPilot.slurm
# Each donor is quantified on its sex-matched index (XX female, XY male) for every candidate,
# plus one sex-check task on PILOT_SEXCHECK_REFERENCE (see 11a).
# Identical Oarfish version/parameters for every task (OARFISH_ARGS in config.sh). Input
# reads are concatenated into node scratch; input read count, wall time and peak memory are
# recorded in <outprefix>.task_stats.json. Finished tasks (.done) are skipped.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
activate_env "${ENV_OARFISH}"
TID=${SLURM_ARRAY_TASK_ID:?run as an array job}
ROW=$(awk -F'\t' -v i="${TID}" 'NR>1 && $1==i' "${PILOT_DIR}/tasks.tsv")
[[ -n ${ROW} ]] || { echo "No task ${TID}" >&2; exit 1; }
IFS=$'\t' read -r _ SAMPLE SEX REF ISET DESIGN READS INDEX OUTPREFIX <<< "${ROW}"
if [[ -e ${OUTPREFIX}.done ]]; then log "Task ${TID} done: ${OUTPREFIX}"; exit 0; fi
[[ -e ${INDEX}.done ]] || { echo "Index ${REF} ${ISET} not built (11b)" >&2; exit 1; }
mkdir -p "$(dirname "${OUTPREFIX}")"

SCR=${TMPDIR:-/scratch/${USER}}/cwow07_oarfish_${SLURM_JOB_ID}_${TID}
mkdir -p "${SCR}"
trap 'rm -rf "${SCR}"' EXIT
IFS=',' read -r -a FILES <<< "${READS}"
case "${FILES[0]}" in
  *.bam) IN=${SCR}/${SAMPLE}.reads.bam
         if [[ ${#FILES[@]} -gt 1 ]]; then samtools cat -o "${IN}" "${FILES[@]}"; else ln -s "${FILES[0]}" "${IN}"; fi
         N_READS=$(samtools view -c -@ 4 "${IN}") ;;
  *)     IN=${SCR}/${SAMPLE}.reads.fastq.gz
         cat "${FILES[@]}" > "${IN}"
         N_READS=$(($(zcat -f "${IN}" | wc -l) / 4)) ;;
esac
log "Task ${TID}: ${SAMPLE} (${SEX}) | ${REF} ${ISET} | ${DESIGN} | ${N_READS} reads"
# shellcheck disable=SC2086
python "${SCRIPT_DIR}/run_timed.py" "${OUTPREFIX}.run_stats.json" -- \
  oarfish --reads "${IN}" --index "${INDEX}" ${OARFISH_ARGS} \
  --threads "${SLURM_CPUS_PER_TASK:-16}" --output "${OUTPREFIX}"
python - "${OUTPREFIX}" "${N_READS}" "${SAMPLE}" "${SEX}" "${REF}" "${ISET}" "${DESIGN}" "$(oarfish --version)" <<'EOF'
import json, sys
pre, n, s, sex, ref, iset, design, ver = sys.argv[1:]
st = json.load(open(pre + ".run_stats.json"))
st.update(sample_id=s, sex=sex, reference=ref, index_set=iset, design=design, input_reads=int(n),
          oarfish_version=ver,
          slurm_job=__import__("os").environ.get("SLURM_JOB_ID"))
# Oarfish's own read accounting (to confirm every input read was processed)
try:
    mi = json.load(open(pre + ".meta_info.json"))
    st["oarfish_meta_info"] = {k: v for k, v in mi.items() if isinstance(v, (int, float, str)) or k.endswith("stats")}
except (OSError, ValueError) as e:
    st["oarfish_meta_info"] = f"unreadable: {e}"
json.dump(st, open(pre + ".task_stats.json", "w"), indent=2)
EOF
[[ -s ${OUTPREFIX}.quant ]] || { echo "No quant written" >&2; exit 1; }
touch "${OUTPREFIX}.done"
cat "${OUTPREFIX}.task_stats.json"
