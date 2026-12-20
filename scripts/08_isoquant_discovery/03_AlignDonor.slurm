#!/usr/bin/env bash
#SBATCH --job-name=cwow08_aln
#SBATCH --output=logs/03_aln_%A_%a.out
#SBATCH --error=logs/03_aln_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=12:00:00
# Step 03: align one donor's FLNC reads to its sex-matched genome (female -> XX, male -> XY chrY-PAR-masked),
# exactly as IsoQuant would (minimap2 -ax splice:hq -uf -Y --MD --junc-bed GENCODE, k15 w5),
# then sort and index. One array task per row of samples_<set>.tsv.
#   sbatch --array=1-12  03_AlignDonor.slurm pilot
#   sbatch --array=1-276%40 03_AlignDonor.slurm cohort     (after the pilot is reviewed)
# Check: primary + unmapped records must equal the number of input reads. A finished donor
# (.done) is skipped, so a pilot donor is not realigned for the cohort if the BAM is shared.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${1:?usage: sbatch --array=... 03_AlignDonor.slurm <pilot|cohort>}
activate_env "${ENV_IQ}"
TID=${SLURM_ARRAY_TASK_ID:?run as an array}
CPUS=${SLURM_CPUS_PER_TASK:-16}
ROW=$(awk -F'\t' -v i="${TID}" 'NR>1 && $1==i' "${IQ_SAMPLES_DIR}/samples_${SET}.tsv")
[[ -n ${ROW} ]] || { echo "No row ${TID} in samples_${SET}.tsv" >&2; exit 1; }
IFS=$'\t' read -r _ SAMPLE SEX GENOME FASTA MMI READS _ BAM <<< "${ROW}"
if [[ -e ${BAM}.done ]]; then log "${SAMPLE} already aligned: ${BAM}"; exit 0; fi
[[ -e ${MMI}.done ]] || { echo "Index not built (02): ${MMI}" >&2; exit 1; }
[[ -s ${JUNC_BED} ]] || { echo "Junction BED missing (01): ${JUNC_BED}" >&2; exit 1; }
mkdir -p "$(dirname "${BAM}")"
SCR=${TMPDIR:-/scratch/${USER}}/cwow08_aln_${SLURM_JOB_ID}_${TID}
mkdir -p "${SCR}"; trap 'rm -rf "${SCR}"' EXIT
IFS=',' read -r -a FILES <<< "${READS}"
N_IN=0
for f in "${FILES[@]}"; do N_IN=$((N_IN + $(samtools view -c -@ 4 "$f"))); done
log "${SAMPLE} (${SEX}, ${GENOME}): ${#FILES[@]} BAM(s), ${N_IN} reads"

# shellcheck disable=SC2086
python "${CURATION_SCRIPTS}/run_timed.py" "${BAM}.align_stats.json" -- bash -c "
  set -euo pipefail
  for f in ${FILES[*]}; do samtools fastq -@ 2 \"\$f\"; done \
  | minimap2 -t ${CPUS} ${MM2_MAP_ARGS} --junc-bed '${JUNC_BED}' \
      -R '@RG\tID:${SAMPLE}\tSM:${SAMPLE}' '${MMI}' - \
  | samtools sort -@ 4 -m 2G -T '${SCR}/sort' -o '${SCR}/out.bam' -"
samtools index -@ 4 "${SCR}/out.bam"
samtools flagstat -@ 4 -O tsv "${SCR}/out.bam" > "${SCR}/out.flagstat.tsv"
N_PRIM=$(samtools view -c -@ 4 -F 0x904 "${SCR}/out.bam")
N_UNM=$(samtools view -c -@ 4 -f 0x4 "${SCR}/out.bam")
if [[ $((N_PRIM + N_UNM)) -ne ${N_IN} ]]; then
  echo "Read count mismatch: input ${N_IN}, primary ${N_PRIM} + unmapped ${N_UNM}" >&2; exit 1
fi
mv "${SCR}/out.bam" "${BAM}"; mv "${SCR}/out.bam.bai" "${BAM}.bai"; mv "${SCR}/out.flagstat.tsv" "${BAM}.flagstat.tsv"
python - "${BAM}" "${SAMPLE}" "${SEX}" "${GENOME}" "${FASTA}" "${N_IN}" "${N_PRIM}" "${N_UNM}" "$(minimap2 --version)" <<'PY'
import json, sys
bam, s, sex, g, fa, n, p, u, mm = sys.argv[1:]
st = json.load(open(bam + ".align_stats.json"))
st.update(sample_id=s, sex=sex, genome=g, genome_fasta=fa, input_reads=int(n), primary_mapped=int(p),
          unmapped=int(u), mapping_rate=round(int(p) / int(n), 4), minimap2=mm)
json.dump(st, open(bam + ".align_stats.json", "w"), indent=2)
PY
touch "${BAM}.done"
log "${SAMPLE}: ${N_PRIM} of ${N_IN} reads mapped"
