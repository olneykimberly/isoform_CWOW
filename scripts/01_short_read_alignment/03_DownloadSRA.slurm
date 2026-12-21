#!/usr/bin/env bash
#SBATCH --job-name=cwow01_dl
#SBATCH --output=logs/03_download_%A_%a.out
#SBATCH --error=logs/03_download_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=4:00:00
# Step 03: one donor's raw paired FASTQ from SRA PRJNA1023207, via NCBI's copy on AWS
# (SRA_URL/<run>/<run>, the SRA Normalized format with full base qualities; about 40 MB/s, where
# ENA's HTTPS FASTQ server gave < 1 MB/s and dropped connections). The .sra file is validated
# (vdb-validate), converted with fasterq-dump --split-files, and must hold exactly the read pairs
# that ENA/SRA report for the run (sra_read_pairs); then each FASTQ is gzipped (pigz) to raw_1/raw_2.
# Checked 2026-12-21 on SRR26254227: same read count, sequences and qualities as ENA's FASTQ.
# Needs internet on the node, and sra-tools + pigz: on PATH (Snakemake), or conda env ENV_SRA (config.sh).
# Rows come from samples_${SET}.tsv (01); SET=males (185 donors, default) or SET=all (276).
#   sbatch --array=1%1 03_DownloadSRA.slurm                   test one donor first
#   sbatch --array=2-185%10 03_DownloadSRA.slurm              the other males, 10 at a time
#   SET=all sbatch --array=1-276%10 03_DownloadSRA.slurm      every donor
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${SET:-males}
TID=${SLURM_ARRAY_TASK_ID:?set SLURM_ARRAY_TASK_ID}
CPUS=${SLURM_CPUS_PER_TASK:-8}
ROW=$(awk -F'\t' -v i="${TID}" 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR>1 && $1==i{print $h["npid"],$h["run"],$h["sra_read_pairs"],$h["raw_1"],$h["raw_2"]}' "${RA_SAMPLES}/samples_${SET}.tsv")
[[ -n ${ROW} ]] || { echo "No row ${TID}" >&2; exit 1; }
read -r NPID RUN PAIRS R1 R2 <<< "${ROW}"
DONE=${R1%_1.fastq.gz}.done
if [[ -e ${DONE} ]]; then log "${NPID} ${RUN} already downloaded"; exit 0; fi
command -v fasterq-dump >/dev/null || activate_env "${ENV_SRA}"   # the workflow provides it already
for t in curl vdb-validate fasterq-dump pigz; do command -v "$t" >/dev/null || { echo "$t not on PATH" >&2; exit 1; }; done
mkdir -p "$(dirname "${R1}")"
SCR=${TMPDIR:-/scratch/${USER}}/cwow01_dl_${RUN}_$$
mkdir -p "${SCR}"; trap 'rm -rf "${SCR}"' EXIT
log "${NPID} ${RUN} on $(hostname): ${SRA_URL}/${RUN}/${RUN}"

# ---- download (resumable; retries with a growing wait)
ok=0
for attempt in $(seq 1 20); do
  if curl -sS -L --fail -C - -o "${SCR}/${RUN}.sra" "${SRA_URL}/${RUN}/${RUN}"; then ok=1; break; fi
  wait_s=$(( attempt < 10 ? attempt * 30 : 300 )); log "retry ${attempt} in ${wait_s} s"; sleep "${wait_s}"
done
[[ ${ok} == 1 ]] || { echo "Download of ${RUN} failed after 20 attempts" >&2; exit 1; }
log "${RUN}.sra: $(du -h "${SCR}/${RUN}.sra" | cut -f1)"
vdb-validate "${SCR}/${RUN}.sra" 2> "${SCR}/validate.log" \
  || { cat "${SCR}/validate.log" >&2; echo "${RUN}.sra failed vdb-validate" >&2; exit 1; }
grep -q "is consistent" "${SCR}/validate.log" || { cat "${SCR}/validate.log" >&2; exit 1; }

# ---- FASTQ: every spot is a pair; counts must match the SRA record
fasterq-dump --split-files -e "${CPUS}" -t "${SCR}/tmp" -O "${SCR}" "${SCR}/${RUN}.sra" > "${SCR}/fqd.log" 2>&1
cat "${SCR}/fqd.log"
SPOTS=$(awk -F: '/spots read/{gsub(/[ ,]/,"",$2); print $2}' "${SCR}/fqd.log")
WRITTEN=$(awk -F: '/reads written/{gsub(/[ ,]/,"",$2); print $2}' "${SCR}/fqd.log")
[[ ${SPOTS} -eq ${PAIRS} && ${WRITTEN} -eq $((2 * PAIRS)) ]] \
  || { echo "${RUN}: ${SPOTS} spots / ${WRITTEN} reads, expected ${PAIRS} pairs" >&2; exit 1; }
[[ -s ${SCR}/${RUN}_1.fastq && -s ${SCR}/${RUN}_2.fastq && ! -e ${SCR}/${RUN}.fastq ]] \
  || { echo "${RUN}: expected exactly two mate files" >&2; exit 1; }
rm -f "${SCR}/${RUN}.sra"
for m in 1 2; do
  out=$([[ $m == 1 ]] && echo "${R1}" || echo "${R2}")
  pigz -p "${CPUS}" -c "${SCR}/${RUN}_${m}.fastq" > "${out}.part"
  mv "${out}.part" "${out}"
done
touch "${DONE}"
log "${NPID}: ${PAIRS} pairs from SRA, validated -> $(dirname "${R1}")"
