#!/usr/bin/env bash
#SBATCH --job-name=cwow01_dl
#SBATCH --output=logs/03_download_%A_%a.out
#SBATCH --error=logs/03_download_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=12:00:00
# Step 03: download one donor's raw paired FASTQ from ENA (mirror of SRA PRJNA1023207) and
# verify both MD5 checksums against the ENA report. Resumes partial downloads.
# Rows come from samples_${SET}.tsv (01); SET=males (185 donors, default) or SET=all (276).
#   sbatch --array=1%1 03_DownloadENA.slurm                   test one donor first (needs internet on the node)
#   sbatch --array=2-185%10 03_DownloadENA.slurm              the other males, 10 at a time
#   SET=all sbatch --array=1-276%10 03_DownloadENA.slurm      every donor
# If compute nodes have no internet, run on the login node / a transfer node instead:
#   for i in $(seq 1 185); do SLURM_ARRAY_TASK_ID=$i bash 03_DownloadENA.slurm; done
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${SET:-males}
TID=${SLURM_ARRAY_TASK_ID:?set SLURM_ARRAY_TASK_ID}
ROW=$(awk -F'\t' -v i="${TID}" 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR>1 && $1==i{print $h["npid"],$h["run"],$h["url_1"],$h["url_2"],$h["md5_1"],$h["md5_2"],$h["raw_1"],$h["raw_2"]}' "${RA_SAMPLES}/samples_${SET}.tsv")
[[ -n ${ROW} ]] || { echo "No row ${TID}" >&2; exit 1; }
read -r NPID RUN U1 U2 M1 M2 R1 R2 <<< "${ROW}"
if [[ -e ${R1%_1.fastq.gz}.done ]]; then log "${NPID} ${RUN} already downloaded"; exit 0; fi
mkdir -p "$(dirname "${R1}")"
# ENA refuses connections at times (many parallel downloads): retry with a growing wait
# (1, 2, ... 10 min; 30 attempts, about 4 h in all) and resume from the .part file each time.
for pair in "${U1}|${R1}|${M1}" "${U2}|${R2}|${M2}"; do
  IFS='|' read -r U F M <<< "${pair}"
  log "${NPID} ${RUN}: $(basename "${F}") on $(hostname)"
  ok=0
  for attempt in $(seq 1 30); do
    if curl -sS -L -C - -o "${F}.part" "${U}"; then ok=1; break; fi
    wait_s=$(( attempt < 10 ? attempt * 60 : 600 )); log "retry ${attempt} in ${wait_s} s"; sleep "${wait_s}"
  done
  [[ ${ok} == 1 ]] || { echo "Download of ${U} failed after 30 attempts" >&2; exit 1; }
  got=$(md5sum "${F}.part" | cut -d' ' -f1)
  if [[ ${got} != "${M}" ]]; then rm -f "${F}.part"; echo "MD5 mismatch for ${F}: ${got} vs ${M}" >&2; exit 1; fi
  mv "${F}.part" "${F}"
done
touch "${R1%_1.fastq.gz}.done"
log "${NPID}: downloaded and MD5-verified"
