#!/usr/bin/env bash
#SBATCH --job-name=cwow01_align
#SBATCH --output=logs/04_align_%A_%a.out
#SBATCH --error=logs/04_align_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
# Step 04: one donor: bbduk trim -> STAR two-pass to the sex-matched index -> Picard sort, mark
# duplicates, read group -> index. Males: STAR_INDEX_XY (only chrY PAR1/PAR2 masked);
# females: STAR_INDEX_XX (all of chrY masked). Commands and versions are those of the original run
# (bulkRNA/scripts/snakemake/trim.Snakefile, SCC.star.Snakefile; LBD.yml), with one change:
# --outSAMunmapped Within, so the BAM keeps every read and is a complete record this time.
#   sbatch --array=1 04_TrimAlign.slurm                     test one donor first
#   sbatch --array=2-185%20 04_TrimAlign.slurm              the other males (SET=males, default)
#   SET=all sbatch --array=1-276%20 04_TrimAlign.slurm      every donor
# Checks (the task fails otherwise):
#   - STAR input read pairs == bbduk output pairs; final BAM primary records == 2 x pairs
# Also records uniquely mapped reads per chrX/chrY region (PARs, distal chrY).
# SJ.out.tab goes to STAR_SJ_DIR (sj_file column), next to every other donor's.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
SET=${SET:-males}
activate_env "${ENV_RA}"
TID=${SLURM_ARRAY_TASK_ID:?run as an array}
CPUS=${SLURM_CPUS_PER_TASK:-16}
TSV=${RA_SAMPLES}/samples_${SET}.tsv
get() { awk -F'\t' -v i="${TID}" -v c="$1" 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR>1 && $1==i{print $h[c]}' "${TSV}"; }
NPID=$(get npid); SAMPLE=$(get sample_id); RUN=$(get run)
R1=$(get raw_1); R2=$(get raw_2); T1=$(get trim_1); T2=$(get trim_2)
PREFIX=$(get prefix); FINAL=$(get final_bam); SJ=$(get sj_file)
[[ -n ${NPID} ]] || { echo "No row ${TID} in ${TSV}" >&2; exit 1; }
if [[ -e ${FINAL}.done ]]; then log "${NPID} already aligned: ${FINAL}"; exit 0; fi
case $(get sex) in
  Male|male)     STAR_INDEX=${STAR_INDEX_XY} ;;
  Female|female) STAR_INDEX=${STAR_INDEX_XX} ;;
  *) echo "Unknown sex for ${NPID}" >&2; exit 1 ;;
esac
[[ -s ${STAR_INDEX}/SAindex ]] || { echo "STAR index ${STAR_INDEX} not built (02)" >&2; exit 1; }
mkdir -p "${TRIM_FQ_DIR}" "${NEW_STAR_DIR}" "$(dirname "${SJ}")"
SCR=${TMPDIR:-/scratch/${USER}}/cwow01_${SLURM_JOB_ID}_${TID}
mkdir -p "${SCR}"; trap 'rm -rf "${SCR}"' EXIT
B=$(basename "${PREFIX}")          # <NPID>_STAR_<genome tag>
TAG=${B##*_STAR_}                  # XY (males) or XX (females)

# ---- trim (skipped if the trimmed pair already exists and is complete)
if [[ ! -e ${T1%_R1.fastq.gz}.done ]]; then
  [[ -e ${R1%_1.fastq.gz}.done ]] || { echo "${RUN} not downloaded (03)" >&2; exit 1; }
  log "${NPID}: bbduk"
  bbduk.sh -Xmx8g threads="${CPUS}" in1="${R1}" in2="${R2}" out1="${SCR}/t1.fq.gz" out2="${SCR}/t2.fq.gz" \
    ref="${ADAPTERS}" ${BBDUK_ARGS} 2> "${SCR}/bbduk.log"
  mv "${SCR}/t1.fq.gz" "${T1}"; mv "${SCR}/t2.fq.gz" "${T2}"; cp "${SCR}/bbduk.log" "${T1%_R1.fastq.gz}.bbduk.log"
  touch "${T1%_R1.fastq.gz}.done"
fi
TRIM_PAIRS=$(($(zcat "${T1}" | wc -l) / 4))
log "${NPID}: ${TRIM_PAIRS} trimmed pairs"

# ---- STAR (the original command plus --outSAMunmapped Within)
log "${NPID}: STAR $(STAR --version), index ${STAR_INDEX}"
# shellcheck disable=SC2086
python "${CURATION_SCRIPTS}/run_timed.py" "${SCR}/star_stats.json" -- \
  STAR --runThreadN "${CPUS}" --genomeDir "${STAR_INDEX}/" --sjdbGTFfile "${GENCODE_GTF}" \
    ${STAR_ALIGN_ARGS} --readFilesCommand zcat --readFilesIn "${T1}" "${T2}" \
    --outFileNamePrefix "${SCR}/${B}.bam" --outTmpDir "${SCR}/star_tmp"
STAR_PAIRS=$(awk -F'|' '/Number of input reads/{gsub(/[ \t]/,"",$2); print $2}' "${SCR}/${B}.bamLog.final.out")
[[ ${STAR_PAIRS} -eq ${TRIM_PAIRS} ]] || { echo "STAR read ${STAR_PAIRS} pairs, trimmed ${TRIM_PAIRS}" >&2; exit 1; }

# ---- Picard sort, mark duplicates, read group (original commands), index
PIC="picard -Xmx14g"
${PIC} SortSam I="${SCR}/${B}.bamAligned.out.bam" O="${SCR}/sort.bam" SORT_ORDER=coordinate TMP_DIR="${SCR}" 2> "${SCR}/picard_sort.log"
${PIC} MarkDuplicates I="${SCR}/sort.bam" O="${SCR}/mkdup.bam" M="${SCR}/mkdup_metrics.txt" \
  VALIDATION_STRINGENCY=LENIENT TMP_DIR="${SCR}" 2> "${SCR}/picard_mkdup.log"
rm -f "${SCR}/sort.bam"
${PIC} AddOrReplaceReadGroups I="${SCR}/mkdup.bam" O="${SCR}/final.bam" \
  RGID="$(get rg_id)" RGPU="$(get rg_pu)" RGSM="$(get rg_sm)" RGPL="$(get rg_pl)" RGLB="$(get rg_lb)" \
  VALIDATION_STRINGENCY=LENIENT TMP_DIR="${SCR}" 2> "${SCR}/picard_rg.log"
rm -f "${SCR}/mkdup.bam"
samtools index -@ "${CPUS}" "${SCR}/final.bam"
PRIMARY=$(samtools view -c -@ "${CPUS}" -F 0x900 "${SCR}/final.bam")
[[ ${PRIMARY} -eq $((2 * TRIM_PAIRS)) ]] || { echo "Final BAM has ${PRIMARY} primary records, expected $((2 * TRIM_PAIRS))" >&2; exit 1; }

# ---- region counts (primary, mapped, MAPQ 255 = unique in STAR)
declare -A REG=([chrY_distal]="${CHRY_DISTAL}" [chrY_PAR1]="${PAR1_Y}" [chrX_PAR1]="${PAR1_X}"
                [chrY_PAR2]="${PAR2_Y}" [chrX_PAR2]="${PAR2_X}" [chrY]="chrY" [chrX]="chrX")
{
  echo -e "region\treads"
  for k in "${!REG[@]}"; do echo -e "${k}\t$(samtools view -c -@ 4 -F 0x904 -q 255 "${SCR}/final.bam" "${REG[$k]}")"; done
} > "${SCR}/region_counts.tsv"

# ---- move results (names follow the original starAligned_SCC layout, genome tag ${TAG})
FB=$(basename "${FINAL}")
mv "${SCR}/final.bam" "${NEW_STAR_DIR}/${FB}"; mv "${SCR}/final.bam.bai" "${NEW_STAR_DIR}/${FB}.bai"
mv "${SCR}/${B}.bamSJ.out.tab" "${SJ}"
KEEP=(ReadsPerGene.out.tab Log.final.out Log.out)
[[ ${KEEP_TRANSCRIPTOME_BAM} == 1 ]] && KEEP+=(Aligned.toTranscriptome.out.bam)
for f in "${KEEP[@]}"; do mv "${SCR}/${B}.bam${f}" "${NEW_STAR_DIR}/${B}.bam${f}"; done
mv "${SCR}/mkdup_metrics.txt" "${NEW_STAR_DIR}/${NPID}.picard_sort_mkdup_metrics_${TAG}.txt"
mv "${SCR}/region_counts.tsv" "${NEW_STAR_DIR}/${B}.region_counts.tsv"
python - "${SCR}/star_stats.json" "${NEW_STAR_DIR}/${B}.realign_stats.json" "${SAMPLE}" "${NPID}" \
  "${RUN}" "${TRIM_PAIRS}" "${PRIMARY}" "$(STAR --version)" <<'PY'
import json, sys
src, dst, s, npid, run, tp, prim, star = sys.argv[1:]
st = json.load(open(src))
st.update(sample_id=s, npid=npid, sra_run=run, trimmed_pairs=int(tp),
          final_bam_primary_records=int(prim), star_version=star)
json.dump(st, open(dst, "w"), indent=2)
PY
touch "${FINAL}.done"
[[ ${KEEP_RAW_FASTQ} == 1 ]] || { rm -f "${R1}" "${R2}"; log "raw FASTQ removed (re-downloadable from ENA)"; }
[[ ${KEEP_TRIMMED_FASTQ} == 1 ]] || { rm -f "${T1}" "${T2}"; log "trimmed FASTQ removed"; }
log "${NPID}: done -> ${NEW_STAR_DIR}/${FB}"
cat "${NEW_STAR_DIR}/${B}.region_counts.tsv"
