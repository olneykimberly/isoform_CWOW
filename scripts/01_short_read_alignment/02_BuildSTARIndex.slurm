#!/usr/bin/env bash
#SBATCH --job-name=cwow01_staridx
#SBATCH --output=logs/02_star_index_%j.out
#SBATCH --error=logs/02_star_index_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=8:00:00
# Step 02: STAR 2.7.10a index of a sex-specific genome with GENCODE v38 splice junctions, written
# next to the FASTA (GRCH38_DIR). Built once; an existing index is never overwritten.
#   sbatch 02_BuildSTARIndex.slurm                        XY chrY-PAR-masked (males): XY_PARMASKED_FASTA
#   GENOME=XX sbatch 02_BuildSTARIndex.slurm              XX chrY-masked (females): only on a new system;
#                                                         the original XX index (STAR_INDEX_XX) exists here
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
activate_env "${ENV_RA}"
CPUS=${SLURM_CPUS_PER_TASK:-16}
case ${GENOME:-XY} in
  XY) FASTA=${XY_PARMASKED_FASTA}; INDEX=${STAR_INDEX_XY_PARMASKED} ;;
  XX) FASTA=${XX_FASTA};           INDEX=${STAR_INDEX_XX} ;;
  *)  echo "GENOME must be XY or XX" >&2; exit 1 ;;
esac
if [[ -e ${INDEX}/.done ]]; then log "Index exists: ${INDEX}"; exit 0; fi
[[ -e ${INDEX} ]] && { echo "${INDEX} exists without .done; move it aside first" >&2; exit 1; }
TMP=${INDEX}.tmp_${SLURM_JOB_ID:-$$}
mkdir -p "${TMP}"
log "STAR $(STAR --version) genomeGenerate: ${FASTA}"
python "${CURATION_SCRIPTS}/run_timed.py" "${TMP}/build_stats.json" -- \
  STAR --runMode genomeGenerate --runThreadN "${CPUS}" --genomeDir "${TMP}" \
    --genomeFastaFiles "${FASTA}" --sjdbGTFfile "${GENCODE_GTF}" --sjdbOverhang "${STAR_SJDB_OVERHANG}" \
    --outFileNamePrefix "${TMP}/" --outTmpDir "${TMPDIR:-/tmp}/star_idx_${SLURM_JOB_ID:-$$}"
cmp <(cut -f1,2 "${TMP}/chrNameLength.txt") <(cut -f1,2 "${FASTA}.fai") \
  || { echo "Index contigs differ from the FASTA" >&2; exit 1; }
{ echo -e "fasta\t${FASTA}"; echo -e "fasta_sha256\t$(if [[ -e ${FASTA}.sha256 ]]; then awk -v f="$(basename "${FASTA}")" '$2==f{print $1}' "${FASTA}.sha256"; else sha256sum "${FASTA}" | cut -d' ' -f1; fi)";
  echo -e "gtf\t${GENCODE_GTF}"; echo -e "STAR\t$(STAR --version)"; echo -e "sjdbOverhang\t${STAR_SJDB_OVERHANG}"; } > "${TMP}/provenance.tsv"
mv "${TMP}" "${INDEX}"
touch "${INDEX}/.done"
log "Done: ${INDEX}"
