#!/usr/bin/env bash
#SBATCH --job-name=cwow01c_refs
#SBATCH --output=logs/00b_refs_%j.out
#SBATCH --error=logs/00b_refs_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=4:00:00
# 00b: references and orthogonal evidence for cohort-level SQANTI3 and FASTA extraction.
#   - contig/region report: unmasked primary assembly (used for QC + extraction) vs the two
#     discovery genomes (XX, XY); documents where chrY was masked for discovery
#   - chrY GENCODE supplement: genes hidden from male discovery by the XY-genome masking
#     (GTF + transcript FASTA from the primary assembly; added to the XY Oarfish index in 08)
#   - PolyASite 2.0 atlas (GRCh38.96) converted to GENCODE chromosome names
#   - local copies of refTSS v3.1 (CAGE) and the polyA motif list used by donor SQANTI3
#   - cohort-summed STAR junctions from the exact SJ file each donor used
#   - sha256 checksums of every reference
# Needs internet only for the PolyASite download. Each part is skipped when its output exists.
# Submit from scripts/01c_reference_curation:  sbatch 00b_PrepareReferences.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
mkdir -p "${REF_DIR}"/{genome,evidence,short_read_junctions,provenance} "${LOG_DIR}"
activate_env "${ENV_PY}"
PY="python ${SCRIPT_DIR}/00_reference_tools.py"
SAMTOOLS=${CONDA_BASE}/envs/${ENV_OARFISH}/bin/samtools

# 1. Genome comparison report (primary vs discovery genomes)
[[ -s ${REF_FASTA}.fai ]] || { echo "Missing ${REF_FASTA}.fai" >&2; exit 1; }
if [[ ! -s ${REF_DIR}/genome/contig_report.tsv ]]; then
  ${PY} contig-report \
    --fasta "primary=${REF_FASTA}" \
    --fasta "discovery_XY=${ORIG_XY_FASTA}" --fasta "discovery_XX=${ORIG_XX_FASTA}" \
    --out-contigs "${REF_DIR}/genome/contig_report.tsv" \
    --out-regions "${REF_DIR}/genome/region_N_fraction.tsv"
fi

# 2. chrY GENCODE supplement (genes hidden from male discovery)
mkdir -p "${Y_SUPP_DIR}"
if [[ ! -s ${Y_SUPP_FA} ]]; then
  ${PY} y-supplement --discovery-fasta "${ORIG_XY_FASTA}" --primary-fasta "${REF_FASTA}" \
    --gencode-gtf "${GENCODE_GTF}" --gene-types "${Y_SUPP_TYPES}" --min-hidden "${Y_SUPP_MIN_HIDDEN}" \
    --out-gtf "${Y_SUPP_GTF}" --out-genes "${Y_SUPP_GENES}" --out-summary "${Y_SUPP_DIR}/summary.json"
  gffread -w "${Y_SUPP_FA}.tmp" -g "${REF_FASTA}" "${Y_SUPP_GTF}"
  mv "${Y_SUPP_FA}.tmp" "${Y_SUPP_FA}"
  rm -f "${Y_SUPP_FA}.tmp.fai"
fi

# 3. Evidence files
[[ -s ${REFTSS_BED} ]] || cp -p "${REFTSS_SRC}" "${REFTSS_BED}"
[[ -s ${POLYA_MOTIFS} ]] || cp -p "${POLYA_MOTIF_SRC}" "${POLYA_MOTIFS}"
ATLAS_GZ=${REF_DIR}/evidence/$(basename "${POLYASITE_URL}")
if [[ ! -s ${ATLAS_GZ} ]]; then
  log "Downloading PolyASite 2.0 atlas"
  curl -sSL --fail -o "${ATLAS_GZ}.tmp" "${POLYASITE_URL}" && mv "${ATLAS_GZ}.tmp" "${ATLAS_GZ}"
  date '+%Y-%m-%d %H:%M:%S' > "${ATLAS_GZ}.downloaded"
  echo "${POLYASITE_URL}" >> "${ATLAS_GZ}.downloaded"
fi
[[ -s ${POLYASITE_BED} ]] || ${PY} polyasite --atlas "${ATLAS_GZ}" --fai "${REF_FASTA}.fai" --out "${POLYASITE_BED}"

# 4. Cohort short-read junctions
if [[ ! -s ${COMBINED_SJ} ]]; then
  ${PY} combine-sj --manifest "${MANIFEST}" --metadata "${METADATA}" --premerge-dir "${PREMERGE_DIR}" \
    --expected-samples "${EXPECTED_SAMPLES}" --out-sj "${COMBINED_SJ}" --out-support "${SJ_SUPPORT}" \
    --out-manifest "${REF_DIR}/short_read_junctions/donor_SJ_files.tsv"
fi

# 5. Checksums and versions
CK=${REF_DIR}/provenance/reference_checksums.sha256
if [[ ! -s ${CK} ]]; then
  log "Computing sha256 checksums"
  sha256sum "${REF_FASTA}" "${ORIG_XY_FASTA}" "${ORIG_XX_FASTA}" "${GENCODE_GTF}" "${Y_SUPP_GTF}" "${Y_SUPP_FA}" \
    "${REFTSS_BED}" "${POLYA_MOTIFS}" "${ATLAS_GZ}" "${POLYASITE_BED}" "${COMBINED_SJ}" \
    "${MERGED_GTF}" "${COUNTS}" "${AUDIT}" "${MANIFEST}" "${METADATA}" > "${CK}.tmp"
  mv "${CK}.tmp" "${CK}"
fi
grep -m1 -o 'gencode::[^"]*\|##description:.*\|##provider:.*' "${GENCODE_GTF}" | head -3 > "${REF_DIR}/provenance/gencode_header.txt" || true
head -5 "${GENCODE_GTF}" >> "${REF_DIR}/provenance/gencode_header.txt"
{
  echo -e "tool\tversion"
  echo -e "python\t$(python --version 2>&1)"
  echo -e "pandas\t$(python -c 'import pandas; print(pandas.__version__)')"
  echo -e "gffread\t$(gffread --version 2>&1)"
  echo -e "samtools\t$(${SAMTOOLS} --version | head -1)"
  echo -e "oarfish\t$(${CONDA_BASE}/envs/${ENV_OARFISH}/bin/oarfish --version 2>&1)"
  echo -e "isomatch\t$(isomatch --version 2>&1 | head -1)"
} > "${REF_DIR}/provenance/tool_versions_01c.tsv"
log "References ready in ${REF_DIR}"
