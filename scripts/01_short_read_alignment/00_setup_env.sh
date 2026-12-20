#!/usr/bin/env bash
# Step 00: environment with the tool versions of the original bulk RNA-seq run (bulkRNA/LBD.yml):
# STAR 2.7.10a, bbmap 38.90, Picard 2.26.10, plus samtools and pigz. Login node, internet; once.
#   bash 00_setup_env.sh
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")" && source ./config.sh
mkdir -p "${LOG_DIR}" "${RA_SAMPLES}"
source "${CONDA_BASE}/etc/profile.d/conda.sh"
if conda env list | awk '{print $1}' | grep -qx "${ENV_RA}"; then
  log "Environment ${ENV_RA} exists; not recreating"
else
  conda create -y -n "${ENV_RA}" -c conda-forge -c bioconda --strict-channel-priority \
    "star=${STAR_VERSION}" "bbmap=${BBMAP_VERSION}" "picard=${PICARD_VERSION}" samtools pigz python=3.11 pandas
fi
set +u; conda activate "${ENV_RA}"; set -u
[[ $(STAR --version) == "${STAR_VERSION}" ]] || { echo "STAR $(STAR --version), expected ${STAR_VERSION}" >&2; exit 1; }
{
  echo -e "tool\tversion"
  echo -e "STAR\t$(STAR --version)"
  echo -e "bbmap\t$(bbversion.sh 2>/dev/null || echo "${BBMAP_VERSION}")"
  echo -e "picard\t$(picard MarkDuplicates --version 2>&1 | tail -1)"
  echo -e "samtools\t$(samtools --version | head -1)"
  echo -e "adapters.fa\t${ADAPTERS}"
  echo -e "adapters_sha256\t$(sha256sum "${ADAPTERS}" | cut -d' ' -f1)"
} > "${RA_SAMPLES}/tool_versions.tsv"
conda env export -n "${ENV_RA}" > "${RA_SAMPLES}/${ENV_RA}.environment.yml"
cat "${RA_SAMPLES}/tool_versions.tsv"
