#!/usr/bin/env bash
# 00a: create a separate, reproducible SQANTI3 6.0.1 conda environment
# (same SQANTI3 version as the donor-level GrandCanyon runs). The existing
# SQANTI3 5.5 environment ('sqanti3') is not modified.
#
# Run once on a login or interactive node with internet access (about 20-40 min):
#   bash 00a_setup_sqanti3_env.sh
# Re-running is safe: an existing environment is verified, not rebuilt.
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/config.sh"
mkdir -p "${REF_DIR}/provenance"
OUT=${REF_DIR}/provenance/sqanti3_v${SQ3_VERSION}_environment

# 1. Source tarball (pinned by checksum)
SRC_PARENT=$(dirname "${SQ3_SRC}")
TARBALL=${SRC_PARENT}/SQANTI3-${SQ3_VERSION}.tar.gz
mkdir -p "${SRC_PARENT}"
if [[ ! -s ${TARBALL} ]]; then
  log "Downloading SQANTI3 v${SQ3_VERSION}"
  curl -sSL -o "${TARBALL}" "https://github.com/ConesaLab/SQANTI3/archive/refs/tags/v${SQ3_VERSION}.tar.gz"
fi
echo "${SQ3_TARBALL_SHA256}  ${TARBALL}" | sha256sum -c -
[[ -d ${SQ3_SRC} ]] || tar -xzf "${TARBALL}" -C "${SRC_PARENT}"
grep -q "__version__ = '${SQ3_VERSION}'" "${SQ3_SRC}/src/config.py"

# 2. Environment from the release's own spec, renamed so nothing existing is touched
source "${CONDA_BASE}/etc/profile.d/conda.sh"
if conda env list | awk '{print $1}' | grep -qx "${ENV_SQ3}"; then
  log "Environment ${ENV_SQ3} exists; verifying only"
else
  SPEC=${REF_DIR}/provenance/SQANTI3_v${SQ3_VERSION}.conda_env.yml
  sed "s/^name: .*/name: ${ENV_SQ3}/" "${SQ3_SRC}/SQANTI3.conda_env.yml" > "${SPEC}"
  SOLVER=conda; command -v mamba >/dev/null 2>&1 && SOLVER=mamba
  log "Creating ${ENV_SQ3} with ${SOLVER} (this takes a while)"
  ${SOLVER} env create -f "${SPEC}"
fi

# 3. Verify and record
activate_env "${ENV_SQ3}"
chmod +x "${SQ3_SRC}"/src/utilities/gtfToGenePred-linux-x86_64 2>/dev/null || true
python "${SQ3_SRC}/sqanti3_qc.py" --version
python "${SQ3_SRC}/sqanti3_qc.py" --help > /dev/null
python "${SQ3_SRC}/sqanti3_filter.py" --help > /dev/null 2>&1 || python "${SQ3_SRC}/sqanti3_filter.py" rules --help > /dev/null
conda env export -n "${ENV_SQ3}" > "${OUT}.export.yml"
conda list -n "${ENV_SQ3}" --explicit > "${OUT}.explicit.txt"
{
  echo -e "tool\tversion"
  echo -e "SQANTI3\t$(python "${SQ3_SRC}/sqanti3_qc.py" --version 2>&1 | tail -1)"
  echo -e "SQANTI3_tarball_sha256\t${SQ3_TARBALL_SHA256}"
  echo -e "python\t$(python --version 2>&1)"
  echo -e "minimap2\t$(minimap2 --version 2>&1)"
  echo -e "samtools\t$(samtools --version | head -1)"
  echo -e "bedtools\t$(bedtools --version 2>&1)"
  echo -e "gffread\t$(gffread --version 2>&1)"
  echo -e "R\t$(R --version | head -1)"
} > "${OUT}.versions.tsv"
cat "${OUT}.versions.tsv"

# Known issue in the public v6.0.1 tag: full_length_quantification() is defined
# with 2 parameters but called with 3, so --fl_count raises a TypeError. 01c
# therefore never passes --fl_count; cohort FL counts are joined after QC.
grep -n "def full_length_quantification" "${SQ3_SRC}/src/qc_computations.py" | tee "${OUT}.fl_count_note.txt"
log "SQANTI3 ${SQ3_VERSION} environment ready: ${ENV_SQ3}"
