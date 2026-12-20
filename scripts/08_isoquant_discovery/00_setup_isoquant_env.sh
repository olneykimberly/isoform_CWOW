#!/usr/bin/env bash
# Step 00: create the IsoQuant environment (login node, needs internet; run once, ~10-20 min).
#   bash 00_setup_isoquant_env.sh
# Installs IsoQuant 4.2.0 (bioconda; latest release 2026-12-01) with minimap2, samtools and
# gffcompare, runs IsoQuant's own toy test and records every version. Existing envs are untouched.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")" && source ./config.sh
mkdir -p "${LOG_DIR}" "${IQ_REF}"
source "${CONDA_BASE}/etc/profile.d/conda.sh"

if conda env list | awk '{print $1}' | grep -qx "${ENV_IQ}"; then
  log "Environment ${ENV_IQ} exists; not recreating"
else
  log "Creating ${ENV_IQ}"
  conda create -y -n "${ENV_IQ}" -c conda-forge -c bioconda --strict-channel-priority \
    python=3.12 "isoquant=${IQ_VERSION}" minimap2 samtools gffcompare
fi
set +u; conda activate "${ENV_IQ}"; set -u

got=$(isoquant --version 2>&1 | grep -o '[0-9][0-9.]*' | head -1)
[[ ${got} == "${IQ_VERSION}" ]] || { echo "Expected IsoQuant ${IQ_VERSION}, found ${got}" >&2; exit 1; }

TEST_DIR=$(mktemp -d)
( cd "${TEST_DIR}" && isoquant --test ) > "${LOG_DIR}/00_isoquant_test.log" 2>&1 || true
rm -rf "${TEST_DIR}"
grep -q "TEST PASSED CORRECTLY" "${LOG_DIR}/00_isoquant_test.log" \
  || { echo "IsoQuant self-test failed: see ${LOG_DIR}/00_isoquant_test.log" >&2; exit 1; }

{
  echo -e "tool\tversion"
  echo -e "isoquant\t$(isoquant --version 2>&1 | tail -1)"
  echo -e "minimap2\t$(minimap2 --version)"
  echo -e "samtools\t$(samtools --version | head -1)"
  echo -e "gffcompare\t$(gffcompare --version 2>&1 | head -1)"
  echo -e "python\t$(python --version 2>&1)"
} > "${IQ_REF}/isoquant_env_versions.tsv"
conda env export -n "${ENV_IQ}" > "${IQ_REF}/${ENV_IQ}.environment.yml"
cat "${IQ_REF}/isoquant_env_versions.tsv"
log "IsoQuant environment ready: ${ENV_IQ}"
