#!/usr/bin/env bash
#SBATCH --job-name=cwow08_mmi
#SBATCH --output=logs/02_mmi_%A_%a.out
#SBATCH --error=logs/02_mmi_%A_%a.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --array=1-3
# Step 02: built once, reused by every later job.
#   task 1/2: minimap2 splice index of the sex-matched genomes (1 = XX, 2 = XY chrY-PAR-masked), with the
#             k-mer/window IsoQuant 4.2.0 uses (-k15 -w5)
#   task 3:   GENCODE v38 as an IsoQuant (gffutils) database. SQLite databases should not be
#             CREATED on network storage, so it is built on node-local scratch and then copied.
# Submit from scripts/08_isoquant_discovery:  sbatch 02_BuildMinimap2Index.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}" && source ./config.sh
activate_env "${ENV_IQ}"
mkdir -p "${IQ_REF}"
case ${SLURM_ARRAY_TASK_ID:-1} in
  1) FA=${XX_FASTA}; MMI=${MMI_XX} ;;
  2) FA=${XY_FASTA}; MMI=${MMI_XY} ;;
  3) if [[ -s ${GENEDB} && -e ${GENEDB}.done ]]; then log "Gene DB exists: ${GENEDB}"; exit 0; fi
     SCR=${TMPDIR:-/scratch/${USER}}/cwow08_genedb_${SLURM_JOB_ID:-$$}; mkdir -p "${SCR}"; trap 'rm -rf "${SCR}"' EXIT
     LIB=$(python -c 'import isoquant_lib, os; print(os.path.dirname(isoquant_lib.__file__))')
     log "Converting ${GENCODE_GTF} to an IsoQuant gene DB"
     python "${CURATION_SCRIPTS}/run_timed.py" "${GENEDB}.build_stats.json" -- \
       python "${LIB}/gtf2db.py" --complete_genedb -i "${GENCODE_GTF}" -o "${SCR}/genedb.db"
     cp "${SCR}/genedb.db" "${GENEDB}.tmp" && mv "${GENEDB}.tmp" "${GENEDB}"
     echo -e "gtf\t${GENCODE_GTF}\ngtf_sha256\t$(sha256sum "${GENCODE_GTF}" | cut -d' ' -f1)\nisoquant\t$(isoquant --version 2>&1 | tail -1)" > "${GENEDB}.provenance.tsv"
     touch "${GENEDB}.done"; log "Done: ${GENEDB}"; exit 0 ;;
esac
if [[ -s ${MMI} && -e ${MMI}.done ]]; then log "Index exists: ${MMI}"; exit 0; fi
log "Indexing ${FA} -> ${MMI}"
# shellcheck disable=SC2086
python "${CURATION_SCRIPTS}/run_timed.py" "${MMI}.build_stats.json" -- \
  minimap2 -t "${SLURM_CPUS_PER_TASK:-8}" ${MM2_INDEX_ARGS} -d "${MMI}.tmp" "${FA}"
mv "${MMI}.tmp" "${MMI}"
{ echo -e "fasta\t${FA}"; echo -e "fasta_sha256\t$(sha256sum "${FA}" | cut -d' ' -f1)";
  echo -e "minimap2\t$(minimap2 --version)"; echo -e "args\t${MM2_INDEX_ARGS}"; } > "${MMI}.provenance.tsv"
touch "${MMI}.done"
log "Done: $(ls -la "${MMI}")"
