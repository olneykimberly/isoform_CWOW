#!/usr/bin/env bash
#SBATCH --job-name=make_XY_PARmasked
#SBATCH --output=logs/make_XY_PARmasked_%j.out
#SBATCH --error=logs/make_XY_PARmasked_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2:00:00
# Build the chrY-PAR-masked male (XY) genome: GRCh38 primary assembly with ONLY chrY PAR1 + PAR2
# hard-masked by coordinate (see README.md in this folder). Verifies it, indexes it (.fai, .dict)
# and records checksums. Never overwrites an existing genome.
# Submit from scripts/00_reference_genome:  sbatch make_GRCh38_YPARmasked_XY.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"
source ../cwow_config.sh      # GRCH38_DIR, genome file names, CONDA_BASE (edit there for another system)
mkdir -p logs

REF=${GRCH38_DIR}
INPUT=${PRIMARY_FASTA}        # GENCODE primary assembly, unmasked
OLD_XY=${XY_LEGACY_FASTA}     # legacy XY genome, line-number masking (kept for the record)
XX=${XX_FASTA}                # female genome (chrY fully masked; correct)
OUT=${XY_PARMASKED_FASTA}     # output: chrY PAR1 + PAR2 masked by coordinate
SAMTOOLS=${CONDA_BASE}/envs/oarfish_env/bin/samtools     # samtools 1.24
PY=${CONDA_BASE}/envs/isomatch_qc_env/bin/python

if [[ -e ${OUT} ]]; then echo "${OUT} exists; not rebuilding" >&2; exit 0; fi
echo "[$(date '+%F %T')] Building ${OUT}"
${PY} make_GRCh38_YPARmasked_XY.py --input "${INPUT}" --out "${OUT}" \
  --compare "XY_legacy_linemasked=${OLD_XY}" --compare "XX_Ymasked=${XX}"

echo "[$(date '+%F %T')] Indexing"
${SAMTOOLS} faidx "${OUT}"
${SAMTOOLS} dict "${OUT}" -o "${OUT%.fa}.dict"
cmp <(cut -f1,2 "${OUT}.fai") <(cut -f1,2 "${INPUT}.fai") \
  || { echo "Contig names/lengths differ from the input .fai" >&2; exit 1; }

echo "[$(date '+%F %T')] Checksums"
( cd "${REF}" && sha256sum "$(basename "${INPUT}")" "$(basename "${OUT}")" "$(basename "${OUT}").fai" \
    "$(basename "${OUT%.fa}").dict" > "$(basename "${OUT}").sha256" )
{
  echo -e "tool\tversion"
  echo -e "python\t$(${PY} --version 2>&1)"
  echo -e "samtools\t$(${SAMTOOLS} --version | head -1)"
  echo -e "script\t$(readlink -f make_GRCh38_YPARmasked_XY.py)"
  echo -e "script_sha256\t$(sha256sum make_GRCh38_YPARmasked_XY.py | cut -d' ' -f1)"
} > "${OUT}.provenance.tsv"
echo "[$(date '+%F %T')] Done: ${OUT}"
ls -la "${OUT}"*
