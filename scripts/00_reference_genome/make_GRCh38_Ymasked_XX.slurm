#!/usr/bin/env bash
#SBATCH --job-name=make_XX_Ymasked
#SBATCH --output=logs/make_XX_Ymasked_%j.out
#SBATCH --error=logs/make_XX_Ymasked_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2:00:00
# Build the chrY-masked female (XX) genome: GRCh38 primary assembly with every A/C/G/T of chrY set
# to N (make_GRCh38_Ymasked_XX.py; see README.md in this folder). Verifies it, indexes it (.fai, .dict) and records
# checksums. Never overwrites an existing genome. Its STAR index: GENOME=XX 02_BuildSTARIndex.slurm (01).
# Submit from scripts/00_reference_genome:  sbatch make_GRCh38_Ymasked_XX.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"
source ../cwow_config.sh      # GRCH38_DIR, genome file names, CONDA_BASE (edit there for another system)
mkdir -p logs

REF=${GRCH38_DIR}
INPUT=${PRIMARY_FASTA}        # GENCODE primary assembly, unmasked
OUT=${XX_FASTA}               # output: all of chrY masked
SAMTOOLS=${CONDA_BASE}/envs/oarfish_env/bin/samtools     # samtools 1.24
PY=${CONDA_BASE}/envs/isomatch_qc_env/bin/python

if [[ -e ${OUT} ]]; then echo "${OUT} exists; not rebuilding" >&2; exit 0; fi
echo "[$(date '+%F %T')] Building ${OUT}"
${PY} make_GRCh38_Ymasked_XX.py "${INPUT}" "${OUT}.tmp"

echo "[$(date '+%F %T')] Verifying"
${SAMTOOLS} faidx "${OUT}.tmp"
cmp <(cut -f1,2 "${OUT}.tmp.fai") <(cut -f1,2 "${INPUT}.fai") \
  || { echo "Contig names/lengths differ from the input .fai" >&2; exit 1; }
LEFT=$(${SAMTOOLS} faidx "${OUT}.tmp" chrY | grep -v '>' | tr -d 'Nn\n' | wc -c)
[[ ${LEFT} -eq 0 ]] || { echo "chrY still has ${LEFT} non-N bases" >&2; exit 1; }
OTHERS=$(cut -f1 "${INPUT}.fai" | grep -vx chrY)
cmp <(${SAMTOOLS} faidx "${INPUT}" ${OTHERS} | md5sum) <(${SAMTOOLS} faidx "${OUT}.tmp" ${OTHERS} | md5sum) \
  || { echo "A contig other than chrY differs from the input" >&2; exit 1; }
MASKED=$(${SAMTOOLS} faidx "${INPUT}" chrY | grep -v '>' | tr -cd 'ACGT' | wc -c)
mv "${OUT}.tmp" "${OUT}"; mv "${OUT}.tmp.fai" "${OUT}.fai"
${SAMTOOLS} dict "${OUT}" -o "${OUT%.fa}.dict"
echo "chrY bases masked: ${MASKED}; chrY fully N; all other contigs identical to the input"

echo "[$(date '+%F %T')] Checksums"
( cd "${REF}" && sha256sum "$(basename "${INPUT}")" "$(basename "${OUT}")" "$(basename "${OUT}").fai" \
    "$(basename "${OUT%.fa}").dict" > "$(basename "${OUT}").sha256" )
{
  echo -e "tool\tversion"
  echo -e "python\t$(${PY} --version 2>&1)"
  echo -e "samtools\t$(${SAMTOOLS} --version | head -1)"
  echo -e "script\t$(readlink -f make_GRCh38_Ymasked_XX.py)"
  echo -e "script_sha256\t$(sha256sum make_GRCh38_Ymasked_XX.py | cut -d' ' -f1)"
  echo -e "chrY_bases_masked\t${MASKED}"
} > "${OUT}.provenance.tsv"
echo "[$(date '+%F %T')] Done: ${OUT}"
ls -la "${OUT}"*
