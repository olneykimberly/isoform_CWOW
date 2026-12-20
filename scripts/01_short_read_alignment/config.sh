# CWOW step 01: download the bulk short-read RNA-seq (SRA PRJNA1023207) and align it with STAR to
# the sex-matched genome: males to the chrY-PAR-masked XY genome, females to the chrY-masked XX
# genome. Settings sourced by every script in this folder. Repository and site paths (ROOT,
# REF_DIR, BULKRNA_DIR, GRCH38_DIR, genomes, STAR indexes, GENCODE, PARs, ADAPTERS, CONDA_BASE,
# helpers) come from ../cwow_config.sh.
# shellcheck shell=bash

_RA_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck source=../cwow_config.sh
source "${_RA_DIR}/../cwow_config.sh"
SCRIPT_DIR=${_RA_DIR}
LOG_DIR=${SCRIPT_DIR}/logs
CURATION_SCRIPTS=${ROOT}/scripts/07_reference_curation   # run_timed.py (wall time / peak memory)

# ---------------------------------------------------------------- inputs
SRA_PROJECT=PRJNA1023207                    # LBD CWOW bulk RNA-seq (609 paired-end runs; Olney et al. 2025, Brain)
ENA_API=https://www.ebi.ac.uk/ena/portal/api/filereport
DONOR_SJ_FILES=${REF_DIR}/short_read_junctions/donor_SJ_files.tsv   # sample_id, sex, original SJ file (-> NPID)
OLD_STAR_DIR=${BULKRNA_DIR}/starAligned_SCC   # original TGen STAR run (optional: read groups, old-vs-new checks)

# ---------------------------------------------------------------- outputs (outside the repository, under BULKRNA_DIR)
# On-disk names still carry the old "XY_v2"/"XYv2" label of the chrY-PAR-masked XY genome; they are
# kept so that existing outputs stay valid. XY_TAG is the genome tag in per-donor file names.
XY_TAG=XYv2
RA_SAMPLES=${BULKRNA_DIR}/realign_XY_v2/00_samples           # samples_<set>.tsv, ENA report, tool versions
RAW_FQ_DIR=${BULKRNA_DIR}/realign_XY_v2/01_raw_fastq         # ENA downloads (deleted after alignment unless KEEP_RAW_FASTQ=1)
TRIM_FQ_DIR=${BULKRNA_DIR}/realign_XY_v2/02_trimmed_fastq    # bbduk output (kept unless KEEP_TRIMMED_FASTQ=0)
NEW_STAR_DIR=${BULKRNA_DIR}/starAligned_XY_v2                # new BAMs, SJ.out.tab, logs (next to starAligned_SCC)
RA_SUMMARY=${BULKRNA_DIR}/realign_XY_v2/03_summary
RA_MANIFEST=${RA_SUMMARY}/donor_STAR_bams_${XY_TAG}.tsv       # all 276 donors' STAR BAM + SJ file (used by 07, 08)
KEEP_RAW_FASTQ=0
KEEP_TRIMMED_FASTQ=1
KEEP_TRANSCRIPTOME_BAM=1    # Aligned.toTranscriptome.out.bam (~17 GB/donor); 0 = delete

# ---------------------------------------------------------------- software (versions of the original run, LBD.yml)
ENV_RA=star_realign_v2                      # conda env created by 00_setup_env.sh (existing env name)
STAR_VERSION=2.7.10a
BBMAP_VERSION=38.90
PICARD_VERSION=2.26.10

# ---------------------------------------------------------------- parameters: identical to bulkRNA/scripts/snakemake
# trim.Snakefile (bbduk) and SCC.star.Snakefile (STAR two-pass, Picard sort/mkdup/read groups),
# except --outSAMunmapped Within so that unaligned reads are kept in the BAM this time.
BBDUK_ARGS="ktrim=r k=23 mink=11 hdist=1 tpe tbo"
STAR_ALIGN_ARGS="--twopassMode Basic --quantMode TranscriptomeSAM GeneCounts --outSAMtype BAM Unsorted --outSAMunmapped Within"
STAR_SJDB_OVERHANG=100                      # STAR default; the original indexes used the default
# chrY region hidden in the legacy XY genome (first N at 15,223,921) up to PAR2, for the summary
CHRY_HIDDEN="chrY:15223921-56887902"
