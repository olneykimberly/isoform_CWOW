# CWOW shared settings for the shell (.sh / .slurm) scripts: repository paths, site-specific
# locations, genomes and small helpers. Sourced by the step configs and SLURM scripts; the R
# scripts use cwow_plot_functions.R instead.
#
# Repository paths are derived from this file's location, so the repository can live anywhere.
# On another system, edit only the "site-specific" block (or export those variables first).
# shellcheck shell=bash

# ---------------------------------------------------------------- repository (relative)
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
RESULTS=${ROOT}/results
COHORT_CSV=${ROOT}/metadata/CWOW_full_long_read_cohort_n276.csv    # cohort sample sheet (276 donors)
STAR_SJ_DIR=${ROOT}/STAR_SJ                                        # per-donor STAR SJ.out.tab (input to step 02)
REF_DIR=${ROOT}/references/cwow_reference_curation                 # references built by step 07 (not in git)

# Results folder of each step; the number matches the scripts/ folder
GC_DIR=${RESULTS}/02_grandcanyon_discovery
GC_RESULTS=${GC_DIR}/grandcanyon_results       # per-sample GrandCanyon outputs (SQANTI3, Oarfish, alignments)
GC_JSONS=${GC_DIR}/grandcanyon_jsons           # per-sample GrandCanyon JSONs (record the input uBAM paths)
ISO=${RESULTS}/04_isomatch_merge
CUR=${RESULTS}/07_reference_curation
IQ_OUT=${RESULTS}/08_isoquant_discovery
# Per-donor metadata with RIN, sex, group and PMI, written by 06a
METADATA=${RESULTS}/06_covariate_and_filter_qc/06a_QC_technical_RIN_normalization_CCA_with_sr_n276/CWOW_n276_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv

# ---------------------------------------------------------------- site-specific (edit for your system)
GRCH38_DIR=${GRCH38_DIR:-/tgen_labs/jfryer/projects/references/human/GRCh38}   # genomes, GENCODE, STAR indexes
CONDA_BASE=${CONDA_BASE:-/tgen_labs/jfryer/kolney/tools/miniconda3}
TOOLS_DIR=${TOOLS_DIR:-/tgen_labs/jfryer/kolney/tools}                          # SQANTI3 sources and data files
LONG_READ_BAM_DIR=${LONG_READ_BAM_DIR:-/tgen_labs/jfryer/cores/tgen}            # delivered PacBio Kinnex *.hifi.u.bam
BULKRNA_DIR=${BULKRNA_DIR:-/tgen_labs/jfryer/kolney/LBD_CWOW/bulkRNA}           # short-read RNA-seq project (step 01 outputs)
ADAPTERS=${ADAPTERS:-/tgen_labs/jfryer/projects/references/adapters.fa}         # bbduk adapters (3 TruSeq sequences)

# ---------------------------------------------------------------- genome and annotation: GRCh38, GENCODE v38
PRIMARY_FASTA=${GRCH38_DIR}/GRCh38.primary_assembly.genome.fa   # GENCODE GRCh38 primary assembly, unmasked
GENCODE_GTF=${GRCH38_DIR}/gencode.v38.annotation.gtf
# Sex-specific genomes, identical to PRIMARY_FASTA except on chrY (scripts/00_reference_genome/README.md)
XX_FASTA=${GRCH38_DIR}/GRCh38_Ymasked_XX.fa                     # XX: all of chrY masked
XY_LEGACY_FASTA=${GRCH38_DIR}/GRCh38_YPARsmasked_XY.fa          # XY legacy (line-number masking): chrY PAR1 NOT
                                                                #   masked, chrY:15,223,921-end masked. Used by 02 and 04.
XY_PARMASKED_FASTA=${GRCH38_DIR}/GRCh38_YPARsmasked_XY_v2.fa    # XY chrY-PAR-masked: only chrY PAR1 + PAR2 masked,
                                                                #   by coordinate (built by 00). On-disk name kept for now.
STAR_INDEX_XX=${GRCH38_DIR}/GRCh38_Ymasked_XX_STAR              # STAR index of XX_FASTA (original bulk RNA-seq run)
STAR_INDEX_XY_PARMASKED=${GRCH38_DIR}/GRCh38_YPARsmasked_XY_v2_STAR   # STAR index of XY_PARMASKED_FASTA (built by 01)
# GRCh38 pseudoautosomal regions, 1-based inclusive (Ensembl/UCSC)
PAR1_X="chrX:10001-2781479";       PAR1_Y="chrY:10001-2781479"
PAR2_X="chrX:155701383-156030895"; PAR2_Y="chrY:56887903-57217415"

# ---------------------------------------------------------------- helpers
activate_env() {
  # shellcheck disable=SC1091
  source "${CONDA_BASE}/etc/profile.d/conda.sh"
  set +u; conda activate "$1"; set -u
}
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
# Marker written after a step finishes; steps exit early when it exists.
done_marker() { echo "$1/.done"; }
