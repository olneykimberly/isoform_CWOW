# CWOW step 08 IsoQuant: settings sourced by every .sh / .slurm script in this folder.
# IsoQuant is an INDEPENDENT second discovery arm (genome-guided, GENCODE v38) used to
# cross-validate the novel isoforms of the curated CWOW catalog (07) and to find isoforms
# the GrandCanyon/IsoMatch arm missed. Oarfish quantification stays in 07 (steps 10-12).
# Paths shared with 07 (genomes, GENCODE, evidence, metadata, pilot donors, catalog) come
# from ../07_reference_curation/config.sh (which sources ../cwow_config.sh), so both arms
# always use the same references.
# shellcheck shell=bash

_IQ_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck source=../07_reference_curation/config.sh
source "${_IQ_DIR}/../07_reference_curation/config.sh"
CURATION_SCRIPTS=${SCRIPT_DIR}              # 07 folder: run_timed.py, 07_StructuralFilter.py, rules
SCRIPT_DIR=${_IQ_DIR}                       # override the 07 values
LOG_DIR=${SCRIPT_DIR}/logs

# ---------------------------------------------------------------- outputs (new folders only)
# IQ_OUT = results/08_isoquant_discovery (../cwow_config.sh)
IQ_SAMPLES_DIR=${IQ_OUT}/00_samples         # sample tables, yaml, chromosome chunks
IQ_ALN_DIR=${IQ_OUT}/01_genome_alignments   # one sorted BAM per donor (~10 GB each)
IQ_RUN_DIR=${IQ_OUT}/02_isoquant            # <set>/chunk_<k>/ raw IsoQuant output
IQ_COMB_DIR=${IQ_OUT}/03_combined           # <set>/ combined GTF, counts, audit
IQ_QC_DIR=${IQ_OUT}/04_novel_qc             # <set>/ SQANTI3 + structural filter of novel models
IQ_CMP_DIR=${IQ_OUT}/05_catalog_comparison  # <set>/ IsoQuant vs CWOW catalog / IsoMatch merge
IQ_REF=${REF_DIR}/isoquant                  # minimap2 indexes, GENCODE junction BED

# ---------------------------------------------------------------- genomes (sex-matched alignment)
# Females: XX genome, chrY fully masked. Males: the chrY-PAR-masked XY genome (only chrY PAR1 +
# PAR2 masked by coordinate; scripts/00_reference_genome), so chrY genes such as KDM5D, EIF1AY
# and TXLNGY can be discovered and PAR reads go to chrX.
# IsoQuant itself reads REF_FASTA (unmasked primary assembly; same 194 contigs and lengths).
# XX_FASTA is defined in ../cwow_config.sh.
XY_FASTA=${XY_PARMASKED_FASTA}
MMI_XX=${IQ_REF}/GRCh38_Ymasked_XX.splice_k15w5.mmi
MMI_XY=${IQ_REF}/GRCh38_YPARsmasked_XY_v2.splice_k15w5.mmi   # index of XY_PARMASKED_FASTA (on-disk name kept)
JUNC_BED=${IQ_REF}/gencode.v38.annotation.junctions.bed12
GENEDB=${IQ_REF}/gencode.v38.annotation.isoquant.db     # built by 02 (task 3)

# ---------------------------------------------------------------- short reads
# Sorted, indexed STAR BAMs of the same donors (bulk RNA-seq). IsoQuant uses them only to
# correct long-read splice sites (--illumina_bam / yaml "illumina bam"). Male BAMs were aligned
# to the legacy XY genome (distal chrY masked, PAR1 unmasked); only chrY corrections are affected.
# After scripts/01_short_read_alignment has run, set SHORT_READ_MANIFEST to its manifest
# (males re-aligned to the chrY-PAR-masked XY genome, females unchanged) and re-run 01:
#   SHORT_READ_MANIFEST=${BULKRNA_DIR}/realign_XY_v2/03_summary/donor_STAR_bams_XYv2.tsv
SHORT_READ_MANIFEST=""                      # empty: STAR_BAM_DIR + STAR_BAM_PATTERN (original BAMs)
STAR_BAM_DIR=${BULKRNA_DIR}/starAligned_SCC  # original STAR BAMs (all 276 donors)
STAR_BAM_PATTERN='{id}_STAR_sort_mkdup_rdgrp_{genome}.bam'   # id/genome from donor_SJ_files.tsv
DONOR_SJ_FILES=${REF_DIR}/short_read_junctions/donor_SJ_files.tsv
IQ_USE_SHORT_READS=1                        # 0: do not pass short-read BAMs to IsoQuant

# ---------------------------------------------------------------- software
ENV_IQ=isoquant_v4.2.0                      # created by 00_setup_isoquant_env.sh
IQ_VERSION=4.2.0

# ---------------------------------------------------------------- IsoQuant parameters
# Reads are delivered FLNC (skera -> lima --isoseq -> refine --require-polya): full length,
# oriented 5'->3', poly-A trimmed. --fl_data treats the read ends as TSS / polyA site;
# --stranded forward uses the read orientation; with pacbio_ccs + --fl_data IsoQuant selects
# the fl_pacbio model-construction preset. All donors form ONE experiment, so a single GTF is
# built from all reads and counts are reported per donor; --use_replicas (default true) then
# requires every novel isoform to be supported by reads from >= 2 donors.
IQ_ARGS="--data_type pacbio_ccs --fl_data --stranded forward \
 --analysis quantification transcript_discovery \
 --sqanti_output --check_canonical --counts_format matrix"
# minimap2 settings copied from IsoQuant 4.2.0 (isoquant_lib/utils/read_mapper.py) so that the
# alignments are what IsoQuant would make itself: index -k15 -w5; map -ax splice:hq -uf -Y --MD
# --junc-bed <GENCODE>. Secondary alignments are NOT written (IsoQuant ignores them unless
# --use_secondary; this saves ~30% disk).
MM2_INDEX_ARGS="-k 15 -w 5"
MM2_MAP_ARGS="-a -x splice:hq -uf --secondary=no -Y --MD"

# Read sets. pilot = the 12 Oarfish pilot donors (07 step 10); cohort = all 276 donors.
# IsoQuant runs one job per chromosome chunk (--process_only_chr); chunks are balanced by
# chromosome length. The pilot fits in one job; the cohort is split.
IQ_CHUNKS_pilot=1
IQ_CHUNKS_cohort=12
