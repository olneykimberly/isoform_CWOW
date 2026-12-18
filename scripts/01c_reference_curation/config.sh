# CWOW 01c reference curation: shared settings, sourced by every .sh / .slurm
# script in this folder. Edit here, not in the individual scripts.
# shellcheck shell=bash

# ---------------------------------------------------------------- paths
ROOT=/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW
SCRIPT_DIR=${ROOT}/scripts/01c_reference_curation
ISO=${ROOT}/scripts/isomatch_outputs
PREFIX=CWOW_with_sr_n276

# Inputs produced by 01b (read only; never written by 01c)
MERGED_GTF=${ISO}/02_out_CWOWSamplesCohort/CWOWSamplesCohort.merged.gtf.gz
COUNTS=${ISO}/03_qc_results_CWOWSamplesCohort_with_sr/with_sr_merged_raw_count_matrix_unfiltered.tsv
AUDIT=${ISO}/04_confidence_filter_with_sr_n276/${PREFIX}.filter_audit.tsv.gz
MANIFEST=${ISO}/manifest_allSamples.txt
METADATA=${ROOT}/results/QC_technical_RIN_normalization_CCA_with_sr_n276/CWOW_n276_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv
SAMPLE_JSON_DIR=${ROOT}/scripts/output/jsons          # GrandCanyon JSONs (input uBAM paths)
PREMERGE_DIR=${ROOT}/scripts/grandcanyon/results       # donor SQANTI3 outputs (qc_params -> SJ file)
EXPECTED_SAMPLES=276

# All 01c outputs (new folders only; existing 01b results are never overwritten)
CUR=${ISO}/05_reference_curation_with_sr_n276
REF_DIR=${ROOT}/references/cwow_reference_curation
FIG_DIR=${ROOT}/results/Reference_Curation_with_sr_n276
PAR_DIR=${CUR}/01_par_resolution
EVAL_DIR=${CUR}/02_scenario_evaluation
SQ3_DIR=${CUR}/03_sqanti3_qc
FILTER_DIR=${CUR}/04_structural_filter
CAND_DIR=${CUR}/05_candidates
PILOT_DIR=${CUR}/06_oarfish_pilot
LOG_DIR=${SCRIPT_DIR}/logs

# ---------------------------------------------------------------- references
GRCH38_DIR=/tgen_labs/jfryer/projects/references/human/GRCh38
PRIMARY_FASTA=${GRCH38_DIR}/GRCh38.primary_assembly.genome.fa   # GENCODE primary assembly, unmasked
ORIG_XY_FASTA=${GRCH38_DIR}/GRCh38_YPARsmasked_XY.fa             # used for donor discovery (males)
ORIG_XX_FASTA=${GRCH38_DIR}/GRCh38_Ymasked_XX.fa                 # used for donor discovery (females)
GENCODE_GTF=${GRCH38_DIR}/gencode.v38.annotation.gtf
# Genome for cohort SQANTI3 QC and transcript-sequence extraction: the UNMASKED primary
# assembly. Sex chromosomes are handled at the transcript level instead of by genome masking:
#   - chrY PAR transcripts are merged into / relocated to chrX (step 02), so each PAR gene
#     exists once (the transcriptome equivalent of Y-PAR masking);
#   - each candidate gets two Oarfish FASTAs (step 08): XY (males) = all transcripts + the
#     chrY GENCODE supplement; XX (females) = no chrY transcripts (equivalent of Y masking).
# chrX and the autosomes are identical between this file and the discovery XY genome
# (md5 checked 2026-12-18); only chrY differs.
REF_FASTA=${PRIMARY_FASTA}

# chrY genes hidden from discovery: ORIG_XY_FASTA is all N from chrY:15,223,921 to the end
# (line-number masking), so KDM5D, EIF1AY, TXLNGY, ... could not be discovered. Their GENCODE
# models are added to the XY index only, flagged source=gencode_supplement (built by 00b).
Y_SUPP_DIR=${REF_DIR}/chrY_supplement
Y_SUPP_GTF=${Y_SUPP_DIR}/gencode_v38_chrY_discovery_masked.gtf
Y_SUPP_FA=${Y_SUPP_DIR}/gencode_v38_chrY_discovery_masked.transcripts.fa
Y_SUPP_GENES=${Y_SUPP_DIR}/gencode_v38_chrY_discovery_masked.genes.tsv
# Gene types added. Transcribed pseudogenes are included (TXLNGY, BCORP1, OFD1P6Y have X partners
# that would otherwise collect their male reads); untranscribed pseudogenes are not.
Y_SUPP_TYPES=protein_coding,lncRNA,transcribed_unprocessed_pseudogene,transcribed_processed_pseudogene
Y_SUPP_MIN_HIDDEN=0.5                  # >= this fraction of exonic bp N in ORIG_XY but not in REF_FASTA

# GRCh38 pseudoautosomal regions, 1-based inclusive (Ensembl/UCSC GRCh38)
PAR1_X="chrX:10001-2781479";      PAR1_Y="chrY:10001-2781479"
PAR2_X="chrX:155701383-156030895"; PAR2_Y="chrY:56887903-57217415"

# Orthogonal evidence
SQ3_LOCAL_DATA=/tgen_labs/jfryer/kolney/tools/sqanti3/data
REFTSS_SRC=${SQ3_LOCAL_DATA}/ref_TSS_annotation/human.refTSS_v3.1.hg38.bed
POLYA_MOTIF_SRC=${SQ3_LOCAL_DATA}/polyA_motifs/mouse_and_human.polyA_motif.txt
POLYASITE_URL=https://polyasite.unibas.ch/download/atlas/2.0/GRCh38.96/atlas.clusters.2.0.GRCh38.96.bed.gz
REFTSS_BED=${REF_DIR}/evidence/human.refTSS_v3.1.hg38.bed
POLYA_MOTIFS=${REF_DIR}/evidence/mouse_and_human.polyA_motif.txt
POLYASITE_BED=${REF_DIR}/evidence/atlas.clusters.2.0.GRCh38.96.chr.bed
COMBINED_SJ=${REF_DIR}/short_read_junctions/CWOW_n276_STAR_combined.SJ.out.tab
SJ_SUPPORT=${REF_DIR}/short_read_junctions/CWOW_n276_junction_donor_support.tsv.gz

# ---------------------------------------------------------------- software
CONDA_BASE=/tgen_labs/jfryer/kolney/tools/miniconda3
ENV_PY=isomatch_qc_env                 # pandas/numpy/gffread for 01c Python scripts
ENV_SQ3=sqanti3_v6.0.1                 # new, created by 00a (the 5.5 env 'sqanti3' is untouched)
ENV_OARFISH=oarfish_env                # oarfish 0.10.3 + samtools
SQ3_VERSION=6.0.1
SQ3_SRC=/tgen_labs/jfryer/kolney/tools/sqanti3_v6.0.1_src/SQANTI3-${SQ3_VERSION}
SQ3_TARBALL_SHA256=6318bfb3a60f2147202e90bd579dbfbe67b5a5b763005fe3b22429564bf95686
RSCRIPT=Rscript                        # R with data.table/ggplot2/scales (Posit R)

# ---------------------------------------------------------------- parameters
# Cohort confidence scenarios NAME:MIN_FL_PER_DONOR:MIN_DONORS (evaluation, 02)
SCENARIOS="fl2_s2:2:2 fl3_s3:3:3 fl5_s5:5:5 fl3_s10:3:10 fl5_s10:5:10 fl10_s10:10:10"
# Candidate references NAME:SCENARIO (08). All must be subsets of SQ3_SCENARIO.
# Decision 2026-12-18: fl3_s3 is the cohort threshold (fl10_s10 too strict), so only the
# permissive candidate is built. To compare stricter sets again, add e.g. "moderate:fl5_s5"
# and run the SQ3_CHECK_SCENARIO SQANTI3 run + 07/09 composition check first.
CANDIDATES="permissive:fl3_s3"
SQ3_SCENARIO=fl3_s3                    # transcript set given to SQANTI3 (configurable)
SQ3_CHECK_SCENARIO=fl10_s10            # composition-check run; only needed for stricter candidates
SQ3_SMOKE_N=20000                      # transcripts in the SQANTI3 smoke test
ISOMATCH_WOBBLE=150                    # = isomatch merge --tss-wob/--tes-wob; used for PAR matching
MAX_N_FRACTION=0.01                    # transcripts with more N in their sequence are excluded (05)
FILTER_RULES=${SCRIPT_DIR}/structural_filter_rules.json

# Oarfish (identical for every pilot task; same as GrandCanyon)
OARFISH_ARGS="--seq-tech pac-bio-hifi --filter-group no-filters --model-coverage"
PILOT_N_DONORS=12
# Sex-chromosome index checks run on this candidate only (see README section 6):
#   female donors also on the XY index; male donors also on the XY index without the supplement.
PILOT_SEXCHECK_REFERENCE=permissive

# ---------------------------------------------------------------- helpers
activate_env() {
  # shellcheck disable=SC1091
  source "${CONDA_BASE}/etc/profile.d/conda.sh"
  set +u; conda activate "$1"; set -u
}
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
# Marker written after a step finishes; steps exit early when it exists.
done_marker() { echo "$1/.done"; }
