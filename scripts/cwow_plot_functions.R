# ============================================================
# CWOW shared settings: project paths and cohort (SQANTI3 with_sr, n = 276),
# plus plotting style: colors, labels, theme, savers, and figure-assembly
# helpers for manuscript figures.
#
# Usage (after loading ggplot2 / scales), from anywhere inside the repository:
#   source(here::here("scripts", "cwow_plot_functions.R"))
# here::here() finds the repository root (the folder with isoform_CWOW.Rproj), so no
# absolute paths are needed. Site-specific files (GENCODE, genome) are set below.
#
# Optional globals you may set BEFORE sourcing (defaults shown):
#   font_size <- 8      base font size (pt) for all text
#   dpi       <- 300    PNG resolution used by save_plot()
#
# Figures are built as small single panels for later assembly into
# multi-panel main or supplemental figures:
#   - one short title per plot, no subtitles, no figure/table numbers
#   - saved as small vector PDFs (PNG optional)
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

if (!exists("font_size", inherits = FALSE)) font_size <- 8
if (!exists("dpi", inherits = FALSE)) dpi <- 300

# ============================================================
# Project paths and cohort (SQANTI3 with short-read support, n = 276)
# results/<NN>_<step> holds the outputs of scripts/<NN>_<step> (see README.md).
# ============================================================

ROOT <- here::here()                           # repository root (contains isoform_CWOW.Rproj)
RUN_TAG <- "with_sr_n276"                      # suffix for output folders
RESULTS_DIR <- file.path(ROOT, "results")
METADATA <- file.path(ROOT, "metadata", "CWOW_full_long_read_cohort_n276.csv")
WITH_SR_CLASS_SUFFIX <- ".sqanti3_with_sr_rescued_classification.txt"

# Snakemake build (README, "Running the workflow"): set CWOW_BUILD (e.g. chrYPARmasked_n276) before
# sourcing this file to read that build's outputs (results/<NN>_<step>/<build>/) and to write this
# script's outputs there too, so the earlier results in results/<NN>_<step>/ are never overwritten.
# Unset (default): the earlier, pre-Snakemake results, as before.
CWOW_BUILD <- Sys.getenv("CWOW_BUILD", "")
step_dir <- function(step) {
  if (nzchar(CWOW_BUILD)) file.path(RESULTS_DIR, step, CWOW_BUILD) else file.path(RESULTS_DIR, step)
}

# Results folder of each workflow step (same number as its scripts/ folder)
GRANDCANYON_DIR <- file.path(RESULTS_DIR, "02_grandcanyon_discovery")
# per-sample GrandCanyon outputs; in a build, its checked view (same layout)
PREMERGE_DIR <- if (nzchar(CWOW_BUILD)) step_dir("02_grandcanyon_discovery") else
  file.path(GRANDCANYON_DIR, "grandcanyon_results")
PREMERGE_QC_DIR <- step_dir("03_premerge_qc")
ISOMATCH_DIR <- step_dir("04_isomatch_merge")
POSTMERGE_QC_DIR <- step_dir("05_postmerge_qc")
COVARIATE_QC_DIR <- step_dir("06_covariate_and_filter_qc")
CURATION_DIR <- step_dir("07_reference_curation")
ISOQUANT_DIR <- step_dir("08_isoquant_discovery")
DTE_DTU_DIR <- step_dir("09_oarfish_DTE_DTU")

# Site-specific reference files (edit for your system; same files as scripts/cwow_config.sh)
GRCH38_DIR <- Sys.getenv("GRCH38_DIR", "/tgen_labs/jfryer/projects/references/human/GRCh38")
GENCODE_GTF <- file.path(GRCH38_DIR, "gencode.v38.annotation.gtf")
PRIMARY_FASTA <- file.path(GRCH38_DIR, "GRCh38.primary_assembly.genome.fa")

# 04 IsoMatch merge outputs
MERGE_DIR <- file.path(ISOMATCH_DIR, "02_out_CWOWSamplesCohort")
MERGED_GTF <- file.path(MERGE_DIR, "CWOWSamplesCohort.merged.gtf.gz")
TRACK <- file.path(MERGE_DIR, "CWOWSamplesCohort.track.tsv.gz")
MANIFEST <- file.path(ISOMATCH_DIR, "manifest_allSamples.txt")
# Unfiltered FL count matrix from 04_isomatch_merge/04_Scalable_PostMergeQC_with_sr.py (OUTPUT_TAG = "with_sr")
UNFILTERED_COUNTS <- file.path(ISOMATCH_DIR, "03_qc_results_CWOWSamplesCohort_with_sr",
                               "with_sr_merged_raw_count_matrix_unfiltered.tsv")

# Cohort confidence filter outputs (04 step 4, 05_ConfidenceFilter.slurm; used by 05d/05e)
CONFIDENCE_FILTER_DIR <- file.path(ISOMATCH_DIR, "04_confidence_filter_with_sr_n276")
CONFIDENCE_FILTER_PREFIX <- "CWOW_with_sr_n276"
# e.g. confidence_filter_file("confidence_filtered.counts.tsv.gz"),
#      confidence_filter_file("transcript_to_gene.tsv.gz"),
#      confidence_filter_file("confidence_filtered.gtf.gz", scenario = "fl5_s5")
confidence_filter_file <- function(type, scenario = "fl3_s3") {
  file.path(CONFIDENCE_FILTER_DIR, scenario, paste0(CONFIDENCE_FILTER_PREFIX, ".", type))
}

# 07 reference curation (scripts/07_reference_curation; see its README).
# CURATION_DIR holds the data folders (01_par_resolution ... 06_oarfish_pilot); figures go to figures/.
CURATION_RESULTS <- file.path(CURATION_DIR, "figures")
# Augmented per-donor metadata written by 06a (RIN, sex, group, PMI, total_FL)
AUGMENTED_METADATA <- file.path(COVARIATE_QC_DIR, paste0("06a_QC_technical_RIN_normalization_CCA_", RUN_TAG),
                                "CWOW_n276_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv")
# Candidate reference files, e.g. candidate_file("permissive", "transcript_to_gene.tsv.gz").
# Built by 07 step 08 with structural filter rules v1.1 (CAND_DIR in 07 config.sh);
# the superseded v1.0 build is kept in 05_candidates/.
CANDIDATE_DIR <- file.path(CURATION_DIR, "05_candidates_v1.1")
candidate_file <- function(candidate, type) {
  file.path(CANDIDATE_DIR, candidate,
            paste0(CONFIDENCE_FILTER_PREFIX, ".", candidate, ".", type))
}

# Merged samples = merge manifest. Step 04 already requires it to equal the cohort
# list minus skipped_samples.tsv, and to match the tracking file and count matrix.
if (file.exists(MANIFEST)) {
  EXPECTED_SAMPLE_IDS <- trimws(fread(MANIFEST, header = FALSE, sep = "\t")[[1L]])
  if (anyDuplicated(EXPECTED_SAMPLE_IDS)) stop("Duplicate sample IDs in ", MANIFEST)
} else {
  message("Merge manifest not found (run step 04 first); EXPECTED_SAMPLE_IDS is empty: ", MANIFEST)
  EXPECTED_SAMPLE_IDS <- character(0)
}
EXPECTED_SAMPLES <- length(EXPECTED_SAMPLE_IDS)

# Exact path of a sample's with_sr rescued SQANTI3 classification (same layout as step 04):
# <PREMERGE_DIR>/<project>/<project>/rna/isoforms/isoseq/<sample>/<sample><suffix>
with_sr_classification_path <- function(sample_id) {
  project <- sub("-.*$", "", sample_id)
  file.path(PREMERGE_DIR, project, project, "rna/isoforms/isoseq", sample_id,
            paste0(sample_id, WITH_SR_CLASS_SUFFIX))
}

# Oarfish quantification read by 09a / 09b.
# Default: the GrandCanyon Oarfish run, every donor against the whole IsoMatch merge
#   (CWOWSamplesCohort_merged) and GENCODE v38, in GrandCanyon layout:
#   <PREMERGE_DIR>/<project>/<project>/rna/quant/oarfish/<sample>/<sample>.<reference>.quant
#   09 keeps the moderate-confidence transcripts (step 04, fl3_s3).
# Snakemake build (CWOW_BUILD set): the build's Oarfish run (rules oarfish_index, oarfish_quant),
#   every donor against its sex-matched index of the step-07 candidate (XX: without chrY):
#   <DTE_DTU_DIR>/01_oarfish_quant/<candidate>/<sample>/<sample>.<candidate>.quant
#   09 keeps the candidate's transcripts; a transcript absent from a donor's index counts 0.
#   The build has no GENCODE quantification, so 09a's GENCODE arm finds no files and is skipped.
OARFISH_GENCODE_REF <- "gencode_v38_annotation"
if (nzchar(CWOW_BUILD)) {
  OARFISH_CANDIDATE <- "permissive"   # = quantification: candidate, in config/config.yaml
  OARFISH_ISOMATCH_REF <- OARFISH_CANDIDATE
  OARFISH_TRANSCRIPT_MAP <- candidate_file(OARFISH_CANDIDATE, "transcript_to_gene.tsv.gz")
  OARFISH_REFERENCE_FILE <- OARFISH_TRANSCRIPT_MAP   # quants must be newer (made from this candidate)
  OARFISH_ISOMATCH_LABEL <- "IsoMatch_candidate"
} else {
  OARFISH_ISOMATCH_REF <- "CWOWSamplesCohort_merged"   # Oarfish reference = IsoMatch merge
  OARFISH_TRANSCRIPT_MAP <- confidence_filter_file("transcript_to_gene.tsv.gz")
  OARFISH_REFERENCE_FILE <- MERGED_GTF
  OARFISH_ISOMATCH_LABEL <- "IsoMatch_moderate"
}
oarfish_quant_path <- function(sample_id, reference_name = OARFISH_ISOMATCH_REF) {
  if (nzchar(CWOW_BUILD))
    return(file.path(DTE_DTU_DIR, "01_oarfish_quant", reference_name, sample_id,
                     paste0(sample_id, ".", reference_name, ".quant")))
  project <- sub("-.*$", "", sample_id)
  file.path(PREMERGE_DIR, project, project, "rna/quant/oarfish", sample_id,
            paste0(sample_id, ".", reference_name, ".quant"))
}

# One row per sample: quant path, size, modified time and status
# (ok / missing_or_empty / older_than_current_merged_GTF).
# IsoMatch transcript IDs (ISOMT_<n>) are reused between merges but denote
# different transcripts, so IsoMatch quants made before OARFISH_REFERENCE_FILE
# (the current merged GTF; in a build, the candidate made from the current merge)
# belong to an older reference and must not be used.
oarfish_quant_manifest <- function(reference_name = OARFISH_ISOMATCH_REF,
                                   sample_ids = EXPECTED_SAMPLE_IDS) {
  tab <- data.table(sample_id = sample_ids,
                    path = oarfish_quant_path(sample_ids, reference_name))
  info <- file.info(tab$path)
  tab[, `:=`(size = as.numeric(info$size), modified = info$mtime)]
  tab[, status := fifelse(is.na(size) | size == 0, "missing_or_empty", "ok")]
  if (identical(reference_name, OARFISH_ISOMATCH_REF)) {
    if (!file.exists(OARFISH_REFERENCE_FILE)) stop("Missing current Oarfish reference: ", OARFISH_REFERENCE_FILE)
    merged_time <- file.info(OARFISH_REFERENCE_FILE)$mtime
    tab[status == "ok" & modified < merged_time, status := "older_than_current_merged_GTF"]
  }
  tab[]
}

# ============================================================
# Differential analysis (09b DTE, 09c satuRn DTU) and downstream 10/11 outputs
# ============================================================
# Each 09b run writes an immutable DTE_ROOT/snapshot_<time>/ folder. 10/11 DTE
# outputs are written INSIDE that snapshot (DTE_with_gene_names/, DTE_Figures/,
# ...) so results from different runs can never mix. 09c writes DTU_DIR and
# records the DTE snapshot it used in DTU_DIR/DTE_snapshot_used.txt.
DTE_ROOT <- file.path(DTE_DTU_DIR, paste0("09b_DTE_Oarfish_IsoMatchMerge_", RUN_TAG))
DTU_DIR <- file.path(DTE_DTU_DIR, paste0("09c_DTU_satuRn_pairwise_prop01_gene5_samples10_", RUN_TAG))

# Pairwise disease contrasts (numerator, denominator), tested in 09b and 09c
DISEASE_COMPARISONS <- list(
  AD_vs_CONTROL     = c("AD", "CONTROL"),
  LBD_S_vs_CONTROL  = c("LBD_S", "CONTROL"),
  LBD_AS_vs_CONTROL = c("LBD_AS", "CONTROL"),
  LBD_ATS_vs_CONTROL = c("LBD_ATS", "CONTROL"),
  LBD_S_vs_AD       = c("LBD_S", "AD"),
  LBD_AS_vs_AD      = c("LBD_AS", "AD"),
  LBD_ATS_vs_AD     = c("LBD_ATS", "AD"),
  LBD_AS_vs_LBD_S   = c("LBD_AS", "LBD_S"),
  LBD_ATS_vs_LBD_S  = c("LBD_ATS", "LBD_S"),
  LBD_ATS_vs_LBD_AS = c("LBD_ATS", "LBD_AS")
)
TDP43_COMPARISON <- "TDP43_positive_vs_negative"
ALL_COMPARISONS <- c(names(DISEASE_COMPARISONS), TDP43_COMPARISON)
DISEASE_VS_CONTROL <- grep("_vs_CONTROL$", names(DISEASE_COMPARISONS), value = TRUE)

# Display label for a comparison name, e.g. "LBD(S) vs Control", "TDP-43 + vs -"
comparison_label <- function(nm) {
  out <- vapply(nm, function(x) {
    if (x == TDP43_COMPARISON) return("TDP-43 + vs -")
    p <- DISEASE_COMPARISONS[[x]]
    if (is.null(p)) return(x)
    paste(group_labels[p[1]], "vs", group_labels[p[2]])
  }, character(1))
  unname(out)
}
comparison_factor <- function(nm) {
  factor(comparison_label(nm), levels = comparison_label(ALL_COMPARISONS))
}

# DTE snapshot folder. snapshot = NULL picks the newest snapshot in DTE_ROOT
# that contains all 'required' files (default: a finished 09b run); otherwise
# the given folder (full path or "snapshot_<time>") is checked and returned.
DTE_COMPLETE_FILES <- c("DTE_all_comparisons_summary.tsv", "disease_model_metadata.tsv",
                        "globally_retained_transcripts.tsv.gz", "quant_manifest.tsv")
dte_snapshot <- function(snapshot = NULL, required = DTE_COMPLETE_FILES) {
  if (is.null(snapshot)) {
    snaps <- sort(list.files(DTE_ROOT, pattern = "^snapshot_", full.names = TRUE),
                  decreasing = TRUE)
    snaps <- snaps[vapply(snaps, function(d) all(file.exists(file.path(d, required))),
                          logical(1))]
    if (!length(snaps)) stop("No complete DTE snapshot in ", DTE_ROOT,
                             "; run 09_oarfish_DTE_DTU/09b_DTE_Oarfish_IsoMatchMerge.R first")
    return(snaps[1])
  }
  if (!grepl("/", snapshot)) snapshot <- file.path(DTE_ROOT, snapshot)
  miss <- required[!file.exists(file.path(snapshot, required))]
  if (length(miss)) stop("DTE snapshot ", snapshot, " is missing: ", paste(miss, collapse = ", "))
  snapshot
}

# DTE snapshot that the current 09c satuRn results were built from. The file
# records an absolute path; if the repository has moved, the same snapshot
# folder name is looked up in DTE_ROOT.
dtu_dte_snapshot <- function() {
  f <- file.path(DTU_DIR, "DTE_snapshot_used.txt")
  if (!file.exists(f)) stop("Missing ", f, "; run 09_oarfish_DTE_DTU/09c_DTU_satuRn_Oarfish_IsoMatchMerge.R")
  s <- readLines(f, n = 1L)
  if (!dir.exists(s)) s <- file.path(DTE_ROOT, basename(s))
  if (!dir.exists(s)) stop("DTE snapshot used by DTU no longer exists: ", s)
  s
}

# ============================================================
# Neuropathological groups: codes, display labels, colors
# ============================================================

# Internal codes (metadata 'group' column) in plotting order
group_levels <- c("CONTROL", "AD", "LBD_S", "LBD_AS", "LBD_ATS")

# Display labels for manuscript figures
group_labels <- c(
  CONTROL = "Control",
  AD      = "AD(AT)",
  LBD_S   = "LBD(S)",
  LBD_AS  = "LBD(AS)",
  LBD_ATS = "LBD(ATS)"
)

# Group colors keyed by code
group_colors <- c(
  CONTROL = "#377EB8",
  AD      = "#E41A1C",
  LBD_S   = "#6A3D9A",
  LBD_AS  = "#9E9AC8",
  LBD_ATS = "#636363"
)

# Same colors keyed by display label
group_label_colors <- setNames(unname(group_colors), unname(group_labels))

# Convert any group spelling (CONTROL, Control, AD, AD_AT, AD(AT), LBD-S,
# LBD(S), ...) to a factor of display labels in plotting order.
as_group_factor <- function(x) {
  key <- toupper(trimws(as.character(x)))
  key <- gsub("[()]", "", key)
  key <- gsub("[- ]", "_", key)
  key <- sub("^(LBD)(S|AS|ATS)$", "\\1_\\2", key)
  key[key %in% c("AD_AT", "ADAT")] <- "AD"
  key[key == "CTRL"] <- "CONTROL"
  bad <- unique(x[!is.na(x) & !key %in% group_levels])
  if (length(bad)) stop("Unrecognized group labels: ", paste(bad, collapse = ", "))
  factor(unname(group_labels[key]), levels = unname(group_labels))
}

# Scales accept either codes or display labels in the data
scale_fill_group <- function(...) {
  scale_fill_manual(values = c(group_label_colors, group_colors), ...)
}
scale_color_group <- function(...) {
  scale_color_manual(values = c(group_label_colors, group_colors), ...)
}

# ============================================================
# Sex
# ============================================================

sex_colors <- c(
  Female = "#7B3294", Male = "#E69F00",
  XX     = "#7B3294", XY   = "#E69F00"
)
scale_fill_sex <- function(...) scale_fill_manual(values = sex_colors, ...)
scale_color_sex <- function(...) scale_color_manual(values = sex_colors, ...)

# ============================================================
# SQANTI3 structural categories
# ============================================================

category_levels <- c(
  "FSM", "ISM", "NIC", "NNC", "Fusion", "Genic", "Genic intron",
  "Antisense", "Intergenic", "More junctions", "Other"
)

category_colors <- c(
  "FSM"            = "#4F83B6",
  "ISM"            = "#E99545",
  "NIC"            = "#F5C342",
  "NNC"            = "#9D9FA1",
  "Fusion"         = "#75B1D0",
  "Genic"          = "#79AA5B",
  "Genic intron"   = "#B99A73",
  "Antisense"      = "#29496C",
  "Intergenic"     = "#963B20",
  "More junctions" = "#C65C91",
  "Other"          = "#B8B8B8"
)

scale_fill_category <- function(name = "Structural category", ...) {
  # Legend shows only categories present in the data, in standard order
  scale_fill_manual(values = category_colors, breaks = category_levels,
                    drop = TRUE, name = name, ...)
}
scale_color_category <- function(name = "Structural category", ...) {
  scale_color_manual(values = category_colors, breaks = category_levels,
                     drop = TRUE, name = name, ...)
}

# SQANTI3 / IsoMatch category labels (full-splice_match, novel_in_catalog, ...)
# to the short labels above, as a factor in standard order
as_category_factor <- function(x) {
  key <- tolower(gsub("[ _]", "-", trimws(as.character(x))))
  out <- fcase(key %in% c("full-splice-match", "fsm"), "FSM",
               key %in% c("incomplete-splice-match", "ism"), "ISM",
               key %in% c("novel-in-catalog", "nic"), "NIC",
               key %in% c("novel-not-in-catalog", "nnc"), "NNC",
               key == "fusion", "Fusion",
               key == "genic", "Genic",
               key %in% c("genic-intron", "genic-intronic"), "Genic intron",
               key == "antisense", "Antisense",
               key == "intergenic", "Intergenic",
               key %in% c("morejunctions", "more-junctions"), "More junctions",
               default = "Other")
  factor(out, levels = category_levels)
}

# ============================================================
# 07 cohort confidence scenarios and candidate references
# ============================================================

# min FL reads per donor : min donors (same order in every table and figure)
scenario_levels <- c("unfiltered", "fl2_s2", "fl3_s3", "fl5_s5", "fl3_s10", "fl5_s10", "fl10_s10")
scenario_labels <- c(unfiltered = "Unfiltered", fl2_s2 = "2 FL x 2", fl3_s3 = "3 FL x 3",
                     fl5_s5 = "5 FL x 5", fl3_s10 = "3 FL x 10", fl5_s10 = "5 FL x 10",
                     fl10_s10 = "10 FL x 10")
scenario_colors <- c("Unfiltered" = "#BDBDBD", "2 FL x 2" = "#C6DBEF", "3 FL x 3" = "#6BAED6",
                     "5 FL x 5" = "#2171B5", "3 FL x 10" = "#FDAE6B", "5 FL x 10" = "#E6550D",
                     "10 FL x 10" = "#08306B")
as_scenario_factor <- function(x) {
  bad <- setdiff(unique(as.character(x)), names(scenario_labels))
  if (length(bad)) stop("Unknown scenario: ", paste(bad, collapse = ", "))
  factor(unname(scenario_labels[as.character(x)]), levels = unname(scenario_labels))
}
scale_fill_scenario <- function(name = "Scenario", ...) scale_fill_manual(values = scenario_colors, name = name, ...)
scale_color_scenario <- function(name = "Scenario", ...) scale_color_manual(values = scenario_colors, name = name, ...)

candidate_levels <- c("permissive", "moderate", "stringent")
candidate_labels <- c(permissive = "Permissive (3x3)", moderate = "Moderate (5x5)",
                      stringent = "Stringent (10x10)")
candidate_colors <- setNames(c("#6BAED6", "#2171B5", "#08306B"), unname(candidate_labels))
as_candidate_factor <- function(x) {
  factor(unname(candidate_labels[as.character(x)]), levels = unname(candidate_labels))
}
scale_fill_candidate <- function(name = "Reference", ...) scale_fill_manual(values = candidate_colors, name = name, ...)
scale_color_candidate <- function(name = "Reference", ...) scale_color_manual(values = candidate_colors, name = name, ...)

# Per-donor metadata for 07 figures: sample_id, NPID, group, sex, RIN, PMI, total_FL
read_cwow_metadata <- function(path = AUGMENTED_METADATA) {
  m <- fread(path)
  need <- c("sample_id", "NPID", "group", "sex", "RIN", "PMI", "total_FL")
  miss <- setdiff(need, names(m))
  if (length(miss)) stop("Metadata lacks: ", paste(miss, collapse = ", "))
  m <- m[, ..need]
  m[, sex := tools::toTitleCase(tolower(trimws(sex)))]
  if (anyDuplicated(m$NPID)) stop("Duplicate NPID in metadata")
  m[]
}

# ============================================================
# Differential results (up / down / not significant)
# ============================================================

up_color   <- "#B2182B"
down_color <- "#2166AC"
ns_color   <- "grey75"

# ============================================================
# Geometry defaults
# ============================================================

point_size  <- 0.7
point_alpha <- 0.8
box_width   <- 0.65
line_width  <- 0.4

# ============================================================
# Theme
# ============================================================

# Base manuscript theme: theme_bw, light major grid, compact margins,
# plain (non-bold) titles at the base font size.
theme_cwow <- function(base_size = font_size, legend_position = "bottom") {
  theme_bw(base_size = base_size) +
    theme(
      axis.title = element_text(size = base_size),
      axis.title.x = element_text(margin = margin(t = 2)),
      axis.title.y = element_text(margin = margin(r = 2)),
      axis.text = element_text(size = base_size),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
      plot.title = element_text(size = base_size, hjust = 0,
                                margin = margin(b = 2)),
      plot.title.position = "plot",
      # No subtitles: details belong in the figure legend
      plot.subtitle = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey70",
                                       linewidth = 0.25),
      strip.text = element_text(size = base_size, margin = margin(2, 2, 2, 2)),
      legend.position = legend_position,
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size - 1,
                                 margin = margin(l = 1, r = 4)),
      legend.key.size = unit(0.25, "cm"),
      legend.key.spacing.x = unit(1, "pt"),
      legend.key.spacing.y = unit(1, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(2, "pt"),
      plot.margin = margin(2, 3, 2, 3)
    )
}

# Rotated x-axis labels (e.g. many categories)
theme_rotate_x <- function(angle = 35) {
  theme(axis.text.x = element_text(angle = angle, hjust = 1, vjust = 1))
}

# Hide x-axis text/ticks (e.g. one bar per sample)
theme_blank_x <- function() {
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid.major.x = element_blank())
}

# Shrink legend keys and text on an existing plot
add_small_legend <- function(plot, pointSize = 3, textSize = font_size - 1,
                             spaceLegend = 0.5, position = "right") {
  plot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.title = element_text(size = textSize),
          legend.position = position,
          legend.text = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

# ============================================================
# Reusable plot builders
# ============================================================

# Per-individual values by group: group-colored boxplot with jittered points.
# data must contain a 'group' column (codes or display labels).
# facet: optional column name for facet_wrap (free y scales).
make_group_boxplot <- function(data, y, y_label, facet = NULL, ncol = NULL,
                               y_labels = label_comma(), title = NULL,
                               show_points = TRUE) {
  data <- as.data.frame(data)
  data$group <- as_group_factor(data$group)
  p <- ggplot(data, aes(x = group, y = .data[[y]])) +
    geom_boxplot(aes(fill = group), width = box_width, outlier.shape = NA,
                 linewidth = 0.3, alpha = 0.6)
  if (show_points) {
    p <- p + geom_jitter(aes(color = group), width = 0.15, height = 0,
                         size = point_size, alpha = point_alpha)
  }
  if (show_points) p <- p + scale_color_group()
  p <- p +
    scale_fill_group() +
    scale_y_continuous(labels = y_labels) +
    labs(x = NULL, y = y_label, title = title) +
    theme_cwow() +
    theme(legend.position = "none")
  if (!is.null(facet)) {
    p <- p + facet_wrap(facet, scales = "free_y", ncol = ncol,
                        labeller = label_wrap_gen(width = 22))
  }
  p
}

# ============================================================
# Saving
# ============================================================

# Writes <stem>.pdf (vector, for panel assembly) into out_dir.
# Keep panels small; sizes in inches:
#   single panel 2.5-3.5 wide x 2-2.5 high; full-width panel <= 7.2 wide.
# png = TRUE also writes a <stem>.png preview.
save_plot <- function(plot, stem, width = 3, height = 2.3, png = FALSE,
                      out_dir = get("OUT", envir = parent.frame())) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_device <- if (capabilities("cairo")) cairo_pdf else "pdf"
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), plot, width = width,
         height = height, bg = "white", device = pdf_device, limitsize = FALSE)
  if (png) {
    ggsave(file.path(out_dir, paste0(stem, ".png")), plot, width = width,
           height = height, dpi = dpi, bg = "white", limitsize = FALSE)
  }
  message("Saved: ", stem)
  invisible(plot)
}

# ============================================================
# Figure assembly helpers (require cowplot and ggpubr)
# ============================================================

# Panel titles are drawn as each panel's own ggplot title, so ggplot reserves
# exactly the height the title needs. The bold panel letter sits at the
# top-left, level with the first title line.

panel_letter_size <- 9
# Left indent of the title, leaving room for the panel letter
title_indent_pt <- 10
# White space above the panel letters and below each row (points)
row_top_pad_pt <- 4
row_gap_pt <- 2

add_panel_title <- function(plot, title) {
  if (is.null(plot)) {
    plot <- ggplot() + theme_void()
  } else if (!inherits(plot, "ggplot")) {
    plot <- cowplot::ggdraw(plot)   # e.g. ggarrange / grob objects
  }
  plot +
    labs(title = title) +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(
        size = font_size,
        hjust = 0,
        lineheight = 1.1,
        margin = margin(t = 0, b = 2, l = title_indent_pt)
      )
    )
}

add_panel_letters <- function(plot, letters, widths) {
  positions <- c(0, head(cumsum(widths), -1)) / sum(widths)
  result <- cowplot::ggdraw(plot)
  for (i in seq_along(letters)) {
    result <- result +
      cowplot::draw_label(
        letters[i],
        x = positions[i] + 0.003,
        y = 1,
        hjust = 0,
        vjust = 1,
        fontface = "bold",
        size = panel_letter_size
      )
  }
  # Padding is outside the letters' coordinate space, so letters are never clipped
  result + theme(plot.margin = margin(t = row_top_pad_pt, r = 0,
                                      b = row_gap_pt, l = 0))
}

# Generic row: any number of panels, each with its own title
make_panel_row <- function(titles, plots, letters, widths = rep(1, length(plots))) {
  stopifnot(length(titles) == length(plots),
            length(letters) == length(plots),
            length(widths) == length(plots))
  panels <- Map(add_panel_title, plots, titles)
  row <- ggpubr::ggarrange(plotlist = panels, ncol = length(panels),
                           widths = widths)
  add_panel_letters(row, letters, widths)
}

make_row_2c <- function(title_left, title_right, plot_left, plot_right,
                        letters, widths = c(1, 1)) {
  make_panel_row(list(title_left, title_right),
                 list(plot_left, plot_right), letters, widths)
}

make_row_3c <- function(title_left, title_middle, title_right,
                        plot_left, plot_middle, plot_right,
                        letters, widths = c(1, 1, 1)) {
  make_panel_row(list(title_left, title_middle, title_right),
                 list(plot_left, plot_middle, plot_right), letters, widths)
}
