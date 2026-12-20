
# ============================================================
# TDP-43 STATUS BY NEUROPATHOLOGICAL GROUP
# Final 276-individual PacBio Kinnex cohort
# (all samples processed with SQANTI3 + short-read support, "with_sr")
#
# Outputs:
#   - TDP-43 positivity dot plot (small PDF panel)
#   - TDP-43 status stacked bar plot (small PDF panel)
#   - Group summary table (CSV)
#   - Sample-level TDP-43 metadata (CSV)
#
# Run directly in Posit Workbench / RStudio
# ============================================================

library(data.table)
library(ggplot2)
library(scales)

# ------------------------------------------------------------
# 1. INPUT AND OUTPUT PATHS
# ------------------------------------------------------------

ROOT <- here::here()   # repository root (contains isoform_CWOW.Rproj)

METADATA_FILE <- file.path(
  ROOT,
  "metadata",
  "CWOW_full_long_read_cohort_n276.csv"
)

# Per-sample SQANTI3 with_sr outputs; used to confirm cohort membership
SQANTI_DIR <- file.path(ROOT, "results", "02_grandcanyon_discovery", "grandcanyon_results")

EXPECTED_N <- 276L

OUT <- file.path(
  ROOT,
  "results",
  "03_premerge_qc",
  "03b_cohort_demographics_n276",
  "TDP43_plots"
)

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. FIGURE SETTINGS
# ------------------------------------------------------------

# Shared colors, group labels (Control, AD(AT), LBD(S), LBD(AS), LBD(ATS)),
# theme_cwow() and save_plot(). Plots are small single-panel PDFs for
# multi-panel figure assembly: no subtitles, no figure numbers.
font_size <- 8
source(file.path(ROOT, "scripts", "cwow_plot_functions.R"))
text_size <- font_size / ggplot2::.pt   # geom_text size matching font_size

# Editable panel titles
DOT_PLOT_TITLE <- "TDP-43 positivity by group"
BAR_PLOT_TITLE <- "TDP-43 status by group"

# Group codes in plotting order (CONTROL, AD, LBD_S, LBD_AS, LBD_ATS)
group_order <- group_levels

# Color for TDP-43-negative segments
tdp_negative_color <- "grey88"

# ------------------------------------------------------------
# 3. READ AND STANDARDIZE METADATA
# ------------------------------------------------------------

meta <- fread(
  METADATA_FILE,
  check.names = FALSE
)

required_columns <- c(
  "Study-Subject-ID",
  "group",
  "TDP.43"
)

missing_columns <- setdiff(
  required_columns,
  names(meta)
)

if (length(missing_columns) > 0L) {
  stop(
    "Missing metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# Standardize sample identifiers
meta[, sample_id := paste0(
  "CWOW_",
  sub(
    "^CWOW_",
    "",
    trimws(as.character(`Study-Subject-ID`))
  )
)]

# Standardize neuropathological group names
meta[, group := gsub(
  "-",
  "_",
  toupper(trimws(as.character(group)))
)]

# Accept AD_AT as an alias of the metadata code AD
meta[group == "AD_AT", group := "AD"]

cat("\nGroups in original metadata:\n")
print(table(meta$group, useNA = "ifany"))

if (anyDuplicated(meta$sample_id)) {
  stop("Duplicate sample identifiers in metadata.")
}

# ------------------------------------------------------------
# 4. CONFIRM THE FINAL 276 INDIVIDUALS
# ------------------------------------------------------------

# The cohort is the n276 metadata. Every sample must have a
# SQANTI3 with_sr rescued classification file:
#   <SQANTI_DIR>/CWOW_NAxxxxx/CWOW_NAxxxxx/rna/isoforms/isoseq/
#     <sample_id>/<sample_id>.sqanti3_with_sr_rescued_classification.txt

if (nrow(meta) != EXPECTED_N) {
  stop(
    "Expected ", EXPECTED_N,
    " individuals in metadata; found ", nrow(meta)
  )
}

meta[, donor_dir := sub("-.*$", "", sample_id)]

meta[, with_sr_file := file.path(
  SQANTI_DIR, donor_dir, donor_dir,
  "rna", "isoforms", "isoseq", sample_id,
  paste0(sample_id, ".sqanti3_with_sr_rescued_classification.txt")
)]

missing_sr <- meta[!file.exists(with_sr_file), sample_id]

if (length(missing_sr) > 0L) {
  stop(
    "Missing SQANTI3 with_sr classifications for: ",
    paste(missing_sr, collapse = ", ")
  )
}

meta[, c("donor_dir", "with_sr_file") := NULL]

setorder(meta, sample_id)

# Validate group labels
unexpected_groups <- setdiff(
  unique(meta$group),
  group_order
)

if (length(unexpected_groups) > 0L) {
  stop(
    "Unexpected group labels: ",
    paste(unexpected_groups, collapse = ", ")
  )
}

meta[, group := factor(
  group,
  levels = group_order
)]

cat("\nFinal cohort group sizes:\n")
print(table(meta$group))

# ------------------------------------------------------------
# 5. STANDARDIZE TDP-43 STATUS
# ------------------------------------------------------------

# Original coding:
#   0 = TDP-43 negative
#   1 = TDP-43 positive
#   NA = missing / unclassified

meta[, TDP43_raw := trimws(
  as.character(`TDP.43`)
)]

meta[
  TDP43_raw %in% c("", "NA", "NaN", "NULL"),
  TDP43_raw := NA_character_
]

unexpected_tdp <- unique(
  meta[
    !is.na(TDP43_raw) &
      !TDP43_raw %in% c("0", "1"),
    TDP43_raw
  ]
)

if (length(unexpected_tdp) > 0L) {
  stop(
    "Unexpected TDP.43 values: ",
    paste(unexpected_tdp, collapse = ", ")
  )
}

meta[, TDP43_status := fifelse(
  TDP43_raw == "1",
  "TDP-43+",
  fifelse(
    TDP43_raw == "0",
    "TDP-43-",
    NA_character_
  )
)]

meta[, TDP43_status := factor(
  TDP43_status,
  levels = c("TDP-43-", "TDP-43+")
)]

cat("\nTDP-43 status by group:\n")
print(table(
  meta$group,
  meta$TDP43_status,
  useNA = "ifany"
))

# ------------------------------------------------------------
# 6. SUMMARIZE TDP-43 DISTRIBUTION
# ------------------------------------------------------------

summary <- meta[, .(
  N_total = .N,
  N_positive = sum(
    TDP43_status == "TDP-43+",
    na.rm = TRUE
  ),
  N_negative = sum(
    TDP43_status == "TDP-43-",
    na.rm = TRUE
  ),
  N_missing = sum(
    is.na(TDP43_status)
  )
), by = group]

summary[, N_assessed := N_positive + N_negative]

summary[, Percent_positive := fifelse(
  N_assessed > 0,
  100 * N_positive / N_assessed,
  NA_real_
)]

summary[, Percent_negative := fifelse(
  N_assessed > 0,
  100 * N_negative / N_assessed,
  NA_real_
)]

summary[, Label := paste0(
  N_positive,
  "/",
  N_assessed
)]

setcolorder(
  summary,
  c(
    "group",
    "N_total",
    "N_assessed",
    "N_positive",
    "N_negative",
    "N_missing",
    "Percent_positive",
    "Percent_negative",
    "Label"
  )
)

setorder(summary, group)

cat("\nTDP-43 summary:\n")
print(summary)

cat("\nTotal individuals:", nrow(meta), "\n")
cat("TDP-43 assessed:", sum(summary$N_assessed), "\n")
cat("TDP-43 missing:", sum(summary$N_missing), "\n")

# Export summary table
fwrite(
  summary,
  file.path(
    OUT,
    "Table_TDP43_by_neuropathology.csv"
  )
)

# Export sample-level classifications
fwrite(
  meta[, .(
    sample_id,
    group,
    TDP43_raw,
    TDP43_status
  )],
  file.path(
    OUT,
    "TDP43_final_cohort_n276.csv"
  )
)

# ------------------------------------------------------------
# 7. PLOT: TDP-43 POSITIVITY DOT PLOT
# ------------------------------------------------------------

# Color represents neuropathological group.
# Labels represent N positive / N assessed.
# Legend text: TDP-43-positive individuals as a percentage of those with a
# TDP-43 classification; missing classifications excluded.

y_max <- max(
  15,
  max(summary$Percent_positive, na.rm = TRUE) * 1.25
)

p_dot <- ggplot(
  summary,
  aes(x = group, y = Percent_positive, color = group)
) +
  geom_segment(
    aes(xend = group, y = 0, yend = Percent_positive),
    linewidth = line_width,
    alpha = 0.6
  ) +
  geom_point(size = 2) +
  geom_text(
    aes(label = Label),
    color = "black",
    vjust = -1,
    size = text_size
  ) +
  scale_color_group() +
  scale_x_discrete(labels = group_labels) +
  scale_y_continuous(
    limits = c(0, y_max),
    labels = label_percent(scale = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = DOT_PLOT_TITLE,
    x = NULL,
    y = "TDP-43-positive individuals (%)"
  ) +
  theme_cwow() +
  theme(legend.position = "none")

print(p_dot)

save_plot(p_dot, "TDP43_positive_percentage_by_group",
          width = 3.2, height = 2.3)

# ------------------------------------------------------------
# 8. PLOT: STACKED BAR PLOT OF TDP-43 STATUS
# ------------------------------------------------------------

# TDP-43-positive segments use each group's assigned color.
# TDP-43-negative segments use light gray.
# Legend text: colored = TDP-43 positive; gray = TDP-43 negative;
# missing classifications excluded.

plot_data <- melt(
  summary,
  id.vars = c("group", "N_total", "N_assessed", "N_missing"),
  measure.vars = c("N_negative", "N_positive"),
  variable.name = "Status",
  value.name = "N"
)

plot_data[, Status := factor(
  Status,
  levels = c("N_negative", "N_positive"),
  labels = c("TDP-43-", "TDP-43+")
)]

plot_data[, fill_color := fifelse(
  Status == "TDP-43+",
  unname(group_colors[as.character(group)]),
  tdp_negative_color
)]

plot_data[, Count_label := fifelse(N > 0, as.character(N), "")]

p_bar <- ggplot(
  plot_data,
  aes(x = group, y = N, fill = fill_color, group = Status)
) +
  geom_col(
    width = 0.7,
    color = "white",
    linewidth = 0.25,
    position = position_stack()
  ) +
  geom_text(
    aes(label = Count_label),
    position = position_stack(vjust = 0.5),
    size = text_size,
    color = "black"
  ) +
  scale_fill_identity() +
  scale_x_discrete(labels = group_labels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    title = BAR_PLOT_TITLE,
    x = NULL,
    y = "Number of individuals"
  ) +
  theme_cwow()

print(p_bar)

save_plot(p_bar, "TDP43_counts_by_group", width = 3.2, height = 2.3)

# ------------------------------------------------------------
# 9. COMPLETE
# ------------------------------------------------------------

cat("\n====================================\n")
cat("TDP-43 plots completed.\n")
cat("Output directory:\n")
cat(OUT, "\n")
cat("====================================\n")
