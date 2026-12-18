# CWOW 01c step 10: choose the Oarfish pilot donors (deterministic, reviewable).
# Source in Posit Workbench (or Rscript). Writes <CURATION_DIR>/06_oarfish_pilot/pilot_donors.tsv.
#
# Design: N_PILOT independent donors (unique NPIDs) with known RIN and PMI.
#   - one donor per neuropathological group x sex stratum (5 x 2 = 10 slots), plus extra slots
#     for the largest strata until N_PILOT is reached;
#   - within each stratum, the donor farthest (in RIN / log PMI / log depth quantile space)
#     from the donors already chosen is taken (greedy max-min), so the pilot spans the
#     cohort range of all three, extremes included.
# To use a hand-picked set instead, write pilot_donors_manual.tsv (column sample_id) in the
# same folder; it takes precedence. Every candidate reference uses the SAME donors.

source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
N_PILOT <- 12L
PILOT <- file.path(CURATION_DIR, '06_oarfish_pilot')
OUT <- file.path(CURATION_RESULTS, '04_oarfish_pilot')
dir.create(PILOT, recursive = TRUE, showWarnings = FALSE)

meta <- read_cwow_metadata()
meta <- meta[sample_id %in% EXPECTED_SAMPLE_IDS]
meta[, `:=`(log_depth = log10(total_FL), log_pmi = log10(PMI))]
manual <- file.path(PILOT, 'pilot_donors_manual.tsv')
if (file.exists(manual)) {
  ids <- fread(manual)$sample_id
  stopifnot(all(ids %in% meta$sample_id), !anyDuplicated(ids))
  pick <- meta[sample_id %in% ids][, selection := 'manual']
} else {
  elig <- meta[!is.na(RIN) & !is.na(PMI) & !is.na(total_FL)]
  strata <- elig[, .N, by = .(group, sex)][, group := factor(group, levels = group_levels)][order(group, sex)]
  if (nrow(strata) != 10L) stop('Expected 10 group x sex strata with complete RIN/PMI; found ', nrow(strata))
  extra <- N_PILOT - nrow(strata)
  slots <- rbind(strata[, .(group, sex)], strata[order(-N)][seq_len(extra), .(group, sex)])
  ecdf_rank <- function(x) ecdf(x)(x)
  elig[, `:=`(q_rin = ecdf_rank(RIN), q_pmi = ecdf_rank(log_pmi), q_depth = ecdf_rank(log_depth))]
  # Greedy max-min design in quantile space: the first slot takes the donor farthest from the
  # cohort centre; each later slot takes, within its stratum, the donor farthest from all
  # donors already chosen. This spreads the pilot across the full RIN / PMI / depth range.
  chosen <- elig[0]
  for (i in seq_len(nrow(slots))) {
    s <- slots[i]
    cand <- elig[group == as.character(s$group) & sex == s$sex & !sample_id %in% chosen$sample_id]
    ref <- if (nrow(chosen)) as.matrix(chosen[, .(q_rin, q_pmi, q_depth)]) else matrix(0.5, 1, 3)
    cm <- as.matrix(cand[, .(q_rin, q_pmi, q_depth)])
    d <- apply(cm, 1, function(v) min(sqrt(colSums((t(ref) - v)^2))))
    best <- cand[order(-d, sample_id)][1][, `:=`(slot = i, min_quantile_distance = max(d), selection = 'maximin')]
    chosen <- rbind(chosen, best, fill = TRUE)
  }
  pick <- chosen
}
stopifnot(!anyDuplicated(pick$NPID), nrow(pick) == N_PILOT || file.exists(manual))
cols <- intersect(c('slot', 'sample_id', 'NPID', 'group', 'sex', 'RIN', 'PMI', 'total_FL',
                    'q_rin', 'q_pmi', 'q_depth', 'min_quantile_distance', 'selection'), names(pick))
fwrite(pick[, ..cols], file.path(PILOT, 'pilot_donors.tsv'), sep = '\t')

# Coverage of the cohort range
rng <- function(x) sprintf('%.3g-%.3g', min(x, na.rm = TRUE), max(x, na.rm = TRUE))
cover <- data.table(variable = c('RIN', 'PMI', 'total_FL'),
                    cohort = c(rng(meta$RIN), rng(meta$PMI), rng(meta$total_FL)),
                    pilot = c(rng(pick$RIN), rng(pick$PMI), rng(pick$total_FL)))
fwrite(cover, file.path(PILOT, 'pilot_donor_coverage.tsv'), sep = '\t')
print(pick[, ..cols]); print(cover)
fwrite(pick[, .N, by = .(group, sex)], file.path(PILOT, 'pilot_donor_strata.tsv'), sep = '\t')

meta[, pilot := sample_id %in% pick$sample_id]
p <- ggplot(meta[!is.na(RIN)], aes(RIN, total_FL)) +
  geom_point(color = 'grey80', size = point_size) +
  geom_point(data = meta[pilot == TRUE], aes(color = group, shape = sex), size = 1.8) +
  scale_color_group(name = NULL) + scale_y_log10(labels = label_comma()) +
  labs(title = 'Oarfish pilot donors', x = 'RIN', y = 'FL reads (log)', shape = NULL) +
  theme_cwow(legend_position = 'right')
save_plot(p, 'pilot_donors_RIN_depth', width = 3.8, height = 2.6)
