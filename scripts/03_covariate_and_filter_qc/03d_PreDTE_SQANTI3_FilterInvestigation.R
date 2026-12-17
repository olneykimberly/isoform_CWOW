# CWOW: global FL support filter sensitivity (NO DESeq2 fitting)
# Source directly in Posit Workbench. Uses all with_sr (n = 276) count-matrix samples.
# For each threshold pair, count transcripts with >= min FL in >= min samples.
# Paths, cohort and plot style come from cwow_plot_functions.R.

source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
SCENARIO <- 'moderate'
COUNT_FILE <- confidence_filter_file('confidence_filtered.counts.tsv.gz', SCENARIO)
OUT <- file.path(RESULTS_DIR, paste0('Global_Filter_Sensitivity_', RUN_TAG), SCENARIO)
FL_CUTOFFS <- c(1L, 2L, 5L, 10L, 15L, 20L, 25L)
SAMPLE_CUTOFFS <- c(1L, 2L, 5L, 10L, 15L, 20L, 25L)
REFERENCE_FL <- 5L
REFERENCE_SAMPLES <- 10L
# This script reads the counts once, then calculates all 49 combinations efficiently.
# If memory is limited, set ROW_CHUNK_SIZE lower (e.g. 10000).
ROW_CHUNK_SIZE <- 25000L

if (!file.exists(COUNT_FILE)) stop('Missing counts: ', COUNT_FILE, '\nRun the with_sr cohort confidence filter first.')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(OUT, paste0('filter_sensitivity_', format(Sys.time(), '%Y%m%d_%H%M%S'), '.log'))
con <- file(LOG, open = 'wt')
logmsg <- function(...) {
  msg <- paste0(format(Sys.time(), '%Y-%m-%d %H:%M:%S'), ' | ', paste0(..., collapse = ''))
  message(msg)
  writeLines(msg, con)
  flush(con)
}
start <- Sys.time()
tryCatch({
  logmsg('Reading globally filtered count matrix: ', COUNT_FILE)
  dt <- fread(COUNT_FILE, check.names = FALSE, showProgress = TRUE)
  if (!'transcript_id' %in% names(dt)) stop('Expected transcript_id column')
  sample_cols <- setdiff(names(dt), 'transcript_id')
  if (!setequal(sample_cols, EXPECTED_SAMPLE_IDS))
    stop('Count samples (n = ', length(sample_cols), ') differ from the ', EXPECTED_SAMPLES,
         '-sample merge manifest; absent: ', paste(head(setdiff(EXPECTED_SAMPLE_IDS, sample_cols), 10), collapse = ', '))
  if (anyDuplicated(dt$transcript_id)) stop('Duplicate transcript IDs')
  n_tx <- nrow(dt)
  n_samples <- length(sample_cols)
  logmsg('Loaded ', format(n_tx, big.mark = ','), ' transcripts x ', n_samples, ' samples')
  # For each FL threshold, tally the distribution of how many samples meet that threshold.
  # A histogram of prevalence 0..n_samples is sufficient for all sample-count cutoffs.
  histograms <- matrix(0, nrow = length(FL_CUTOFFS), ncol = n_samples + 1L,
                       dimnames = list(as.character(FL_CUTOFFS), as.character(0:n_samples)))
  for (from in seq.int(1L, n_tx, by = ROW_CHUNK_SIZE)) {
    to <- min(n_tx, from + ROW_CHUNK_SIZE - 1L)
    chunk <- as.matrix(dt[from:to, ..sample_cols])
    if (!is.numeric(chunk) && !is.integer(chunk)) stop('Non-numeric counts in rows ', from, '-', to)
    if (anyNA(chunk) || any(chunk < 0)) stop('Invalid counts in rows ', from, '-', to)
    for (i in seq_along(FL_CUTOFFS)) {
      prevalence <- rowSums(chunk >= FL_CUTOFFS[i])
      histograms[i, ] <- histograms[i, ] + tabulate(prevalence + 1L, nbins = n_samples + 1L)
    }
    rm(chunk)
    if (from == 1L || to == n_tx || (ceiling(to / ROW_CHUNK_SIZE) %% 10L == 0L))
      logmsg('Processed ', format(to, big.mark = ','), '/', format(n_tx, big.mark = ','), ' transcripts')
  }
  rm(dt)
  invisible(gc())
  grid <- CJ(min_fl = FL_CUTOFFS, min_samples = SAMPLE_CUTOFFS)
  grid[, n_retained := vapply(seq_len(.N), function(k) {
    sum(histograms[as.character(min_fl[k]), (min_samples[k] + 1L):(n_samples + 1L)])
  }, numeric(1))]
  grid[, n_excluded := n_tx - n_retained]
  grid[, pct_retained := 100 * n_retained / n_tx]
  grid[, pct_excluded := 100 - pct_retained]
  grid[, reference := min_fl == REFERENCE_FL & min_samples == REFERENCE_SAMPLES]
  setorder(grid, min_fl, min_samples)
  fwrite(grid, file.path(OUT, 'global_filter_sensitivity_49_combinations.tsv'), sep = '\t')
  fwrite(data.table(min_fl = rep(FL_CUTOFFS, each = n_samples + 1L),
                    n_samples_meeting_FL = rep(0:n_samples, times = length(FL_CUTOFFS)),
                    n_transcripts = as.vector(t(histograms))),
         file.path(OUT, 'transcript_prevalence_histograms.tsv'), sep = '\t')
  ref <- grid[reference == TRUE]
  logmsg('Reference filter >=', REFERENCE_FL, ' FL in >=', REFERENCE_SAMPLES, ' samples: ',
         format(ref$n_retained, big.mark = ','), '/', format(n_tx, big.mark = ','),
         ' retained (', sprintf('%.2f', ref$pct_retained), '%)')
  fwrite(data.table(total_transcripts = n_tx, total_samples = n_samples,
                    reference_min_fl = REFERENCE_FL, reference_min_samples = REFERENCE_SAMPLES,
                    reference_retained = ref$n_retained, reference_pct_retained = ref$pct_retained),
         file.path(OUT, 'filter_sensitivity_summary.tsv'), sep = '\t')

  # Heatmap: labels show retained transcripts; black outline = reference filter
  # (>= REFERENCE_FL FL in >= REFERENCE_SAMPLES samples).
  plot_grid <- copy(grid)
  plot_grid[, fl_factor := factor(min_fl, levels = FL_CUTOFFS)]
  plot_grid[, sample_factor := factor(min_samples, levels = SAMPLE_CUTOFFS)]
  heat <- ggplot(plot_grid, aes(x = sample_factor, y = fl_factor, fill = pct_retained)) +
    geom_tile(color = 'white', linewidth = 0.3) +
    geom_text(aes(label = label_comma()(n_retained), color = n_retained < 200000),
              size = (font_size - 2.5) / .pt, show.legend = FALSE) +
    scale_color_manual(values = c('FALSE' = 'black', 'TRUE' = 'white')) +
    geom_tile(data = plot_grid[reference == TRUE], fill = NA, color = 'black', linewidth = 0.8) +
    scale_fill_viridis_c(name = 'Retained (%)', option = 'viridis', limits = c(0, 100)) +
    labs(title = paste0('FL filter sensitivity (', label_comma()(n_tx), ' transcripts, n = ', n_samples, ')'),
         x = 'Minimum samples', y = 'Minimum FL per sample') +
    theme_cwow(legend_position = 'right') + theme(panel.grid = element_blank())

  # Circle marks the reference filter
  curves <- ggplot(grid, aes(x = min_samples, y = n_retained, color = factor(min_fl), group = min_fl)) +
    geom_line(linewidth = line_width) + geom_point(size = point_size) +
    geom_point(data = grid[reference == TRUE], shape = 21, size = 2.5, stroke = 0.6,
               color = 'black', fill = NA, inherit.aes = FALSE,
               aes(x = min_samples, y = n_retained)) +
    scale_x_continuous(breaks = SAMPLE_CUTOFFS) +
    scale_y_continuous(labels = label_comma()) +
    scale_color_viridis_d(end = .9) +
    labs(title = 'Transcripts retained', x = 'Minimum samples', y = 'Transcripts retained', color = 'Min FL') +
    theme_cwow(legend_position = 'right')

  pct <- ggplot(grid, aes(x = min_samples, y = pct_retained, color = factor(min_fl), group = min_fl)) +
    geom_line(linewidth = line_width) + geom_point(size = point_size) +
    scale_x_continuous(breaks = SAMPLE_CUTOFFS) +
    scale_y_continuous(labels = function(x) paste0(x, '%'), limits = c(0, 100)) +
    scale_color_viridis_d(end = .9) +
    labs(title = 'Transcripts retained (%)', x = 'Minimum samples', y = 'Retained transcripts (%)', color = 'Min FL') +
    theme_cwow(legend_position = 'right')

  save_plot(heat, 'heatmap_counts', width = 4, height = 3)
  save_plot(curves, 'retention_curves_counts', width = 3.5, height = 2.5)
  save_plot(pct, 'retention_curves_percent', width = 3.5, height = 2.5)
  logmsg('Finished; elapsed minutes: ', round(as.numeric(difftime(Sys.time(), start, units = 'mins')), 2))
  logmsg('Results: ', OUT)
}, error = function(e) {
  logmsg('ERROR: ', conditionMessage(e))
  stop(e)
}, finally = {
  close(con)
})
