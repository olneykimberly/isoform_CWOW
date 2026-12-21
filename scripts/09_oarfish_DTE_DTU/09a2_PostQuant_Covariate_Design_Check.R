# =============================================================================
# CWOW | Post-quantification covariate and design check (Oarfish counts, before 09b)
# Source directly in Posit Workbench. Read-only: no DESeq2 fit, 09b inputs untouched.
# Position: after full-cohort Oarfish quantification (workflow 'quantify' target),
#           BEFORE 09b_DTE_Oarfish_IsoMatchMerge.R.
# Why: 06a/06b chose covariates on the fl3_s3 FL matrix (before cohort SQANTI3 and
#   the structural filter). 09b fits Oarfish estimated counts of the curated 07
#   reference. This script repeats the 06a/06b checks on the counts 09b fits and
#   tests the 09b design  ~0 + group + Age + RIN + run_pair + sex:
#   (1) is run_pair still needed?  (2) does any PC still track a left-out variable?
# INPUTS: the same Oarfish quants, transcript whitelist and stale-quant check as 09b
#   (oarfish_quant_manifest()); 06a augmented metadata (RIN, SMRT read groups).
# FILTER: identical to 09b: candidate transcripts, then >= 5 estimated counts in
#   >= 10 quantified samples on UNROUNDED estimates; rounded once afterwards.
#   Metadata coding (group, sex XX/XY, workbook RIN, Age, run_pair) is 09b's.
# EXPRESSION SCALE: log2(size-factor-normalized count + 1); size factors as DESeq()
#   computes them in 09b (median ratio; poscounts only if ratio is impossible).
# The per-transcript F tests are linear models on that log scale: a fast screen
#   of the design, not a substitute for the DESeq2 negative binomial fit.
# OUTPUT: results/09_oarfish_DTE_DTU/09a2_PostQuant_Covariate_Design_Check_with_sr_n276/
#   Read 99_design_check_summary.txt first. No covariate is chosen automatically.
# =============================================================================
suppressPackageStartupMessages({ library(DESeq2); library(matrixStats) })
source(here::here('scripts', 'cwow_plot_functions.R'))

# ---------------------------- EDITABLE SETTINGS --------------------------
MAP_FILE <- OARFISH_TRANSCRIPT_MAP   # the 07 candidate's transcripts (as 09b)
METADATA_FILE <- file.path(COVARIATE_QC_DIR, paste0('06a_QC_technical_RIN_normalization_CCA_', RUN_TAG),
                           paste0('CWOW_n', EXPECTED_SAMPLES, '_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv'))
OUT <- file.path(DTE_DTU_DIR, paste0('09a2_PostQuant_Covariate_Design_Check_', RUN_TAG))
MIN_EST_COUNTS <- 5      # must equal 09b
MIN_SAMPLES <- 10L       # must equal 09b
TOP_VARIABLE <- 2000L    # PCA input (as 06a)
N_PCS <- 10L
FDR <- 0.05
CHUNK <- 20000L          # transcripts per block (variance, F tests)
RUN_VARPART <- TRUE
VARPART_TRANSCRIPTS <- 10000L
VARPART_CPUS <- 4L       # must not exceed CPUs allocated to this R session
MIN_SAMPLES_PER_RUN_PAIR <- 3L   # reporting flag only
# The filtered matrix is cached in OUT and reused while the quant files, the
# whitelist and the filter are unchanged. FALSE forces a re-read of every quant.
REUSE_MATRIX_CACHE <- TRUE
# -------------------------------------------------------------------------

for (p in c(MAP_FILE, METADATA_FILE)) if (!file.exists(p)) stop('Missing input: ', p,
  if (p == MAP_FILE) '\nRun the workflow through 07 build_candidates first.' else
    '\nRun 06a_PreDTE_covariate_assessment.R first.')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(OUT, paste0('design_check_', format(Sys.time(), '%Y%m%d_%H%M%S'), '.log'))
con <- file(LOG, 'wt')
log_msg <- function(...) {
  x <- paste0(format(Sys.time(), '%Y-%m-%d %H:%M:%S'), ' | ', paste0(..., collapse = ''))
  message(x); writeLines(x, con); flush(con)
}
write_tab <- function(x, name) fwrite(as.data.table(x), file.path(OUT, name), sep = '\t', na = 'NA')
fmt <- function(x) ifelse(is.na(x), 'NA', formatC(x, format = 'fg', digits = 3))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
annot_size <- (font_size - 2) / .pt

# ---------------------------------------------------------------------------
# 1. Metadata, coded exactly as in 09b
# ---------------------------------------------------------------------------
clean_pair <- function(x) {
  if (is.na(x) || !nzchar(trimws(x))) return(NA_character_)
  v <- trimws(strsplit(x, ';', fixed = TRUE)[[1]])
  v <- v[nzchar(v)]
  if (!length(v)) return(NA_character_)
  paste(sort(unique(v)), collapse = ';')
}
meta <- fread(METADATA_FILE, check.names = FALSE)
needed <- c('sample_id', 'group', 'sex', 'Age', 'RIN_workbook', 'all_pacbio_runs', 'all_smrt_labels',
            'TDP.43', 'PMI', 'Brain.wt', 'Braak.NFT', 'Thal.amyloid', 'Cing.LB')
if (!all(needed %in% names(meta))) stop('Missing metadata: ', paste(setdiff(needed, names(meta)), collapse = ', '))
meta[, sample_id := trimws(as.character(sample_id))]
meta[, group := gsub('-', '_', toupper(trimws(as.character(group))))]
meta[, sex := toupper(trimws(as.character(sex)))]
meta[sex == 'MALE', sex := 'XY']; meta[sex == 'FEMALE', sex := 'XX']
meta[, `:=`(Age = num(Age), RIN = num(RIN_workbook), TDP43 = num(`TDP.43`), PMI = num(PMI),
            Brain_weight = num(Brain.wt), Braak = num(Braak.NFT), Thal = num(Thal.amyloid),
            CingLB = num(Cing.LB))]
meta[, run_pair_original := vapply(as.character(all_pacbio_runs), clean_pair, character(1))]
meta[, smrt_pair_original := vapply(as.character(all_smrt_labels), clean_pair, character(1))]
# Same safe labels as 09b (RunPair_NN, sorted original keys)
keys <- sort(unique(na.omit(meta$run_pair_original)))
run_map <- data.table(run_pair_original = keys, run_pair = sprintf('RunPair_%02d', seq_along(keys)))
meta[run_map, on = 'run_pair_original', run_pair := i.run_pair]
skeys <- sort(unique(na.omit(meta$smrt_pair_original)))
meta[data.table(smrt_pair_original = skeys, smrt_pair = sprintf('SmrtPair_%02d', seq_along(skeys))),
     on = 'smrt_pair_original', smrt_pair := i.smrt_pair]
write_tab(run_map, '00_run_pair_safe_label_mapping.tsv')
if (anyDuplicated(meta$sample_id)) stop('Duplicate metadata IDs')
if (!setequal(meta$sample_id, EXPECTED_SAMPLE_IDS)) stop('06a metadata samples (n = ', nrow(meta),
  ') differ from the ', EXPECTED_SAMPLES, '-sample merge manifest; rerun 06a')
if (any(!meta$group %in% group_levels) || any(!meta$sex %in% c('XX', 'XY'))) stop('Invalid group/sex metadata')

# ---------------------------------------------------------------------------
# 2. Oarfish quants -> filtered estimated-count matrix (09b's reader and filter)
# ---------------------------------------------------------------------------
read_quant <- function(path) {
  h <- names(fread(path, nrows = 0, check.names = FALSE, showProgress = FALSE))
  id <- intersect(c('name', 'Name', 'target_id', 'target', 'transcript_id', 'transcript', 'tname'), h)[1]
  ct <- intersect(c('num_reads', 'NumReads', 'numReads', 'est_counts', 'est_count',
                    'estimated_counts', 'estimated_count', 'count', 'counts', 'read_count'), h)[1]
  if (is.na(id) || is.na(ct)) stop('Unexpected quant header in ', path, ': ', paste(h, collapse = ', '))
  q <- fread(path, select = c(id, ct), check.names = FALSE, showProgress = FALSE)
  setnames(q, c(id, ct), c('transcript_id', 'estimated_count'))
  q[, transcript_id := as.character(transcript_id)]
  q[, estimated_count := as.numeric(estimated_count)]
  if (anyNA(q$transcript_id) || anyDuplicated(q$transcript_id) ||
      anyNA(q$estimated_count) || any(!is.finite(q$estimated_count)) ||
      any(q$estimated_count < 0)) stop('Invalid Oarfish quantification: ', path)
  q
}
qman <- oarfish_quant_manifest(OARFISH_ISOMATCH_REF)
write_tab(qman, '01_quant_file_status.tsv')
log_msg('Quant status: ', paste(qman[, .N, by = status][, paste(status, N, sep = ':')], collapse = '; '))
qman <- qman[status == 'ok' & sample_id %in% meta$sample_id]
setorder(qman, sample_id)
if (!nrow(qman)) stop('No usable Oarfish quants for the current reference; see 01_quant_file_status.tsv')
if (nrow(qman) < EXPECTED_SAMPLES) log_msg('WARNING only ', nrow(qman), ' of ', EXPECTED_SAMPLES,
                                           ' samples quantified: results are preliminary')
CACHE <- file.path(OUT, 'retained_estimated_counts_cache.rds')
cache_key <- list(map = MAP_FILE, map_mtime = as.numeric(file.info(MAP_FILE)$mtime),
                  quants = as.data.frame(qman[, .(sample_id, path, size, modified = as.numeric(modified))]),
                  min_count = MIN_EST_COUNTS, min_samples = MIN_SAMPLES)
cached <- if (REUSE_MATRIX_CACHE && file.exists(CACHE)) readRDS(CACHE) else NULL
if (!is.null(cached) && isTRUE(all.equal(cached$key, cache_key))) {
  log_msg('Reusing cached filtered matrix: ', CACHE)
  est <- cached$est; filt <- cached$filter; sstats <- cached$sample_stats
} else {
  map <- fread(MAP_FILE, select = c('transcript_id', 'gene_id'))
  if (anyDuplicated(map$transcript_id) || anyNA(map$gene_id)) stop('Invalid transcript whitelist')
  n <- nrow(map); m <- nrow(qman)
  mat <- matrix(0, nrow = n, ncol = m, dimnames = list(map$transcript_id, qman$sample_id))
  sstats <- vector('list', m)
  for (j in seq_len(m)) {
    q <- tryCatch(read_quant(qman$path[j]), error = function(e)
      stop('Cannot read ', qman$sample_id[j], ': ', conditionMessage(e)))
    idx <- match(q$transcript_id, map$transcript_id); ok <- !is.na(idx)
    if (!any(ok)) stop('ZERO transcript IDs match the whitelist for ', qman$sample_id[j])
    mat[idx[ok], j] <- q$estimated_count[ok]
    sstats[[j]] <- data.table(sample_id = qman$sample_id[j], n_quant_transcripts = nrow(q),
                              n_whitelist_matched = sum(ok), sum_estimated_all = sum(q$estimated_count),
                              sum_estimated_whitelist = sum(q$estimated_count[ok]))
    if (j %% 25L == 0L || j == m) log_msg('Read quant ', j, '/', m)
    rm(q, idx, ok)
  }
  sstats <- rbindlist(sstats)
  # 09b: prevalence on unrounded estimates over ALL quantified samples
  present <- integer(n)
  for (j in seq_len(m)) present <- present + as.integer(mat[, j] >= MIN_EST_COUNTS)
  keep <- present >= MIN_SAMPLES
  est <- mat[keep, , drop = FALSE]; rm(mat, present); invisible(gc())
  filt <- data.table(n_samples_quantified = m, n_whitelist_transcripts = n, n_retained = sum(keep),
                     min_estimated_count = MIN_EST_COUNTS, min_samples = MIN_SAMPLES)
  tmp <- paste0(CACHE, '.writing')
  saveRDS(list(key = cache_key, est = est, filter = filt, sample_stats = sstats), tmp, compress = FALSE)
  if (!file.rename(tmp, CACHE)) stop('Cannot finalize ', CACHE)
}
write_tab(sstats, '02_per_sample_quantification_summary.tsv')
write_tab(filt, '03_global_filter_summary.tsv')
log_msg('Retained ', filt$n_retained, ' / ', filt$n_whitelist_transcripts, ' transcripts (>= ',
        MIN_EST_COUNTS, ' in >= ', MIN_SAMPLES, ' of ', filt$n_samples_quantified, ' samples)')
if (filt$n_retained < 100L) stop('Too few transcripts retained')
if (any(est > .Machine$integer.max)) stop('Estimated count exceeds R integer limit')
cnt <- round(est); storage.mode(cnt) <- 'integer'; rm(est); invisible(gc())

# Model samples: complete Age, RIN and run_pair (as 09b). Everything below uses them.
meta <- meta[match(colnames(cnt), sample_id)]
model_ix <- which(!is.na(meta$Age) & !is.na(meta$RIN) & !is.na(meta$run_pair))
write_tab(meta[-model_ix, .(sample_id, group, Age, RIN, run_pair)], '04_excluded_missing_model_covariates.tsv')
md <- meta[model_ix]
cnt <- cnt[, model_ix, drop = FALSE]
stopifnot(identical(colnames(cnt), md$sample_id))
md[, group := factor(group, levels = group_levels)]
md[, group_label := as_group_factor(group)]
md[, sex := droplevels(factor(sex))]
md[, run_pair := droplevels(factor(run_pair))]
md[, smrt_pair := droplevels(factor(smrt_pair))]
md[, Age_centered := (Age - mean(Age)) / 10]   # 09b: decades, centered
md[, RIN_centered := RIN - mean(RIN)]          # 09b centers RIN in place
log_msg('Model samples: ', nrow(md), ' | ', paste(names(table(md$group)), table(md$group), collapse = ', '))

# ---------------------------------------------------------------------------
# 3. Normalization and sample QC (06a)
# ---------------------------------------------------------------------------
sf_ratio <- tryCatch(estimateSizeFactorsForMatrix(cnt, type = 'ratio'), error = function(e) {
  log_msg('WARNING ratio size factors impossible (', conditionMessage(e), '); 09b DESeq() would fail too')
  NULL })
sf_pos <- estimateSizeFactorsForMatrix(cnt, type = 'poscounts')
sf <- unname(if (!is.null(sf_ratio)) sf_ratio else sf_pos)
md[, `:=`(library_size = colSums(cnt), detected = colSums(cnt > 0L), size_factor = sf)]
md[, `:=`(log10_library = log10(library_size), log2_size_factor = log2(size_factor))]
size_dt <- md[, .(sample_id, group, sex, RIN, library_size, detected, size_factor_used = size_factor,
                  size_factor_poscounts = unname(sf_pos))]
if (!is.null(sf_ratio)) size_dt[, size_factor_ratio := unname(sf_ratio)]
write_tab(size_dt, '05_size_factors_and_library_size.tsv')
z <- copy(md)
for (k in c('library_size', 'size_factor')) {
  v <- log10(z[[k]]); s <- mad(v)
  z[, paste0('Z_', k) := if (is.finite(s) && s > 0) abs(v - median(v)) / s else 0]
}
z[, outlier := pmax(Z_library_size, Z_size_factor) >= 3.5]
write_tab(z[outlier == TRUE, .(sample_id, group, library_size, size_factor, Z_library_size, Z_size_factor)],
          '05_size_factor_outliers.tsv')
p <- ggplot(z, aes(library_size, size_factor, color = group_label)) +
  geom_point(size = point_size, alpha = point_alpha) + scale_x_log10() + scale_y_log10() +
  scale_color_group(name = NULL) + theme_cwow(legend_position = 'right') +
  labs(title = 'Size factor vs library size', x = 'Retained estimated counts', y = 'Size factor')
if (any(z$outlier)) p <- p + geom_text(data = z[outlier == TRUE], aes(label = sub('^CWOW_', '', sample_id)),
                                       hjust = -.1, vjust = -.6, size = annot_size, show.legend = FALSE)
save_plot(p, 'Figure_01_size_factor_vs_library', width = 3.5, height = 2.5)

log_block <- function(rows) log2(sweep(cnt[rows, , drop = FALSE], 2, sf, '/') + 1)
blocks <- split(seq_len(nrow(cnt)), ceiling(seq_len(nrow(cnt)) / CHUNK))
rv <- unlist(lapply(blocks, function(r) rowVars(log_block(r))), use.names = FALSE)
rank_var <- order(rv, decreasing = TRUE)

# ---------------------------------------------------------------------------
# 4. PCA, PC associations, CCA (06a)
# ---------------------------------------------------------------------------
L_top <- log_block(rank_var[seq_len(min(TOP_VARIABLE, length(rv)))])
pca <- prcomp(scale(t(L_top), center = TRUE, scale = FALSE), center = FALSE,
              rank. = min(20L, ncol(L_top) - 1L))
explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pcs <- paste0('PC', seq_len(N_PCS))
write_tab(data.table(PC = paste0('PC', seq_along(explained)), percent_variance = explained), '06_PCA_variance_explained.tsv')
score <- cbind(md, as.data.table(pca$x[, pcs, drop = FALSE]))
write_tab(score, '06_sample_PCA_scores_and_metadata.tsv')
var_labels <- c(group = 'Disease group', sex = 'Sex', run_pair = 'Run pair', Age = 'Age', RIN = 'RIN',
                PMI = 'PMI', Brain_weight = 'Brain weight', Braak = 'Braak NFT', Thal = 'Thal amyloid',
                CingLB = 'Cingulate LB', TDP43 = 'TDP-43', log10_library = 'Library size (log10)',
                detected = 'Detected transcripts', log2_size_factor = 'Size factor (log2)',
                smrt_pair = 'SMRT-cell pair')
for (v in c('group_label', 'sex', 'run_pair', 'RIN', 'Age', 'PMI', 'TDP43', 'log10_library')) {
  p <- ggplot(score, aes(PC1, PC2, color = .data[[v]])) + geom_point(size = point_size, alpha = point_alpha) +
    theme_cwow(legend_position = 'right') +
    labs(title = paste('Expression PCA:', var_labels[[sub('_label$', '', v)]]), color = NULL,
         x = sprintf('PC1 (%.1f%%)', explained[1]), y = sprintf('PC2 (%.1f%%)', explained[2]))
  if (v == 'group_label') p <- p + scale_color_group()
  if (v == 'sex') p <- p + scale_color_sex()
  if (is.numeric(score[[v]])) p <- p + scale_color_viridis_c(na.value = 'grey80')
  if (v == 'run_pair' && nlevels(score$run_pair) > 12) p <- p + theme(legend.position = 'none')
  save_plot(p, paste0('Figure_02_PCA_', sub('_label$', '', v)), width = 3.5, height = 2.5)
}
# Univariate R2 of every variable (categorical or numeric) on PC1-10
design_vars <- c('group', 'sex', 'run_pair', 'Age', 'RIN')
left_out <- c('PMI', 'Brain_weight', 'Braak', 'Thal', 'CingLB', 'TDP43', 'log10_library', 'detected',
              'log2_size_factor', 'smrt_pair')
r2_one <- function(y, x) {
  ok <- is.finite(y) & !is.na(x) & (if (is.numeric(x)) is.finite(x) else TRUE)
  y <- y[ok]; x <- x[ok]; if (is.factor(x)) x <- droplevels(x)
  if (length(y) < 8L || length(unique(x)) < 2L) return(list(n = length(y), R2 = NA_real_, p = NA_real_))
  s <- summary(lm(y ~ x)); f <- s$fstatistic
  list(n = length(y), R2 = s$r.squared, p = if (is.null(f)) NA_real_ else unname(pf(f[1], f[2], f[3], lower.tail = FALSE)))
}
r2_table <- function(d, axes, vars) {
  out <- rbindlist(lapply(axes, function(a) rbindlist(lapply(vars, function(v)
    c(list(PC = a, variable = v, in_design = v %in% design_vars), r2_one(d[[a]], d[[v]]))))))
  out[, p_BH := p.adjust(p, 'BH')][]
}
r2_heatmap <- function(tab, axes, title, stem) {
  h <- copy(tab)[, `:=`(PC = factor(PC, levels = rev(axes)),
                        variable = factor(var_labels[variable], levels = var_labels[unique(variable)]))]
  p <- ggplot(h, aes(variable, PC, fill = R2)) + geom_tile(color = 'white', linewidth = .3) +
    geom_text(aes(label = ifelse(!is.na(p_BH) & p_BH < FDR, sprintf('%.2f', R2), '')), size = annot_size) +
    scale_fill_gradient(low = 'white', high = up_color, limits = c(0, NA), na.value = 'grey90', name = 'R2') +
    theme_cwow(legend_position = 'right') + theme_rotate_x(45) + theme(panel.grid = element_blank()) +
    labs(title = title, x = NULL, y = NULL)
  save_plot(p, stem, width = 5, height = 3)
}
pc_r2 <- r2_table(score, pcs, c(design_vars, left_out))
write_tab(pc_r2, '07_PC1_10_variable_R2.tsv')
r2_heatmap(pc_r2, pcs, 'Variance of each PC explained by a variable (FDR < 0.05 labelled)', 'Figure_03_PC1_10_variable_R2')
num_vars <- c('Age', 'RIN', setdiff(left_out, 'smrt_pair'))
sp <- rbindlist(lapply(pcs, function(a) rbindlist(lapply(num_vars, function(v) {
  d <- score[is.finite(get(a)) & is.finite(get(v))]
  if (nrow(d) < 8L) return(data.table(PC = a, variable = v, n = nrow(d), rho = NA_real_, p = NA_real_))
  tt <- suppressWarnings(cor.test(d[[a]], d[[v]], method = 'spearman', exact = FALSE))
  data.table(PC = a, variable = v, n = nrow(d), rho = unname(tt$estimate), p = tt$p.value)
}))))
sp[, p_BH := p.adjust(p, 'BH')]
write_tab(sp, '07_PC1_10_numeric_Spearman.tsv')
# CCA: PC1-10 vs clinical measurements, complete cases (06a)
cca_vars <- c('RIN', 'Brain_weight', 'PMI', 'Age', 'Braak', 'Thal', 'CingLB')
cc <- score[complete.cases(score[, c(pcs, cca_vars), with = FALSE])]
write_tab(data.table(n_total = nrow(score), n_complete_CCA = nrow(cc), variables = paste(cca_vars, collapse = ';')),
          '08_CCA_complete_case_summary.tsv')
if (nrow(cc) > max(30L, 2L * (length(pcs) + length(cca_vars)))) {
  X <- scale(as.matrix(cc[, ..pcs])); Y <- scale(as.matrix(cc[, ..cca_vars]))
  X <- X[, apply(X, 2, function(v) all(is.finite(v))), drop = FALSE]
  Y <- Y[, apply(Y, 2, function(v) all(is.finite(v))), drop = FALSE]
  if (ncol(X) >= 2 && ncol(Y) >= 2 && qr(X)$rank == ncol(X) && qr(Y)$rank == ncol(Y)) {
    fit <- cancor(X, Y)
    write_tab(data.table(axis = seq_along(fit$cor), canonical_correlation = fit$cor), '08_CCA_correlations.tsv')
    write_tab(data.table(variable = colnames(Y), axis1 = fit$ycoef[, 1], axis2 = fit$ycoef[, 2]), '08_CCA_metadata_coefficients.tsv')
    U <- X %*% fit$xcoef[, 1:2, drop = FALSE]
    cc[, `:=`(CCA_expression_1 = U[, 1], CCA_expression_2 = U[, 2])]
    p <- ggplot(cc, aes(CCA_expression_1, CCA_expression_2, color = group_label)) +
      geom_point(size = point_size, alpha = point_alpha) + scale_color_group(name = NULL) +
      theme_cwow(legend_position = 'right') +
      labs(title = paste0('CCA: expression PCs vs clinical (n = ', nrow(cc), ')'),
           x = 'Expression canonical variate 1', y = 'Expression canonical variate 2')
    save_plot(p, 'Figure_04_CCA_expression_scores', width = 3.5, height = 2.5)
  } else log_msg('WARNING CCA skipped: rank-deficient input')
} else log_msg('WARNING CCA skipped: insufficient complete cases (', nrow(cc), ')')

# ---------------------------------------------------------------------------
# 5. SMRT-run confounding and run_pair on PCs (06b), on the 09b design coding
# ---------------------------------------------------------------------------
run_key <- data.table(run_pair = levels(score$run_pair))[, run_pair_code := sprintf('RP%02d', .I)]
run_key <- merge(run_key, score[, .(n_samples = .N), by = run_pair], by = 'run_pair', sort = FALSE)
run_key <- merge(run_key, run_map, by = 'run_pair', sort = FALSE)
write_tab(run_key, '09_run_pair_code_key.tsv')
run_n <- score[, .(n_samples = .N, n_groups = uniqueN(group),
                   groups = paste(sort(unique(as.character(group))), collapse = ';')), by = run_pair][order(n_samples)]
run_n[, small_batch := n_samples < MIN_SAMPLES_PER_RUN_PAIR]
write_tab(run_n, '09_run_pair_sample_sizes.tsv')
ct <- table(score$group, score$run_pair)
chisq <- suppressWarnings(chisq.test(ct, simulate.p.value = TRUE, B = 9999))
cramer_v <- sqrt(unname(sum((ct - chisq$expected)^2 / chisq$expected)) / (sum(ct) * min(nrow(ct) - 1, ncol(ct) - 1)))
write_tab(data.table(test = 'Group vs run_pair; Monte Carlo chi-square', n = sum(ct), statistic = unname(chisq$statistic),
                     p_value = chisq$p.value, cramers_v = cramer_v, n_groups = nrow(ct), n_run_pairs = ncol(ct)),
          '10_group_run_pair_confounding_test.tsv')
pc_counts <- as.data.table(as.table(ct)); setnames(pc_counts, c('group', 'run_pair', 'N'))
pc_counts[, group := factor(group_labels[group], levels = rev(unname(group_labels)))]
p <- ggplot(pc_counts, aes(run_pair, group, fill = N)) + geom_tile(color = 'white', linewidth = .3) +
  geom_text(aes(label = ifelse(N > 0, N, '')), size = annot_size) +
  scale_fill_gradient(low = 'white', high = group_colors[['CONTROL']]) +
  scale_x_discrete(labels = setNames(run_key$run_pair_code, run_key$run_pair)) +
  theme_cwow(legend_position = 'right') + theme_rotate_x(90) + theme(panel.grid = element_blank()) +
  labs(title = 'Model donors per group and run pair', x = 'Run pair (see 09_run_pair_code_key.tsv)', y = NULL)
save_plot(p, 'Figure_05_group_by_run_pair_heatmap', width = 7.2, height = 2.3)
forms <- list(baseline = ~sex + Age_centered + RIN_centered,
              disease = ~sex + Age_centered + RIN_centered + group,
              run_only = ~sex + Age_centered + RIN_centered + run_pair,
              disease_and_run = ~sex + Age_centered + RIN_centered + group + run_pair)
mm_of <- function(f) model.matrix(f, as.data.frame(score))
model_diag <- rbindlist(lapply(names(forms), function(nm) {
  mm <- mm_of(forms[[nm]]); q <- qr(mm)
  data.table(model = nm, n_samples = nrow(mm), n_columns = ncol(mm), rank = q$rank,
             residual_df = nrow(mm) - q$rank, full_rank = q$rank == ncol(mm),
             aliased_columns = if (q$rank < ncol(mm)) paste(colnames(mm)[q$pivot[(q$rank + 1):ncol(mm)]], collapse = ';') else '',
             condition_number = tryCatch(kappa(mm), error = function(e) NA_real_))
}))
write_tab(model_diag, '11_design_rank_and_estimability.tsv')
rank_of <- function(f) qr(mm_of(f))$rank
increment <- data.table(n = nrow(score),
  group_df_after_run = rank_of(forms$disease_and_run) - rank_of(forms$run_only),
  run_df_after_group = rank_of(forms$disease_and_run) - rank_of(forms$disease),
  n_group_levels = nlevels(droplevels(score$group)), n_run_pair_levels = nlevels(score$run_pair))
write_tab(increment, '11_incremental_rank_group_and_run.tsv')
full_rank <- model_diag[model == 'disease_and_run', full_rank]
if (!full_rank) log_msg('WARNING the 09b design (disease + run pair) is rank deficient: 09b will stop')
base_terms <- c('sex', 'Age_centered', 'RIN_centered')
assoc <- rbindlist(lapply(pcs, function(a) {
  f0 <- lm(reformulate(c(base_terms, 'group'), a), score)
  f1 <- lm(reformulate(c(base_terms, 'group', 'run_pair'), a), score)
  f2 <- lm(reformulate(c(base_terms, 'run_pair'), a), score)
  ar <- anova(f0, f1); ag <- anova(f2, f1)
  data.table(PC = a, percent_variance = explained[match(a, pcs)], R2_without_run = summary(f0)$r.squared,
             R2_with_run = summary(f1)$r.squared, run_df = ar$Df[2], run_F = ar$F[2], run_p = ar$`Pr(>F)`[2],
             group_df = ag$Df[2], group_F = ag$F[2], group_p = ag$`Pr(>F)`[2])
}))
assoc[, `:=`(delta_R2_run = R2_with_run - R2_without_run, run_p_BH = p.adjust(run_p, 'BH'), group_p_BH = p.adjust(group_p, 'BH'))]
write_tab(assoc, '12_PC1_10_run_and_group_partial_F_tests.tsv')
p <- ggplot(assoc, aes(factor(PC, levels = pcs), delta_R2_run)) + geom_col(width = .7, fill = '#4F83B6') +
  geom_text(aes(label = paste0('FDR=', fmt(run_p_BH))), angle = 90, hjust = -.1, size = annot_size) +
  scale_y_continuous(expand = expansion(mult = c(0, .6))) + theme_cwow() + theme_rotate_x() +
  labs(title = 'PC variance added by run pair', x = 'Expression PC', y = 'Change in R-squared')
save_plot(p, 'Figure_06_PC1_10_incremental_run_R2', width = 3.5, height = 2.5)

# ---------------------------------------------------------------------------
# 6. Per-transcript nested F tests: is run_pair needed, and what does it cost?
#    full     = group + Age + RIN + run_pair + sex   (09b)
#    no_run   = group + Age + RIN + sex
#    no_group = Age + RIN + run_pair + sex
#    base     = Age + RIN + sex
# ---------------------------------------------------------------------------
dsg <- list(full = ~group + Age_centered + RIN_centered + run_pair + sex,
            no_run = ~group + Age_centered + RIN_centered + sex,
            no_group = ~Age_centered + RIN_centered + run_pair + sex,
            base = ~Age_centered + RIN_centered + sex)
qrs <- lapply(dsg, function(f) qr(mm_of(f)))
rk <- vapply(qrs, function(q) q$rank, integer(1)); n_s <- nrow(score)
df_run <- rk[['full']] - rk[['no_run']]; df_grp <- rk[['full']] - rk[['no_group']]; df_grp0 <- rk[['no_run']] - rk[['base']]
if (df_run < 1L || df_grp < 1L) log_msg('WARNING run_pair or group not estimable beside the other; F tests limited')
f_p <- function(rss_red, rss_full, df1, df2) {
  Fv <- ((rss_red - rss_full) / df1) / (rss_full / df2)
  Fv[!is.finite(Fv)] <- NA_real_
  list(F = Fv, p = if (df1 > 0) pf(Fv, df1, df2, lower.tail = FALSE) else rep(NA_real_, length(Fv)))
}
ft <- rbindlist(lapply(blocks, function(r) {
  Y <- t(log_block(r))
  rss <- lapply(qrs, function(q) colSums(qr.resid(q, Y)^2))
  run <- f_p(rss$no_run, rss$full, df_run, n_s - rk[['full']])
  grp <- f_p(rss$no_group, rss$full, df_grp, n_s - rk[['full']])
  grp0 <- f_p(rss$base, rss$no_run, df_grp0, n_s - rk[['no_run']])
  data.table(transcript_id = colnames(Y), mean_log2 = colMeans(Y),
             run_F = run$F, run_p = run$p, run_partial_R2 = (rss$no_run - rss$full) / rss$no_run,
             group_F_with_run = grp$F, group_p_with_run = grp$p,
             group_F_without_run = grp0$F, group_p_without_run = grp0$p)
}))
ft[, `:=`(run_p_BH = p.adjust(run_p, 'BH'), group_p_BH_with_run = p.adjust(group_p_with_run, 'BH'),
          group_p_BH_without_run = p.adjust(group_p_without_run, 'BH'))]
fwrite(ft, file.path(OUT, '13_per_transcript_nested_F_tests.tsv.gz'), sep = '\t', na = 'NA')
pi1 <- function(p) { p <- p[!is.na(p)]; max(0, 1 - 2 * mean(p > 0.5)) }   # Storey lambda = 0.5
sig_w <- ft[!is.na(group_p_BH_with_run) & group_p_BH_with_run < FDR, transcript_id]
sig_wo <- ft[!is.na(group_p_BH_without_run) & group_p_BH_without_run < FDR, transcript_id]
ft_sum <- data.table(
  n_transcripts = nrow(ft), n_samples = n_s, run_pair_df = df_run, residual_df_full = n_s - rk[['full']],
  run_FDR05 = sum(ft$run_p_BH < FDR, na.rm = TRUE), run_FDR05_percent = 100 * mean(ft$run_p_BH < FDR, na.rm = TRUE),
  run_pi1 = pi1(ft$run_p), run_partial_R2_median = median(ft$run_partial_R2, na.rm = TRUE),
  group_FDR05_with_run = length(sig_w), group_FDR05_without_run = length(sig_wo),
  group_FDR05_both = length(intersect(sig_w, sig_wo)), group_pi1_with_run = pi1(ft$group_p_with_run),
  group_pi1_without_run = pi1(ft$group_p_without_run))
write_tab(ft_sum, '13_nested_F_test_summary.tsv')
hist_dt <- rbind(ft[, .(test = 'run_pair | group, Age, RIN, sex', p = run_p)],
                 ft[, .(test = 'group | Age, RIN, sex, run_pair', p = group_p_with_run)],
                 ft[, .(test = 'group | Age, RIN, sex (no run_pair)', p = group_p_without_run)])[!is.na(p)]
p <- ggplot(hist_dt, aes(p)) + geom_histogram(breaks = seq(0, 1, .025), fill = '#4F83B6', color = NA) +
  facet_wrap(~test, nrow = 1, scales = 'free_y') + theme_cwow() +
  labs(title = 'Per-transcript nested F tests (log2 normalized counts)', x = 'P value', y = 'Transcripts')
save_plot(p, 'Figure_07_nested_F_test_p_histograms', width = 7.2, height = 2.3)

# ---------------------------------------------------------------------------
# 7. Left-out variables: anything the 09b design does not absorb?
#    (a) partial F of each left-out variable on PC1-10, given the 09b design
#    (b) PCA of residuals after the 09b design, and their associations
# ---------------------------------------------------------------------------
design_terms <- c('group', 'Age_centered', 'RIN_centered', 'run_pair', 'sex')
lo <- rbindlist(lapply(pcs, function(a) rbindlist(lapply(left_out, function(v) {
  d <- score[!is.na(get(v)) & (if (is.numeric(get(v))) is.finite(get(v)) else TRUE)]
  if (is.factor(d[[v]])) d[, (v) := droplevels(get(v))]
  d[, `:=`(run_pair = droplevels(run_pair), group = droplevels(group))]
  if (nrow(d) < 30L || uniqueN(d[[v]]) < 2L)
    return(data.table(PC = a, variable = v, n = nrow(d), delta_R2 = NA_real_, df = NA_integer_, p = NA_real_))
  f0 <- lm(reformulate(design_terms, a), d); f1 <- lm(reformulate(c(design_terms, v), a), d)
  an <- anova(f0, f1)
  data.table(PC = a, variable = v, n = nrow(d), delta_R2 = summary(f1)$r.squared - summary(f0)$r.squared,
             df = an$Df[2], p = an$`Pr(>F)`[2])
}))))
lo[, p_BH := p.adjust(p, 'BH')]
write_tab(lo, '14_PC1_10_left_out_variable_partial_F.tsv')
h <- copy(lo)[, `:=`(PC = factor(PC, levels = rev(pcs)), variable = factor(var_labels[variable], levels = var_labels[left_out]))]
p <- ggplot(h, aes(variable, PC, fill = delta_R2)) + geom_tile(color = 'white', linewidth = .3) +
  geom_text(aes(label = ifelse(!is.na(p_BH) & p_BH < FDR, sprintf('%.2f', delta_R2), '')), size = annot_size) +
  scale_fill_gradient(low = 'white', high = up_color, limits = c(0, NA), na.value = 'grey90', name = 'Delta R2') +
  theme_cwow(legend_position = 'right') + theme_rotate_x(45) + theme(panel.grid = element_blank()) +
  labs(title = 'PC variance added beyond the 09b design (FDR < 0.05 labelled)', x = NULL, y = NULL)
save_plot(p, 'Figure_08_PC1_10_left_out_variables', width = 4.5, height = 3)
R <- qr.resid(qrs$full, t(L_top))
rpca <- prcomp(R, center = TRUE, scale. = FALSE, rank. = min(20L, ncol(R) - 1L))
rexp <- 100 * rpca$sdev^2 / sum(rpca$sdev^2)
rpcs <- paste0('rPC', seq_len(N_PCS))
rscore <- cbind(score[, c('sample_id', left_out), with = FALSE],
                setnames(as.data.table(rpca$x[, seq_len(N_PCS), drop = FALSE]), rpcs))
write_tab(data.table(PC = rpcs, percent_residual_variance = rexp[seq_len(N_PCS)]), '15_residual_PCA_variance_explained.tsv')
write_tab(rscore, '15_residual_PCA_scores.tsv')
res_r2 <- r2_table(rscore, rpcs, left_out)
write_tab(res_r2, '15_residual_PC1_10_left_out_R2.tsv')
r2_heatmap(res_r2, rpcs, 'Residual PCs after the 09b design (FDR < 0.05 labelled)', 'Figure_09_residual_PC1_10_left_out_R2')

# ---------------------------------------------------------------------------
# 8. Variance partition (06a), with run_pair; categorical terms as random effects
# ---------------------------------------------------------------------------
vp_summary <- NULL
if (RUN_VARPART) {
  if (!requireNamespace('variancePartition', quietly = TRUE)) {
    log_msg('WARNING variancePartition not installed; variance partition skipped')
  } else {
    vmd <- as.data.frame(score); rownames(vmd) <- vmd$sample_id
    use_pmi <- sum(is.finite(vmd$PMI)) >= 0.9 * nrow(vmd)
    good <- if (use_pmi) is.finite(vmd$PMI) else rep(TRUE, nrow(vmd))
    vmd <- droplevels(vmd[good, , drop = FALSE])
    vm <- log_block(rank_var[seq_len(min(VARPART_TRANSCRIPTS, length(rv)))])[, rownames(vmd), drop = FALSE]
    stopifnot(identical(colnames(vm), rownames(vmd)))
    form <- as.formula(paste('~ (1|group) + (1|sex) + (1|run_pair) + Age_centered + RIN_centered',
                             if (use_pmi) '+ PMI' else ''))
    log_msg('Variance partition: ', gsub('\\s+', ' ', paste(deparse(form), collapse = ' ')), ' | ', nrow(vm), ' transcripts, ', ncol(vm), ' samples')
    vp <- tryCatch(variancePartition::fitExtractVarPartModel(vm, form, vmd,
                     BPPARAM = BiocParallel::MulticoreParam(VARPART_CPUS)),
                   error = function(e) { log_msg('WARNING variance partition failed: ', conditionMessage(e)); NULL })
    if (!is.null(vp)) {
      vp_dt <- data.table(transcript_id = rownames(vp), as.data.table(as.data.frame(vp)))
      fwrite(vp_dt, file.path(OUT, '16_variance_partition_transcripts.tsv.gz'), sep = '\t')
      vp_long <- melt(vp_dt, id.vars = 'transcript_id', variable.name = 'term', value.name = 'fraction')
      vp_summary <- vp_long[, .(median_percent = 100 * median(fraction, na.rm = TRUE),
                                mean_percent = 100 * mean(fraction, na.rm = TRUE)), by = term]
      write_tab(vp_summary, '16_variance_partition_summary.tsv')
      p <- ggplot(vp_long, aes(term, 100 * fraction)) +
        geom_violin(trim = FALSE, fill = '#4F83B6', alpha = .5, linewidth = .25) +
        geom_boxplot(width = .13, fill = 'white', outlier.shape = NA, linewidth = .25) +
        theme_cwow() + theme_rotate_x() +
        labs(title = paste0('Variance partition (', format(nrow(vp), big.mark = ','), ' transcripts)'),
             x = NULL, y = 'Variance explained (%)')
      save_plot(p, 'Figure_10_variance_partition', width = 3.5, height = 2.5)
    }
  }
}

# ---------------------------------------------------------------------------
# 9. Summary
# ---------------------------------------------------------------------------
sig_lo <- lo[!is.na(p_BH) & p_BH < FDR][order(p_BH)]
sig_res <- res_r2[!is.na(p_BH) & p_BH < FDR][order(p_BH)]
notes <- c(
  'CWOW post-quantification covariate and design check (09a2)',
  paste('Transcript whitelist:', MAP_FILE),
  paste('Metadata:', METADATA_FILE),
  paste0('Samples quantified: ', filt$n_samples_quantified, ' / ', EXPECTED_SAMPLES, '; model samples: ', n_s),
  paste0('Transcripts retained (>= ', MIN_EST_COUNTS, ' in >= ', MIN_SAMPLES, '): ', filt$n_retained,
         ' of ', filt$n_whitelist_transcripts),
  paste('Size factors:', if (is.null(sf_ratio)) 'poscounts (ratio impossible)' else 'median ratio (as DESeq() in 09b)'),
  '',
  '== Design estimability (09b: ~0 + group + Age + RIN + run_pair + sex) ==',
  paste('Full rank:', full_rank, '| run_pair levels:', nlevels(score$run_pair),
        '| run df after group:', increment$run_df_after_group, '| group df after run:', increment$group_df_after_run),
  paste('Group vs run_pair: Cramers V =', fmt(cramer_v), '| Monte Carlo p =', fmt(chisq$p.value)),
  paste('Run pairs with <', MIN_SAMPLES_PER_RUN_PAIR, 'donors:', sum(run_n$small_batch)),
  '',
  '== Is run_pair still needed? ==',
  paste('PCs with run_pair partial F FDR < 0.05 (given group, sex, Age, RIN):',
        if (any(assoc$run_p_BH < FDR)) paste(assoc[run_p_BH < FDR, PC], collapse = ', ') else 'none'),
  paste0('Transcripts with run_pair FDR < 0.05: ', ft_sum$run_FDR05, ' (', fmt(ft_sum$run_FDR05_percent),
         '%); pi1 = ', fmt(ft_sum$run_pi1), '; median partial R2 = ', fmt(ft_sum$run_partial_R2_median)),
  paste0('Group FDR < 0.05 transcripts: with run_pair ', ft_sum$group_FDR05_with_run, ', without ',
         ft_sum$group_FDR05_without_run, ', both ', ft_sum$group_FDR05_both),
  if (!is.null(vp_summary)) paste('Variance partition median %:',
    paste(vp_summary$term, fmt(vp_summary$median_percent), sep = '=', collapse = '; ')) else 'Variance partition: not run',
  '',
  '== Does any PC track a variable left out of the model? ==',
  if (nrow(sig_lo)) paste0('  ', sig_lo$PC, ' ~ ', sig_lo$variable, ': delta R2 = ', fmt(sig_lo$delta_R2),
                           ', FDR = ', fmt(sig_lo$p_BH)) else '  PC1-10: none at FDR < 0.05 beyond the 09b design',
  if (nrow(sig_res)) paste0('  ', sig_res$PC, ' (', fmt(rexp[match(sig_res$PC, rpcs)]), '% residual var) ~ ',
                            sig_res$variable, ': R2 = ', fmt(sig_res$R2), ', FDR = ', fmt(sig_res$p_BH))
  else '  Residual PC1-10: none at FDR < 0.05',
  '',
  'HOW TO READ:',
  '* run_pair is supported if it explains PC variance and a non-trivial share of transcripts beyond group,',
  '  sex, Age and RIN (pi1, FDR counts), and dropping it does not inflate group calls that vanish with it.',
  '* A large drop in group calls when run_pair is added means group and run share variance: removing',
  '  run_pair would let run effects be called disease effects.',
  '* A left-out variable on a PC or residual PC (e.g. PMI, library size, SMRT-cell pair) is a candidate',
  '  covariate for 09b; weigh effect size, missingness and residual df before adding it.',
  '* F tests are linear models on log2 normalized counts: a screen of the design, not the DESeq2 fit.',
  '* Run-pair association does not prove a causal batch effect; each donor is one profile (two RGIDs).'
)
writeLines(notes, file.path(OUT, '99_design_check_summary.txt'))
writeLines(capture.output(sessionInfo()), file.path(OUT, 'sessionInfo.txt'))
log_msg('Complete: ', OUT)
close(con)
