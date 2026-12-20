# Check that each donor has a single diagnosis.
donor_groups <- unique(meta[, c('sample', 'group')])
stopifnot(!anyDuplicated(donor_groups$sample))
print(table(donor_groups$group))

# Aggregate raw nucleus counts to donor x cell-type pseudobulk.
# Each donor, not each nucleus, is the biological replicate.
aggregate_one_type <- function(ct) {
  m <- meta[meta$celltype == ct, , drop = FALSE]
  ns <- table(m$sample)
  donors <- names(ns)[ns >= min_cells_per_donor]
  m <- m[m$sample %in% donors, , drop = FALSE]
  if (!nrow(m)) return(NULL)
  sub <- counts[, rownames(m), drop = FALSE]
  membership <- sparseMatrix(i = seq_len(nrow(m)),
                             j = match(m$sample, donors),
                             x = 1, dims = c(nrow(m), length(donors)),
                             dimnames = list(NULL, donors))
  pb <- sub %*% membership
  list(counts = pb, donors = donor_groups[match(donors, donor_groups$sample), , drop = FALSE],
       nuclei = as.integer(ns[donors]))
}

# Simulate a disease-associated change by multiplying selected genes' case
# pseudobulk counts by 2^logFC. This conditions on observed donor variability;
# it is a sensitivity analysis, not a prospective generative scPower model.
# Negative binomial thinning is used for downregulation, and NB sampling for
# upregulation with dispersion estimated from the observed data.
run_one <- function(pb, donor_info, n0, n1, logfc, genes) {
  ids0 <- donor_info$sample[donor_info$group == control_label]
  ids1 <- donor_info$sample[donor_info$group == case_label]
  # Sampling with replacement for designs larger than available donors is
  # NOT used: power beyond observed n requires a separately calibrated model.
  if (length(ids0) < n0 || length(ids1) < n1) return(NULL)
  sel0 <- sample(ids0, n0, replace = FALSE)
  sel1 <- sample(ids1, n1, replace = FALSE)
  y <- as.matrix(pb[genes, c(sel0, sel1), drop = FALSE])
  grp <- factor(c(rep('Control', n0), rep('Case', n1)), levels = c('Control','Case'))
  d <- DGEList(counts = y, group = grp)
  d <- calcNormFactors(d)
  design <- model.matrix(~ grp)
  d <- tryCatch(estimateDisp(d, design, robust = FALSE), error = function(e) NULL)
  if (is.null(d)) return(NULL)
  if (logfc != 0) {
    ix <- (n0 + 1):ncol(y)
    mu <- y[, ix, drop = FALSE] * (2^logfc)
    # NB draws preserve the estimated biological overdispersion approximately.
    phi <- pmax(d$tagwise.dispersion, 1e-6)
    for (j in seq_along(ix)) {
      y[, ix[j]] <- rnbinom(length(genes), mu = mu[, j], size = 1 / phi)
    }
    d <- DGEList(counts = y, group = grp)
    d <- calcNormFactors(d)
    d <- tryCatch(estimateDisp(d, design, robust = FALSE), error = function(e) NULL)
    if (is.null(d)) return(NULL)
  }
  fit <- tryCatch(glmQLFit(d, design, robust = FALSE), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  tab <- topTags(glmQLFTest(fit, coef = 2), n = Inf, sort.by = 'none')$table
  # Significance among the simulated gene panel, NOT transcriptome-wide FDR.
  mean(tab$FDR < 0.05, na.rm = TRUE)
}

results <- list()
celltypes <- sort(unique(meta$celltype))
for (ct in celltypes) {
  message('Processing cell type: ', ct)
  a <- aggregate_one_type(ct)
  if (is.null(a)) next
  group_n <- table(factor(a$donors$group, levels = c(control_label, case_label)))
  if (any(group_n < 3)) next
  pb <- a$counts
  cpm_mat <- edgeR::cpm(pb)
  keep <- rowSums(cpm_mat >= min_cpm) >= min_donors_expressed
  genes <- rownames(pb)[keep]
  if (length(genes) < 20) next
  # Fixed gene panel for fair comparisons within each cell type.
  genes <- sample(genes, min(length(genes), n_genes_test))
  for (k in seq_len(nrow(designs))) {
    n0 <- designs$n_control[k]; n1 <- designs$n_case[k]
    if (group_n[1] < n0 || group_n[2] < n1) next
    for (fc in effect_log2fc) {
      sims <- replicate(n_sim, run_one(pb, a$donors, n0, n1, fc, genes))
      sims <- unlist(sims)
      if (!length(sims)) next
      results[[length(results) + 1]] <- data.frame(
        celltype = ct, n_control = n0, n_case = n1,
        log2FC = fc, mean_discovery_fraction = mean(sims),
        sd_discovery_fraction = sd(sims), n_successful = length(sims),
        n_genes = length(genes), n_available_control = unname(group_n[1]),
        n_available_case = unname(group_n[2]))
    }
  }
}
if (!length(results)) stop('No eligible cell types. Check metadata labels and donor counts.')
res <- do.call(rbind, results)
write.csv(res, file.path(output_dir, 'empirical_power_results.csv'), row.names = FALSE)

# Primary observed design: 7 controls, 8 AD_AT donors.
plot_df <- subset(res, n_control == 7 & n_case == 8)
if (nrow(plot_df)) {
  p <- ggplot(plot_df, aes(x = log2FC, y = mean_discovery_fraction)) +
    geom_line() + geom_point(size = 1.8) +
    facet_wrap(~celltype) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = 'ACC snRNA-seq: empirical DE detection sensitivity',
         subtitle = 'AD (AT) n=8 vs Control n=7; donor-level pseudobulk simulations',
         x = 'Simulated log2 fold change',
         y = 'Mean fraction significant (panel BH FDR < 0.05)') +
    theme_bw(base_size = 11)
  print(p)
  ggsave(file.path(output_dir, 'AD_AT_vs_CONTROL_empirical_power.pdf'),
         p, width = 12, height = 8)
}
message('Finished. Results saved in: ', output_dir)
