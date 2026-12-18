# CWOW 01c step 12: compare Oarfish pilot quantification across candidate references, and
# test the sex-chromosome index design. Source in Posit Workbench (or Rscript) after the 11c array has finished.
# Uses only finished tasks (.done); reports which are missing. Nothing here selects the final
# reference automatically: the tables/figures are for review.
#
# Metrics per task (donor x reference x index set):
#   mapping rate     reads with a valid best alignment (Oarfish meta_info) / input reads
#   assignment rate  sum of estimated reads (quant num_reads) / input reads
#   unique fraction  reads aligning to exactly one transcript (ambig_info) / valid alignments
#   detected         transcripts / genes with >= 1 and >= 5 estimated reads
#   runtime, peak RSS (run_timed.py; use sacct MaxRSS for the whole job)
# Comparisons: shared-transcript and gene-level concordance between references, within-gene
# usage, structural-category share of reads, length bias and RIN/PMI associations, all on the
# primary (sex-matched index) tasks. Sex-chromosome checks on PILOT_SEXCHECK_REFERENCE:
#   females, XX vs XY index: reads drawn onto chrY and the effect on their X partners
#   males, XY vs XY without the chrY GENCODE supplement: reads moved from X partners
#     (KDM5C, EIF1AX, TXLNG, ...) to the supplement Y genes (KDM5D, EIF1AY, TXLNGY, ...)

source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
suppressPackageStartupMessages(library(jsonlite))
if (!exists('PILOT')) PILOT <- file.path(CURATION_DIR, '06_oarfish_pilot')
if (!exists('OUT')) OUT <- file.path(CURATION_RESULTS, '04_oarfish_pilot')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

tasks <- fread(file.path(PILOT, 'tasks.tsv'))
tasks[, done := file.exists(paste0(outprefix, '.done'))]
fwrite(tasks[done == FALSE, .(task_id, sample_id, reference, index_set, design)], file.path(OUT, 'tasks_not_finished.tsv'), sep = '\t')
message(sum(tasks$done), ' of ', nrow(tasks), ' tasks finished')
tasks <- tasks[done == TRUE]
if (!nrow(tasks)) stop('No finished pilot tasks')
meta <- read_cwow_metadata()
refs <- unique(tasks$reference)

# Per-reference annotation: gene, gene name, chromosome, source, structural category
# (catalog transcripts only; the chrY GENCODE supplement has no SQANTI3 row)
ann <- rbindlist(lapply(refs, function(r) {
  t2g <- fread(candidate_file(r, 'transcript_to_gene.tsv.gz'))
  cls <- fread(candidate_file(r, 'sqanti3_classification.tsv.gz'), select = c('isoform', 'structural_category'))
  merge(t2g, cls, by.x = 'transcript_id', by.y = 'isoform', all.x = TRUE)[, reference := r]
}))
ann[, category := as_category_factor(structural_category)]
KEY <- c('sample_id', 'reference', 'index_set')

# ---- read every finished task
read_task <- function(i) {
  t <- tasks[i]
  st <- fromJSON(paste0(t$outprefix, '.task_stats.json'))
  mi <- fromJSON(paste0(t$outprefix, '.meta_info.json'))
  q <- fread(paste0(t$outprefix, '.quant'))
  am <- fread(paste0(t$outprefix, '.ambig_info.tsv'))
  stopifnot(nrow(q) == nrow(am))
  q <- cbind(q, am)
  q[, `:=`(sample_id = t$sample_id, reference = t$reference, index_set = t$index_set)]
  list(q = q, s = data.table(sample_id = t$sample_id, reference = t$reference, index_set = t$index_set,
                             design = t$design,
                             input_reads = st$input_reads, valid_best_aln = mi$discard_table$valid_best_aln,
                             assigned_reads = sum(q$num_reads), unique_reads = sum(q$unique_reads),
                             tx_ge1 = sum(q$num_reads >= 1), tx_ge5 = sum(q$num_reads >= 5),
                             wall_hours = st$wall_seconds / 3600, peak_rss_gb = st$peak_rss_gb,
                             oarfish = st$oarfish_version))
}
res <- lapply(seq_len(nrow(tasks)), read_task)
Q <- rbindlist(lapply(res, `[[`, 'q'))
S <- rbindlist(lapply(res, `[[`, 's'))
setnames(Q, 'tname', 'transcript_id')
Q <- merge(Q, ann, by = c('transcript_id', 'reference'), all.x = TRUE)
if (anyNA(Q$gene_id)) stop('Quantified transcripts missing from the candidate tx2gene')
G <- Q[, .(num_reads = sum(num_reads)), by = c(KEY, 'gene_id')]
S <- merge(S, G[num_reads >= 1, .(genes_ge1 = .N), by = KEY], by = KEY)
S[, `:=`(mapping_rate = valid_best_aln / input_reads, assignment_rate = assigned_reads / input_reads,
         unique_fraction = unique_reads / valid_best_aln)]
S <- merge(S, meta, by = 'sample_id')
S[, ref := as_candidate_factor(reference)]
fwrite(S, file.path(OUT, 'pilot_task_metrics.tsv'), sep = '\t')

# Primary tasks: each donor on its sex-matched index (XX female, XY male)
prim <- S[design == 'primary', ..KEY]
QP <- merge(Q, prim, by = KEY)
GP <- merge(G, prim, by = KEY)

# ---- figures: rates, detection, resources (primary tasks, all references)
R0 <- S[design == 'primary']
lng <- melt(R0, id.vars = c('sample_id', 'ref', 'group'),
            measure.vars = c('mapping_rate', 'assignment_rate', 'unique_fraction', 'tx_ge5', 'genes_ge1',
                             'wall_hours', 'peak_rss_gb'))
lng[, variable := factor(variable, labels = c('Mapping rate', 'Assignment rate', 'Unique-alignment fraction',
                                              'Transcripts >= 5 reads', 'Genes >= 1 read', 'Wall time (h)',
                                              'Peak RSS (GB)'))]
p1 <- ggplot(lng, aes(ref, value)) +
  geom_line(aes(group = sample_id), color = 'grey80', linewidth = 0.25) +
  geom_point(aes(color = group), size = point_size + 0.3) +
  facet_wrap(~variable, scales = 'free_y', ncol = 4) + scale_color_group(name = NULL) +
  labs(title = 'Oarfish pilot by candidate reference', x = NULL, y = NULL) + theme_cwow() + theme_rotate_x()
save_plot(p1, 'pilot_rates_detection_resources', width = 7, height = 4)

# ---- concordance between references (shared transcripts, genes, within-gene usage)
pairs <- if (length(refs) > 1) combn(intersect(candidate_levels, refs), 2, simplify = FALSE) else list()
conc <- rbindlist(lapply(pairs, function(pr) {
  a <- QP[reference == pr[1], .(sample_id, transcript_id, gene_id, x = num_reads)]
  b <- QP[reference == pr[2], .(sample_id, transcript_id, y = num_reads)]
  m <- merge(a, b, by = c('sample_id', 'transcript_id'))
  ga <- GP[reference == pr[1], .(sample_id, gene_id, x = num_reads)]
  gb <- GP[reference == pr[2], .(sample_id, gene_id, y = num_reads)]
  gm <- merge(ga, gb, by = c('sample_id', 'gene_id'))
  u <- m[, .(transcript_id, px = x / sum(x), py = y / sum(y), n = .N, tot = sum(x) + sum(y)), by = .(sample_id, gene_id)][n >= 2 & tot >= 20]
  rbindlist(lapply(unique(m$sample_id), function(s) data.table(
    sample_id = s, comparison = paste(pr, collapse = ' vs '),
    shared_transcripts = m[sample_id == s, .N],
    tx_spearman = m[sample_id == s & (x + y) > 0, cor(x, y, method = 'spearman')],
    tx_pearson_log = m[sample_id == s, cor(log1p(x), log1p(y))],
    pct_reads_in_shared_a = 100 * m[sample_id == s, sum(x)] / a[sample_id == s, sum(x)],
    gene_pearson_log = gm[sample_id == s, cor(log1p(x), log1p(y))],
    usage_pearson = u[sample_id == s, cor(px, py)],
    usage_mean_abs_diff = u[sample_id == s, mean(abs(px - py))])))
}))
if (nrow(conc)) {
  fwrite(conc, file.path(OUT, 'pilot_reference_concordance.tsv'), sep = '\t')
  cl <- melt(conc, id.vars = c('sample_id', 'comparison'),
             measure.vars = c('tx_pearson_log', 'gene_pearson_log', 'usage_pearson', 'pct_reads_in_shared_a'))
  p2 <- ggplot(cl, aes(comparison, value)) + geom_boxplot(width = box_width, outlier.shape = NA, linewidth = 0.3) +
    geom_jitter(width = 0.1, size = point_size) + facet_wrap(~variable, scales = 'free_y', nrow = 1) +
    labs(title = 'Concordance between references', x = NULL, y = NULL) + theme_cwow() + theme_rotate_x()
  save_plot(p2, 'pilot_reference_concordance', width = 7, height = 2.8)
}

# ---- structural category share of assigned reads (catalog transcripts), length bias
cat_share <- QP[source == 'catalog', .(reads = sum(num_reads)), by = .(reference, sample_id, category)][
  , pct := 100 * reads / sum(reads), by = .(reference, sample_id)]
fwrite(cat_share, file.path(OUT, 'pilot_category_share.tsv'), sep = '\t')
p3 <- ggplot(cat_share[, .(pct = mean(pct)), by = .(reference, category)],
             aes(as_candidate_factor(reference), pct, fill = category)) +
  geom_col(width = 0.75) + scale_fill_category() +
  labs(title = 'Assigned reads by structural category', x = NULL, y = 'Reads (%)') +
  theme_cwow(legend_position = 'right') + theme_rotate_x()
save_plot(p3, 'pilot_category_share', width = 4.5, height = 2.8)
QP[, len_bin := cut(len, c(0, 500, 1000, 2000, 3000, 5000, Inf), labels = c('<0.5', '0.5-1', '1-2', '2-3', '3-5', '>5'))]
lb <- QP[, .(reads = sum(num_reads)), by = .(reference, sample_id, len_bin)][
  , pct := 100 * reads / sum(reads), by = .(reference, sample_id)]
fwrite(lb, file.path(OUT, 'pilot_length_distribution.tsv'), sep = '\t')
p4 <- ggplot(lb, aes(len_bin, pct, color = as_candidate_factor(reference))) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, position = position_dodge(0.8)) +
  scale_color_candidate(name = NULL) +
  labs(title = 'Assigned reads by transcript length', x = 'Transcript length (kb)', y = 'Reads (%)') +
  theme_cwow(legend_position = 'right')
save_plot(p4, 'pilot_length_bias', width = 5, height = 2.6)

# ---- sex-chromosome index checks (PILOT_SEXCHECK_REFERENCE)
# X genes with a chrY partner. Partners marked * lie in the region masked during male discovery
# and are present only through the GENCODE supplement.
gametologs <- data.table(
  x_gene = c('KDM5C', 'EIF1AX', 'TXLNG', 'RPS4X', 'BCOR', 'OFD1', 'DDX3X', 'KDM6A', 'USP9X', 'ZFX',
             'NLGN4X', 'PRKX', 'TBL1X', 'TMSB4X', 'PCDH11X'),
  y_gene = c('KDM5D*', 'EIF1AY*', 'TXLNGY*', 'RPS4Y1/RPS4Y2*', 'BCORP1*', 'OFD1P6Y*', 'DDX3Y', 'UTY', 'USP9Y',
             'ZFY', 'NLGN4Y', 'PRKY', 'TBL1Y', 'TMSB4Y', 'PCDH11Y'))
sexcheck_gene <- function(d) {      # X-partner reads per task (catalog transcripts on chrX)
  d[chrom == 'chrX' & gene_name %in% gametologs$x_gene, .(reads = sum(num_reads)), by = c(KEY, 'gene_name')]
}
sc_tasks <- S[design != 'primary', .(sample_id, reference, design)]
sex_rows <- list()
if (nrow(sc_tasks)) {
  # Pair each sex-check task with the same donor's primary task on the same reference
  pairs_sc <- merge(sc_tasks, S[design == 'primary', .(sample_id, reference, primary_index = index_set)],
                    by = c('sample_id', 'reference'))
  pairs_sc <- merge(pairs_sc, S[design != 'primary', .(sample_id, reference, check_index = index_set)],
                    by = c('sample_id', 'reference'))
  per_task <- Q[, .(total = sum(num_reads),
                    chrY_catalog = sum(num_reads[chrom == 'chrY' & source == 'catalog']),
                    chrY_supplement = sum(num_reads[source == 'gencode_supplement'])), by = KEY]
  sc <- merge(pairs_sc, per_task[, .(sample_id, reference, primary_index = index_set, total_primary = total,
                                     chrY_catalog_primary = chrY_catalog, chrY_supp_primary = chrY_supplement)],
              by = c('sample_id', 'reference', 'primary_index'))
  sc <- merge(sc, per_task[, .(sample_id, reference, check_index = index_set, total_check = total,
                               chrY_catalog_check = chrY_catalog, chrY_supp_check = chrY_supplement)],
              by = c('sample_id', 'reference', 'check_index'))
  sc <- merge(sc, meta[, .(sample_id, sex, group, RIN, PMI)], by = 'sample_id')
  # females: % of reads drawn onto chrY when chrY is in the index (XY) vs their XX quantification
  # males: % of reads on the supplement Y genes, and on all chrY, with vs without the supplement
  sc[, `:=`(pct_chrY_primary = 100 * (chrY_catalog_primary + chrY_supp_primary) / total_primary,
            pct_chrY_check = 100 * (chrY_catalog_check + chrY_supp_check) / total_check,
            pct_supplement_primary = 100 * chrY_supp_primary / total_primary)]
  fwrite(sc, file.path(OUT, 'pilot_sexcheck_chrY_reads.tsv'), sep = '\t')

  gx <- sexcheck_gene(Q)
  gp <- merge(merge(pairs_sc, gx, by.x = c('sample_id', 'reference', 'primary_index'),
                    by.y = c('sample_id', 'reference', 'index_set')),
              gx[, .(sample_id, reference, check_index = index_set, gene_name, reads_check = reads)],
              by = c('sample_id', 'reference', 'check_index', 'gene_name'), all.x = TRUE)
  setnames(gp, 'reads', 'reads_primary')
  gp[is.na(reads_check), reads_check := 0]
  gp <- merge(gp, gametologs, by.x = 'gene_name', by.y = 'x_gene')
  gp <- merge(gp, meta[, .(sample_id, sex)], by = 'sample_id')
  # log2(sex-matched design / alternative): females XX vs XY; males XY (+supplement) vs catalog only.
  # Negative in males = reads the supplement Y partner took from the X gene.
  gp[, log2_primary_vs_check := log2((reads_primary + 1) / (reads_check + 1))]
  gp[, y_gene_masked := grepl('\\*', y_gene)]
  fwrite(gp, file.path(OUT, 'pilot_sexcheck_X_partner_reads.tsv'), sep = '\t')
  fwrite(gp[, .(donors = .N, median_reads_primary = median(reads_primary), median_reads_check = median(reads_check),
                median_log2 = median(log2_primary_vs_check)), by = .(sex, design, gene_name, y_gene, y_gene_masked)][
                  order(sex, y_gene_masked, gene_name)],
         file.path(OUT, 'pilot_sexcheck_X_partner_summary.tsv'), sep = '\t')
  gp[, comparison := fifelse(sex == 'Female', 'Females: XX index vs XY index',
                             'Males: XY index vs XY without chrY supplement')]
  p5 <- ggplot(gp, aes(reorder(paste0(gene_name, ' / ', y_gene), log2_primary_vs_check), log2_primary_vs_check)) +
    geom_hline(yintercept = 0, linewidth = 0.3, color = 'grey50') +
    geom_point(aes(color = y_gene_masked), size = point_size + 0.3, position = position_jitter(width = 0.15, height = 0)) +
    scale_color_manual(values = c(`TRUE` = '#B2182B', `FALSE` = 'grey40'),
                       labels = c(`TRUE` = 'Y partner only via GENCODE supplement', `FALSE` = 'Y partner discovered'),
                       name = NULL) +
    facet_wrap(~comparison, nrow = 1) + coord_flip() +
    labs(title = 'X-partner reads: sex-matched index vs alternative', x = NULL,
         y = 'log2 (sex-matched + 1) / (alternative + 1)') +
    theme_cwow(legend_position = 'bottom')
  save_plot(p5, 'pilot_sexcheck_X_partners', width = 7, height = 3.6)
  # chrY transcripts that drew female reads on the XY index (which X genes leak)
  fY <- merge(Q[chrom == 'chrY' & num_reads > 0],
              S[design == 'female_on_XY_index', .(sample_id, reference, index_set)], by = KEY)
  fwrite(fY[, .(female_reads = sum(num_reads), donors = uniqueN(sample_id)), by = .(reference, transcript_id, gene_id, gene_name, source)][order(-female_reads)],
         file.path(OUT, 'pilot_chrY_transcripts_with_female_reads.tsv'), sep = '\t')
  # supplement genes picked up by males
  fwrite(merge(Q[source == 'gencode_supplement' & num_reads > 0], S[design == 'primary' & sex == 'Male', ..KEY], by = KEY)[
           , .(male_reads = sum(num_reads), donors = uniqueN(sample_id)), by = .(reference, gene_name)][order(-male_reads)],
         file.path(OUT, 'pilot_supplement_genes_male_reads.tsv'), sep = '\t')
}

# ---- associations with RIN and PMI (12 donors: descriptive)
assoc <- R0[, {
  f <- function(x, y) suppressWarnings(cor.test(x, y, method = 'spearman'))
  .(n = .N, rho_assign_RIN = f(assignment_rate, RIN)$estimate, p_assign_RIN = f(assignment_rate, RIN)$p.value,
    rho_assign_PMI = f(assignment_rate, PMI)$estimate, p_assign_PMI = f(assignment_rate, PMI)$p.value,
    rho_map_RIN = f(mapping_rate, RIN)$estimate, rho_map_PMI = f(mapping_rate, PMI)$estimate)
}, by = .(reference)]
fwrite(assoc, file.path(OUT, 'pilot_rate_associations_RIN_PMI.tsv'), sep = '\t')
fwrite(S[, .(donors = .N, mapping_rate = median(mapping_rate), assignment_rate = median(assignment_rate),
             unique_fraction = median(unique_fraction), tx_ge5 = median(tx_ge5), genes_ge1 = median(genes_ge1),
             wall_hours = median(wall_hours), peak_rss_gb = max(peak_rss_gb)), by = .(reference, index_set, design)],
       file.path(OUT, 'pilot_summary_by_reference.tsv'), sep = '\t')
message('Pilot figures and tables: ', OUT)
