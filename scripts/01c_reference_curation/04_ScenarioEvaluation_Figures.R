# CWOW 01c step 04: supplementary figures and tests for the cohort confidence scenarios.
# Source in Posit Workbench (or Rscript). Reads the tables written by 03_ScenarioEvaluation.py.
# Scenario = >= N FL reads in each of >= M independent donors (276 donors).
# Paths, cohort, colors and plot style come from cwow_plot_functions.R.

source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
# EVAL / OUT may be set before sourcing (e.g. for a test run)
if (!exists('EVAL')) EVAL <- file.path(CURATION_DIR, '02_scenario_evaluation')
if (!exists('OUT')) OUT <- file.path(CURATION_RESULTS, '01_scenario_evaluation')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(file.path(EVAL, '.done'))) stop('Run 03_ScenarioEvaluation.slurm first: ', EVAL)

summ <- fread(file.path(EVAL, 'scenario_summary.tsv'))
bycat <- fread(file.path(EVAL, 'scenario_by_category.tsv'))
tpg <- fread(file.path(EVAL, 'transcripts_per_gene.tsv'))
donor <- fread(file.path(EVAL, 'per_donor_retention.tsv'))
dcat <- fread(file.path(EVAL, 'per_donor_category.tsv.gz'))
chrY <- fread(file.path(EVAL, 'chrY_fl_by_donor.tsv'))
meta <- read_cwow_metadata()
stopifnot(setequal(donor$sample_id, meta$sample_id))
summ[, scen := as_scenario_factor(scenario)]
bycat[, scen := as_scenario_factor(scenario)]
tpg[, scen := as_scenario_factor(scenario)]

# ---- 1. Overall retention: transcripts, genes, FL reads ------------------------------
ov <- melt(summ, id.vars = c('scenario', 'scen'),
           measure.vars = list(pct = c('pct_transcripts', 'pct_genes', 'pct_fl_reads'),
                               n = c('transcripts', 'genes', 'fl_reads')),
           variable.name = 'metric')
ov[, metric := factor(c('Transcripts', 'Genes', 'FL reads')[metric], levels = c('Transcripts', 'Genes', 'FL reads'))]
p1 <- ggplot(ov[scen != 'Unfiltered'], aes(scen, pct, fill = scen)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = label_comma(accuracy = 1, scale_cut = cut_short_scale())(n)),
            vjust = -0.3, size = (font_size - 2) / .pt) +
  facet_wrap(~metric, nrow = 1) + scale_fill_scenario(guide = 'none') +
  scale_y_continuous(limits = c(0, 105), labels = function(x) paste0(x, '%')) +
  labs(title = 'Retention by cohort confidence scenario', x = NULL, y = 'Retained (% of unfiltered)') +
  theme_cwow() + theme_rotate_x()
save_plot(p1, 'retention_transcripts_genes_FL', width = 6, height = 2.4)

# ---- 2. Structural category composition and per-category retention ------------------
bycat[, cat := as_category_factor(structural_category)]
bc <- bycat[, .(transcripts = sum(transcripts), fl_reads = sum(fl_reads),
                pct_of_scenario_transcripts = sum(pct_of_scenario_transcripts)), by = .(scen, cat)]
p2 <- ggplot(bc, aes(scen, pct_of_scenario_transcripts, fill = cat)) + geom_col(width = 0.75) +
  scale_fill_category() + scale_y_continuous(labels = function(x) paste0(x, '%')) +
  labs(title = 'Structural categories retained', x = NULL, y = 'Transcripts (%)') +
  theme_cwow(legend_position = 'right') + theme_rotate_x()
save_plot(p2, 'category_composition', width = 4, height = 2.6)
base <- bc[scen == 'Unfiltered', .(cat, tx0 = transcripts, fl0 = fl_reads)]
bc <- merge(bc, base, by = 'cat')
bcl <- melt(bc[scen != 'Unfiltered'], id.vars = c('scen', 'cat'), measure.vars = list(c('transcripts', 'fl_reads'), c('tx0', 'fl0')),
            value.name = c('n', 'n0'), variable.name = 'metric')
bcl[, metric := factor(c('Transcripts', 'FL reads')[metric], levels = c('Transcripts', 'FL reads'))]
p3 <- ggplot(bcl[n0 > 0], aes(cat, 100 * n / n0, color = scen, group = scen)) +
  geom_line(linewidth = line_width) + geom_point(size = point_size) + facet_wrap(~metric) +
  scale_color_scenario() + scale_y_log10(labels = function(x) paste0(x, '%')) +
  labs(title = 'Retention within each structural category', x = NULL, y = 'Retained (% of category, log)') +
  theme_cwow(legend_position = 'right') + theme_rotate_x()
save_plot(p3, 'category_retention', width = 6, height = 2.6)

# ---- 3. Transcripts per gene ---------------------------------------------------------
tpg[, bin := cut(transcripts_per_gene, c(0, 1, 2, 5, 10, 20, Inf), labels = c('1', '2', '3-5', '6-10', '11-20', '>20'))]
tb <- tpg[, .(genes = sum(genes)), by = .(scen, bin)][, pct := 100 * genes / sum(genes), by = scen]
p4 <- ggplot(tb, aes(scen, pct, fill = bin)) + geom_col(width = 0.75) +
  scale_fill_viridis_d(name = 'Transcripts\nper gene', direction = -1) +
  scale_y_continuous(labels = function(x) paste0(x, '%')) +
  labs(title = 'Transcripts per gene', x = NULL, y = 'Genes (%)') +
  theme_cwow(legend_position = 'right') + theme_rotate_x()
save_plot(p4, 'transcripts_per_gene', width = 3.6, height = 2.5)

# ---- 4. Per-donor FL retention and ISM abundance -------------------------------------
ism <- dcat[as_category_factor(structural_category) == 'ISM', .(ism_fl = sum(fl_reads)), by = .(sample_id, scenario)]
dd <- merge(donor, ism, by = c('sample_id', 'scenario'), all.x = TRUE)
dd[is.na(ism_fl), ism_fl := 0]
dd[, ism_pct := 100 * ism_fl / pmax(1, retained_fl)]
dd <- merge(dd, meta, by = 'sample_id')
dd[, scen := as_scenario_factor(scenario)]
fwrite(dd, file.path(OUT, 'per_donor_retention_with_metadata.tsv'), sep = '\t')
df <- dd[scen != 'Unfiltered']

p5 <- ggplot(df, aes(scen, pct_fl_retained, fill = scen)) +
  geom_boxplot(width = box_width, outlier.size = 0.3, linewidth = 0.3) + scale_fill_scenario(guide = 'none') +
  labs(title = 'FL reads retained per donor', x = NULL, y = 'FL reads retained (%)') + theme_cwow() + theme_rotate_x()
save_plot(p5, 'donor_FL_retention', width = 3, height = 2.4)
p6 <- make_group_boxplot(df, 'pct_fl_retained', 'FL reads retained (%)', facet = 'scen', ncol = 3,
                         y_labels = waiver(), title = 'FL retention by group') + theme_rotate_x()
save_plot(p6, 'donor_FL_retention_by_group', width = 6, height = 4)
p7 <- ggplot(df, aes(sex, pct_fl_retained, fill = sex)) +
  geom_boxplot(width = box_width, outlier.shape = NA, linewidth = 0.3, alpha = 0.6) +
  geom_jitter(aes(color = sex), width = 0.15, size = point_size, alpha = point_alpha) +
  facet_wrap(~scen, scales = 'free_y', ncol = 3) + scale_fill_sex(guide = 'none') + scale_color_sex(guide = 'none') +
  labs(title = 'FL retention by sex', x = NULL, y = 'FL reads retained (%)') + theme_cwow()
save_plot(p7, 'donor_FL_retention_by_sex', width = 4.5, height = 3.6)

scatter <- function(d, x, y, xlab, ylab, title, logx = FALSE) {
  d <- d[is.finite(get(x)) & !is.na(get(x))]
  p <- ggplot(d, aes(.data[[x]], .data[[y]])) +
    geom_point(aes(color = group), size = point_size, alpha = point_alpha) +
    geom_smooth(method = 'lm', formula = y ~ x, color = 'black', linewidth = line_width, se = TRUE) +
    facet_wrap(~scen, scales = 'free_y', ncol = 3) + scale_color_group(name = NULL) +
    labs(title = title, x = xlab, y = ylab) + theme_cwow()
  if (logx) p <- p + scale_x_log10()
  p
}
save_plot(scatter(df, 'RIN', 'pct_fl_retained', 'RIN', 'FL reads retained (%)', 'FL retention vs RIN'),
          'donor_FL_retention_vs_RIN', width = 5.5, height = 4)
save_plot(scatter(df, 'PMI', 'pct_fl_retained', 'PMI (h, log)', 'FL reads retained (%)', 'FL retention vs PMI', TRUE),
          'donor_FL_retention_vs_PMI', width = 5.5, height = 4)
save_plot(scatter(dd, 'RIN', 'ism_pct', 'RIN', 'ISM FL reads (% of retained)', 'ISM abundance vs RIN'),
          'donor_ISM_fraction_vs_RIN', width = 5.5, height = 5)
save_plot(scatter(dd, 'PMI', 'ism_pct', 'PMI (h, log)', 'ISM FL reads (% of retained)', 'ISM abundance vs PMI', TRUE),
          'donor_ISM_fraction_vs_PMI', width = 5.5, height = 5)

# ---- 5. Association tests per scenario -----------------------------------------------
tests <- rbindlist(lapply(split(dd, by = 'scenario'), function(d) {
  rbindlist(lapply(c('pct_fl_retained', 'ism_pct'), function(y) {
    v <- d[[y]]
    if (sd(v, na.rm = TRUE) == 0) return(NULL)   # e.g. unfiltered retention is 100% everywhere
    m <- lm(reformulate(c('group', 'sex', 'RIN'), y), data = d)
    a <- anova(m)
    dpmi <- d[!is.na(PMI)]
    mp <- lm(reformulate(c('group', 'sex', 'RIN', 'log10(PMI)'), y), data = dpmi)
    cf <- summary(mp)$coefficients
    data.table(scenario = d$scenario[1], outcome = y, n = nrow(d), n_with_PMI = nrow(dpmi),
               kruskal_group_p = kruskal.test(v ~ d$group)$p.value,
               wilcox_sex_p = wilcox.test(v ~ d$sex)$p.value,
               spearman_RIN_rho = cor(v, d$RIN, method = 'spearman', use = 'complete.obs'),
               spearman_RIN_p = suppressWarnings(cor.test(v, d$RIN, method = 'spearman'))$p.value,
               spearman_PMI_rho = cor(dpmi[[y]], dpmi$PMI, method = 'spearman'),
               spearman_PMI_p = suppressWarnings(cor.test(dpmi[[y]], dpmi$PMI, method = 'spearman'))$p.value,
               lm_group_F_p = a['group', 'Pr(>F)'], lm_sex_p = a['sex', 'Pr(>F)'], lm_RIN_p = a['RIN', 'Pr(>F)'],
               lm_RIN_beta = coef(m)[['RIN']],
               lm_PMI_beta = cf['log10(PMI)', 'Estimate'], lm_PMI_p = cf['log10(PMI)', 'Pr(>|t|)'])
  }))
}))
tests[, scenario := factor(scenario, levels = scenario_levels)]
setorder(tests, outcome, scenario)
fwrite(tests, file.path(OUT, 'association_tests_group_sex_RIN_PMI.tsv'), sep = '\t')

# ---- 6. Tables and sex-chromosome check ----------------------------------------------
fwrite(summ[, !'scen'], file.path(OUT, 'scenario_summary.tsv'), sep = '\t')
fwrite(bycat[, !c('scen', 'cat')], file.path(OUT, 'scenario_by_category.tsv'), sep = '\t')
chrY[, sex := tools::toTitleCase(tolower(sex))]
fwrite(chrY[, .(donors = .N, donors_with_chrY_nonPAR_fl = sum(chrY_nonPAR_fl > 0),
                median_chrY_nonPAR_fl = median(chrY_nonPAR_fl), max_chrY_nonPAR_fl = max(chrY_nonPAR_fl),
                total_chrY_PAR_fl = sum(chrY_PAR_fl_before_merge)), by = sex],
       file.path(OUT, 'chrY_FL_by_sex.tsv'), sep = '\t')
message('Figures and tables: ', OUT)
