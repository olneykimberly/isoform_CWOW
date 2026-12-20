# Check SQANTI3 short-read-supported filtering completion for every cohort sample.
# Source interactively in Posit Workbench on the HPC filesystem.

library(data.table)

# ---- Paths (relative to the repository root) ----
ROOT <- here::here()   # repository root (contains isoform_CWOW.Rproj)
MANIFEST <- file.path(ROOT, 'metadata', 'CWOW_full_long_read_cohort_n276.csv')
RESULTS_DIR <- file.path(ROOT, 'results', '02_grandcanyon_discovery', 'grandcanyon_results')
OUT_DIR <- file.path(ROOT, 'results', '02_grandcanyon_discovery', 'SQANTI3_with_sr_completion_check')
# --------------------------

if (!file.exists(MANIFEST)) stop('Manifest not found: ', MANIFEST)
if (!dir.exists(RESULTS_DIR)) stop('Results directory not found: ', RESULTS_DIR)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

manifest <- fread(MANIFEST)
if (!'Study-Subject-ID' %in% names(manifest)) stop('Manifest needs Study-Subject-ID column')
ids <- trimws(as.character(manifest[['Study-Subject-ID']]))
if (anyNA(ids) || any(!nzchar(ids))) stop('Manifest has missing sample IDs')
if (anyDuplicated(ids)) warning('Duplicate Study-Subject-ID values in manifest; results retain all rows')

# Example:
# NA98041-LBD-ATS -> CWOW_NA98041-LBD-ATS
# results/CWOW_NA98041/CWOW_NA98041/rna/isoforms/isoseq/
#   CWOW_NA98041-LBD-ATS/CWOW_NA98041-LBD-ATS.sqanti3_with_sr.filtered.gtf
sample_id <- ifelse(startsWith(ids, 'CWOW_'), ids, paste0('CWOW_', ids))
donor_id <- sub('-.*$', '', sample_id)
expected_gtf <- file.path(RESULTS_DIR, donor_id, donor_id,
                          'rna', 'isoforms', 'isoseq', sample_id,
                          paste0(sample_id, '.sqanti3_with_sr.filtered.gtf'))

report <- data.table(
  manifest_id = ids,
  sample_id = sample_id,
  expected_gtf = expected_gtf,
  complete = file.exists(expected_gtf)
)
report[, status := fifelse(complete, 'Complete', 'Missing')]
report[, file_size_bytes := as.numeric(file.info(expected_gtf)$size)]
setcolorder(report, c('manifest_id', 'sample_id', 'status', 'complete',
                      'file_size_bytes', 'expected_gtf'))

fwrite(report, file.path(OUT_DIR, 'SQANTI3_with_sr_all_samples.tsv'), sep = '\t')
fwrite(report[status == 'Missing'], file.path(OUT_DIR, 'SQANTI3_with_sr_missing_samples.tsv'), sep = '\t')
fwrite(report[status == 'Complete'], file.path(OUT_DIR, 'SQANTI3_with_sr_complete_samples.tsv'), sep = '\t')

cat('\nSQANTI3 WITH-SR COMPLETION\n')
cat('Manifest rows: ', nrow(report), '\n', sep = '')
cat('Complete:      ', sum(report$complete), '\n', sep = '')
cat('Missing:       ', sum(!report$complete), '\n\n', sep = '')
if (any(!report$complete)) {
  cat('Samples missing the expected filtered GTF:\n')
  print(report[status == 'Missing', .(sample_id)], nrows = Inf)
}
cat('\nReports saved to: ', OUT_DIR, '\n', sep = '')
