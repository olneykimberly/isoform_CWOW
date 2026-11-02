# CWOW Oarfish/IsoMatch differential transcript usage: satuRn replacement
# Run interactively in Posit Workbench: source('04c_DTU_satuRn_Oarfish_IsoMatchMerge_ALL_CONTRASTS.R')
# No DRIMSeq fitting. Reuses the prior DTU filtered count checkpoint when available.
# IMPORTANT: satuRn transcript-level DTU, NOT differential transcript expression.
# ======================== EDITABLE PATHS / SETTINGS ========================
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
DTE_SNAPSHOT <- file.path(ROOT, 'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_174918')
OLD_DTU_DIR <- file.path(ROOT, 'results/DTU_DRIMSeq_pairwise_prop01_gene5_samples10')
OLD_COUNTS <- file.path(ROOT, 'results/DTU_DRIMSeq/DTU_counts.rds')
META_PATH <- file.path(ROOT, 'results/QC_technical_RIN_normalization_CCA',
                       'CWOW_n274_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv')
OUT <- file.path(ROOT, 'results/DTU_satuRn_pairwise_prop01_gene5_samples10')
MIN_ISOFORM_PROP <- 0.01
MIN_GENE_COUNT_PER_SAMPLE <- 5L
MIN_GENE_SAMPLES <- 10L
MIN_ISOFORMS_PER_GENE <- 2L
FDR <- 0.05
RUN_TDP43 <- TRUE
PARALLEL <- TRUE       # Serial is simplest and most robust in Posit Workbench
N_CPUS <- 4L            # Only used if PARALLEL=TRUE
# ==========================================================================

for (pkg in c('data.table','satuRn','SummarizedExperiment','S4Vectors','BiocParallel')) {
  if (!requireNamespace(pkg, quietly=TRUE))
    stop('Missing package ', pkg, '. Install with BiocManager::install("',pkg,'")')
}
suppressPackageStartupMessages({library(data.table); library(SummarizedExperiment)})
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
LOG <- file.path(OUT,'DTU_satuRn.log')
log_msg <- function(...) {
  z <- paste0(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),' | ',paste0(...,collapse=''))
  message(z); cat(z,'\n',file=LOG,append=TRUE)
}
save_atomic <- function(obj,path) {
  tmp <- paste0(path,'.writing')
  saveRDS(obj,tmp,compress=FALSE)
  if (!file.rename(tmp,path)) stop('Could not save ',path)
}
stopifnot(file.exists(file.path(DTE_SNAPSHOT,'disease_model_metadata.tsv')))
md <- as.data.frame(fread(file.path(DTE_SNAPSHOT,'disease_model_metadata.tsv')))
if (!all(c('sample_id','group','sex','run_pair','Age_centered','RIN') %in% names(md)))
  stop('Disease metadata missing required fields')
if (anyDuplicated(md$sample_id)) stop('Duplicate sample IDs')
GROUPS <- c('CONTROL','AD','LBD_S','LBD_AS','LBD_ATS')
md$group <- factor(as.character(md$group), levels=GROUPS)
md$sex <- droplevels(factor(md$sex))
md$run_pair <- droplevels(factor(md$run_pair))
md$Age_centered <- as.numeric(md$Age_centered)
md$RIN <- as.numeric(md$RIN)
if (anyNA(md[,c('group','sex','run_pair','Age_centered','RIN')]))
  stop('Missing values in model covariates: check metadata before proceeding')
rownames(md) <- md$sample_id
sample_ids <- md$sample_id
log_msg('Disease model samples: ',length(sample_ids))

# Reuse the exact filter from the previous DRIMSeq script when possible.
filtered_file <- file.path(OLD_DTU_DIR,'DTU_filtered_counts_prop01_gene5_samples10.rds')
if (file.exists(filtered_file)) {
  log_msg('Reusing previously filtered counts: ',filtered_file)
  wide <- as.data.table(readRDS(filtered_file))
} else {
  log_msg('Filtered checkpoint unavailable; recreating filter from unfiltered counts')
  candidates <- c(file.path(OLD_DTU_DIR,'DTU_counts_unfiltered.rds'), OLD_COUNTS)
  existing <- candidates[file.exists(candidates)]
  if (!length(existing)) stop('No count checkpoint found: ',paste(candidates,collapse='; '))
  wide <- as.data.table(readRDS(existing[1]))
  if (!all(c('gene_id','feature_id',sample_ids) %in% names(wide)))
    stop('Unfiltered checkpoint lacks gene_id, feature_id, or sample columns')
  # Validate against DTE whitelist, avoiding accidental reuse of an incompatible checkpoint.
  ret <- fread(file.path(DTE_SNAPSHOT,'globally_retained_transcripts.tsv.gz'),
               select=c('transcript_id','gene_id'))
  ret <- ret[,if (.N >= 2L) .SD, by=gene_id]
  if (!setequal(wide$feature_id,ret$transcript_id))
    stop('Unfiltered count checkpoint does not match DTE multi-isoform transcript universe')
  x <- as.matrix(wide[,..sample_ids]); storage.mode(x) <- 'double'
  gl <- unique(wide$gene_id); gi <- match(wide$gene_id,gl)
  gm <- rowsum(x,group=gi,reorder=TRUE)
  gene_totals <- rowSums(gm)
  gene_n <- rowSums(gm >= MIN_GENE_COUNT_PER_SAMPLE)
  prop <- rowSums(x)/pmax(gene_totals[gi],1)
  pass <- gene_n[gi] >= MIN_GENE_SAMPLES & prop >= MIN_ISOFORM_PROP & rowSums(x)>0
  n_pass <- tabulate(gi[pass],nbins=length(gl))
  keep <- pass & n_pass[gi] >= MIN_ISOFORMS_PER_GENE
  fwrite(data.table(gene_id=wide$gene_id,feature_id=wide$feature_id,
                    pooled_usage=prop,retained=keep),
         file.path(OUT,'DTU_filter_audit.tsv.gz'),sep='\t')
  wide <- wide[keep]
  rm(x,gm,ret); invisible(gc())
  save_atomic(wide,file.path(OUT,'DTU_filtered_counts_prop01_gene5_samples10.rds'))
}
if (!all(c('gene_id','feature_id',sample_ids) %in% names(wide)))
  stop('Filtered count checkpoint missing required columns or modeled samples')
if (anyDuplicated(wide$feature_id) || anyNA(wide$gene_id)) stop('Invalid transcript/gene IDs')
if (anyNA(wide[,..sample_ids])) stop('Missing counts in checkpoint')
if (any(vapply(wide[,..sample_ids],function(v) any(!is.finite(v) | v<0),logical(1))))
  stop('Non-finite or negative counts')
setorder(wide,gene_id,feature_id)
log_msg('Filtered data: ',nrow(wide),' transcripts / ',uniqueN(wide$gene_id),' genes')
fwrite(wide[,.(gene_id,feature_id)],file.path(OUT,'DTU_filtered_ids.tsv.gz'),sep='\t')

# Convert to a SummarizedExperiment. satuRn expects isoform_id and gene_id in rowData.
make_se <- function(meta) {
  ids <- as.character(meta$sample_id)
  mm <- as.matrix(wide[,..ids]); storage.mode(mm) <- 'numeric'
  rownames(mm) <- wide$feature_id; colnames(mm) <- ids
  if (any(!is.finite(mm)) || any(mm < 0)) stop('Invalid assay counts')
  if (any(abs(mm-round(mm))>1e-8)) {
    log_msg('WARNING: checkpoint contains noninteger values; rounding estimated counts as in previous DTU script')
    mm <- round(mm)
  }
  row_info <- S4Vectors::DataFrame(isoform_id=wide$feature_id,
                                    gene_id=wide$gene_id,row.names=wide$feature_id)
  SummarizedExperiment(assays=list(counts=mm),rowData=row_info,
                       colData=S4Vectors::DataFrame(meta,row.names=ids))
}

# Ten disease contrasts from one adjusted model.
comparisons <- list(
  AD_vs_CONTROL=c('AD','CONTROL'),
  LBD_S_vs_CONTROL=c('LBD_S','CONTROL'),
  LBD_AS_vs_CONTROL=c('LBD_AS','CONTROL'),
  LBD_ATS_vs_CONTROL=c('LBD_ATS','CONTROL'),
  LBD_S_vs_AD=c('LBD_S','AD'),
  LBD_AS_vs_AD=c('LBD_AS','AD'),
  LBD_ATS_vs_AD=c('LBD_ATS','AD'),
  LBD_AS_vs_LBD_S=c('LBD_AS','LBD_S'),
  LBD_ATS_vs_LBD_S=c('LBD_ATS','LBD_S'),
  LBD_ATS_vs_LBD_AS=c('LBD_ATS','LBD_AS'))

run_model <- function(meta,model_name,contrast_list,tdp=FALSE) {
  model_dir <- file.path(OUT,paste0('model_',model_name))
  dir.create(model_dir,recursive=TRUE,showWarnings=FALSE)
  form <- if (tdp) ~0+group+Age_centered+RIN+run_pair+sex+TDP43_status else
                   ~0+group+Age_centered+RIN+run_pair+sex
  design <- model.matrix(form,data=meta)
  if (qr(design)$rank != ncol(design)) stop('Rank deficient ',model_name,' design')
  if (nrow(design) <= ncol(design)) stop('Too few residual degrees of freedom')
  fwrite(as.data.table(meta),file.path(model_dir,'model_metadata.tsv'),sep='\t')
  log_msg('Fitting ',model_name,': ',nrow(meta),' samples, ',ncol(design),' coefficients')
  fit_file <- file.path(model_dir,'satuRn_fit.rds')
  if (file.exists(fit_file)) {
    log_msg('Reusing satuRn fit: ',fit_file)
    se <- readRDS(fit_file)
    if (!identical(colnames(se),as.character(meta$sample_id)) ||
        !identical(rownames(se),as.character(wide$feature_id)))
      stop('Fit checkpoint sample/transcript IDs do not match current inputs')
  } else {
    se <- make_se(meta)
    bp <- if (PARALLEL) BiocParallel::MulticoreParam(workers=N_CPUS) else
                          BiocParallel::SerialParam()
    se <- satuRn::fitDTU(se,formula=form,parallel=PARALLEL,BPPARAM=bp,verbose=TRUE)
    save_atomic(se,fit_file)
    log_msg('Saved fitted ',model_name,' model')
  }
  L <- matrix(0,nrow=ncol(design),ncol=length(contrast_list),
              dimnames=list(colnames(design),names(contrast_list)))
  for (nm in names(contrast_list)) {
    pair <- contrast_list[[nm]]
    if (tdp) {
      if (!'TDP43_statusPositive' %in% rownames(L)) stop('Missing TDP43 coefficient')
      L['TDP43_statusPositive',nm] <- 1
    } else {
      a <- paste0('group',pair[1]); b <- paste0('group',pair[2])
      if (!all(c(a,b) %in% rownames(L))) stop('Missing group coefficient for ',nm)
      L[a,nm] <- 1; L[b,nm] <- -1
    }
  }
  tested_file <- file.path(model_dir,'satuRn_tested.rds')
  if (file.exists(tested_file)) {
    log_msg('Reusing satuRn tested checkpoint: ',tested_file)
    se <- readRDS(tested_file)
    if (!identical(colnames(se),as.character(meta$sample_id)) ||
        !identical(rownames(se),as.character(wide$feature_id)))
      stop('Test checkpoint does not match current inputs')
  } else {
    se <- satuRn::testDTU(se,contrasts=L,diagplot1=FALSE,diagplot2=FALSE,sort=FALSE)
    save_atomic(se,tested_file)
    log_msg('Saved tested ',model_name,' results')
  }
  out_summary <- list()
  for (nm in colnames(L)) {
    dest <- file.path(OUT,nm); dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    resname <- paste0('fitDTUResult_',nm)
    if (!resname %in% names(SummarizedExperiment::rowData(se)))
      stop('Missing satuRn result ',resname)
    rr <- as.data.table(as.data.frame(SummarizedExperiment::rowData(se)[[resname]]))
    if (nrow(rr) != nrow(wide)) stop('satuRn result length mismatch')
    rr[,`:=`(gene_id=wide$gene_id,feature_id=wide$feature_id)]
    setcolorder(rr,c('gene_id','feature_id',setdiff(names(rr),c('gene_id','feature_id'))))
    if (!'pval' %in% names(rr)) stop('satuRn result missing pval: ',nm)
    # satuRn provides regular_FDR and empirical_FDR (when empirical calibration succeeds).
    # Report both, with regular BH as the explicitly selected primary threshold.
    rr[,padj_BH:=p.adjust(pval,method='BH')]
    rr[,significant_BH:=!is.na(padj_BH) & padj_BH < FDR]
    rr[,fit_method:='satuRn_quasibinomial']
    fwrite(rr,file.path(dest,'DTU_transcript_results.tsv.gz'),sep='\t')
    # Gene-level table is descriptive: any significant transcript per gene.
    # This is NOT a formal gene-level omnibus test.
    gene <- rr[,.(n_transcripts_tested=sum(!is.na(pval)),
                  n_significant_transcripts=sum(significant_BH),
                  min_transcript_pvalue=if (all(is.na(pval))) NA_real_ else min(pval,na.rm=TRUE),
                  min_transcript_FDR=if (all(is.na(padj_BH))) NA_real_ else min(padj_BH,na.rm=TRUE)),by=gene_id]
    gene[,any_significant_transcript:=n_significant_transcripts>0L]
    fwrite(gene,file.path(dest,'DTU_gene_descriptive_summary.tsv.gz'),sep='\t')
    s <- data.table(comparison=nm,method='satuRn_quasibinomial',n_samples=nrow(meta),
                    n_genes_input=uniqueN(wide$gene_id),n_transcripts_input=nrow(wide),
                    n_transcripts_tested=sum(!is.na(rr$pval)),
                    n_transcripts_unavailable=sum(is.na(rr$pval)),
                    n_significant_transcripts=sum(rr$significant_BH),
                    n_genes_with_significant_transcript=sum(gene$any_significant_transcript),
                    fdr=FDR,results_complete=all(!is.na(rr$pval)))
    fwrite(s,file.path(dest,'DTU_summary.tsv'),sep='\t')
    log_msg('COMPLETE ',nm,' tested=',s$n_transcripts_tested,' unavailable=',
            s$n_transcripts_unavailable,' significant=',s$n_significant_transcripts)
    out_summary[[nm]] <- s
  }
  rbindlist(out_summary)
}

summary_list <- list(run_model(md,'disease',comparisons))

# Separate TDP43 contrast, adjusted for neuropathological group and other covariates.
if (RUN_TDP43) {
  if (!file.exists(META_PATH)) stop('Missing TDP43 metadata: ',META_PATH)
  orig <- fread(META_PATH)
  if (!all(c('sample_id','TDP.43') %in% names(orig)))
    stop('Missing sample_id or TDP.43 in original metadata')
  if (anyDuplicated(orig$sample_id)) stop('Duplicate TDP43 metadata sample IDs')
  status <- suppressWarnings(as.numeric(orig[['TDP.43']]))
  lookup <- setNames(status,orig$sample_id)
  tmd <- md
  tmd$TDP43 <- unname(lookup[tmd$sample_id])
  tmd <- tmd[!is.na(tmd$TDP43) & tmd$TDP43 %in% c(0,1),,drop=FALSE]
  tmd$TDP43_status <- factor(ifelse(tmd$TDP43==1,'Positive','Negative'),
                             levels=c('Negative','Positive'))
  tmd$group <- droplevels(tmd$group)
  tmd$sex <- droplevels(tmd$sex)
  tmd$run_pair <- droplevels(tmd$run_pair)
  if (any(table(tmd$TDP43_status)<3L)) stop('Fewer than 3 samples in one TDP43 status')
  summary_list[[2]] <- run_model(tmd,'TDP43',
      list(TDP43_positive_vs_negative=c('Positive','Negative')),tdp=TRUE)
}
all_summary <- rbindlist(summary_list,fill=TRUE)
fwrite(all_summary,file.path(OUT,'DTU_all_comparisons_summary.tsv'),sep='\t')
writeLines(c(
  'CWOW Oarfish/IsoMatch satuRn DTU; no DRIMSeq model fitting.',
  paste('DTE snapshot:',DTE_SNAPSHOT),
  paste('Previous DTU count checkpoint:',filtered_file),
  'Filter: pooled isoform usage >=1%, gene count >=5 in >=10 samples, >=2 isoforms per gene.',
  'Disease design: ~0+group+Age_centered+RIN+run_pair+sex; 10 contrasts.',
  'TDP43 design additionally includes TDP43_status; status Positive versus Negative.',
  'Primary transcript-level calls: satuRn pval with BH adjustment (padj_BH).',
  'satuRn estimates are natural-log odds-ratio effects, not log2 fold changes.',
  'Gene-level summaries count genes with >=1 BH-significant transcript; NOT formal gene-level omnibus FDR.',
  'NA p-values indicate unavailable transcript tests and must not be interpreted as nonsignificant.',
  'Oarfish estimated counts are rounded to integers when needed.',
  'Check empirical calibration and model diagnostics before interpreting results.'
),file.path(OUT,'DTU_ANALYSIS_README.txt'))
log_msg('DONE. Output: ',OUT)
print(all_summary)
