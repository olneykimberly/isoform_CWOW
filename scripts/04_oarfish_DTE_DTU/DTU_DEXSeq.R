# 09 | DEXSeq differential transcript usage (S4-safe export fix) from filtered Oarfish/IsoMatch counts
# Run interactively in Posit Workbench: source('/path/to/09_DTU_DEXSeq_Oarfish_IsoMatch_Pairwise.R')
# One IsoMatch transcript = one DEXSeq feature ('exon'); IsoMatch gene = feature group.
# This is transcript-adapted DEXSeq, NOT conventional exon-bin analysis.
# No refitting of Oarfish quantification or DTE is performed.

# ----------------------------- EDITABLE SETTINGS ----------------------------
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
SNAPSHOT <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_174918')
DRIMSEQ_DIR <- file.path(ROOT,'results/DTU_DRIMSeq_pairwise_prop01_gene5_samples10')
COUNTS_RDS <- file.path(DRIMSEQ_DIR,'DTU_filtered_counts_prop01_gene5_samples10.rds')
META_PATH <- file.path(ROOT,'results/QC_technical_RIN_normalization_CCA',
                       'CWOW_n274_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv')
OUT <- file.path(ROOT,'results/DTU_DEXSeq_Oarfish_IsoMatch_pairwise')
FDR <- 0.05
# Additional expression filtering, applied INDEPENDENTLY to each disease pair:
MIN_TX_COUNT <- 5L                # transcript count threshold per donor
MIN_TX_SAMPLES <- 5L              # >=5 donors with >=5 counts per transcript
MIN_GENE_COUNT <- 10L             # gene total threshold per donor
MIN_GENE_SAMPLES <- 10L           # >=10 donors with >=10 gene counts
MIN_ISOFORMS <- 2L                # genes require >=2 surviving transcripts
MIN_POOLED_USAGE <- 0.01          # optional extra pooled-usage safeguard
N_CPUS <- 4L                      # DEXSeq memory can be substantial
RUN_TDP43 <- TRUE                 # if TDP43 metadata and >=3 donors/status available
SKIP_EXISTING <- TRUE
# ----------------------------------------------------------------------------
for (pkg in c('data.table','DEXSeq','DESeq2','BiocParallel','SummarizedExperiment')) {
  if (!requireNamespace(pkg,quietly=TRUE)) stop('Missing package: ',pkg)
}
suppressPackageStartupMessages({library(data.table);library(DEXSeq)})
# Fail immediately if the installed DEXSeq API is incompatible.
required_dexseq_functions <- c('DEXSeqDataSet','estimateSizeFactors',
  'estimateDispersions','testForDEU','DEXSeqResults')
missing_dexseq_functions <- setdiff(required_dexseq_functions,
  getNamespaceExports('DEXSeq'))
if (length(missing_dexseq_functions)) stop('Installed DEXSeq lacks exported functions: ',
  paste(missing_dexseq_functions,collapse=', '),
  '. Check Bioconductor/DEXSeq installation before running.')
message('DEXSeq version: ',as.character(utils::packageVersion('DEXSeq')))
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,'DEXSeq_run.log')
logmsg <- function(...) {
  z <- paste0(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),' | ',paste0(...,collapse=''))
  message(z); cat(z,'\n',file=LOG,append=TRUE)
}
alloc <- suppressWarnings(as.integer(Sys.getenv('SLURM_CPUS_PER_TASK','')))
if (!is.na(alloc) && N_CPUS>alloc) stop('N_CPUS exceeds SLURM allocation')
BP <- if (.Platform$OS.type=='unix' && N_CPUS>1L)
  BiocParallel::MulticoreParam(workers=N_CPUS,stop.on.error=TRUE) else
  BiocParallel::SerialParam()

COMPARISONS <- list(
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

if (!file.exists(COUNTS_RDS)) stop('Missing filtered Oarfish counts checkpoint: ',COUNTS_RDS)
md_file <- file.path(SNAPSHOT,'disease_model_metadata.tsv')
if (!file.exists(md_file)) stop('Missing cohort metadata: ',md_file)
md <- as.data.frame(fread(md_file))
needed <- c('sample_id','group','Age_centered','RIN','run_pair','sex')
if (!all(needed %in% names(md))) stop('Metadata missing: ',paste(setdiff(needed,names(md)),collapse=', '))
if (anyDuplicated(md$sample_id)) stop('Duplicate metadata sample IDs')
md$sample_id <- as.character(md$sample_id)
md$group <- factor(as.character(md$group),levels=c('CONTROL','AD','LBD_S','LBD_AS','LBD_ATS'))
md$Age_centered <- as.numeric(md$Age_centered)
md$RIN <- as.numeric(md$RIN)
md$run_pair <- factor(md$run_pair)
md$sex <- factor(md$sex)
if (anyNA(md[,needed])) stop('Missing values in disease model metadata; resolve before modeling')
rownames(md) <- md$sample_id

logmsg('Reading filtered Oarfish count checkpoint: ',COUNTS_RDS)
wide <- as.data.table(readRDS(COUNTS_RDS))
if (!all(c('gene_id','feature_id') %in% names(wide))) stop('Count checkpoint missing gene_id / feature_id')
if (anyDuplicated(wide$feature_id)) stop('Duplicate transcript IDs in count checkpoint')
if (!all(md$sample_id %in% names(wide))) stop('Count checkpoint missing modeled samples')
wide[,`:=`(gene_id=as.character(gene_id),feature_id=as.character(feature_id))]
logmsg('Checkpoint contains ',nrow(wide),' transcripts, ',uniqueN(wide$gene_id),' genes')

# Build one pair-specific filtered count matrix. Filtering is based ONLY on the
# samples in that comparison (or TDP-43 subset), not on other disease groups.
filter_for_model <- function(tab, sample_ids) {
  if (!all(sample_ids %in% names(tab))) stop('Missing sample count columns')
  x <- as.matrix(tab[,..sample_ids]); storage.mode(x) <- 'numeric'
  if (anyNA(x) || any(!is.finite(x)) || any(x<0)) stop('Invalid counts')
  if (any(abs(x-round(x))>1e-6)) stop('DEXSeq requires integer counts')
  gi <- match(tab$gene_id,unique(tab$gene_id))
  gm <- rowsum(x,group=gi,reorder=TRUE)
  # rowsum orders numeric group indices; the following indexing matches gi.
  gene_ok <- rowSums(gm>=MIN_GENE_COUNT)>=MIN_GENE_SAMPLES
  gene_total <- rowSums(gm)
  tx_total <- rowSums(x)
  tx_ok <- rowSums(x>=MIN_TX_COUNT)>=MIN_TX_SAMPLES
  pooled <- tx_total/pmax(gene_total[gi],1)
  keep0 <- tx_ok & gene_ok[gi] & pooled>=MIN_POOLED_USAGE & tx_total>0
  surviving <- tabulate(gi[keep0],nbins=nrow(gm))
  keep <- keep0 & surviving[gi]>=MIN_ISOFORMS
  audit <- data.table(gene_id=tab$gene_id,feature_id=tab$feature_id,
    transcript_total=tx_total,pooled_usage=pooled,
    n_samples_tx_ge_threshold=rowSums(x>=MIN_TX_COUNT),
    n_samples_gene_ge_threshold=rowSums(gm>=MIN_GENE_COUNT)[gi],
    retained=keep)
  out <- x[keep,,drop=FALSE]
  rownames(out) <- tab$feature_id[keep]
  storage.mode(out) <- 'integer'
  list(counts=out,feature_id=tab$feature_id[keep],gene_id=tab$gene_id[keep],audit=audit)
}

# DEXSeq models transcript-versus-other-transcripts within each gene.
# sample absorbs all sample-level main effects. Interactions with exon/feature
# are necessary to adjust relative usage for age, RIN, run pair, and sex.
# For disease pair, group factor is reference group then target group.
fit_comparison <- function(name,meta,group_variable,reference,target,
                           adjust_for_group=FALSE) {
  dest <- file.path(OUT,name)
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  fp <- file.path(dest,'DEXSeq_transcript_results.tsv.gz')
  sp <- file.path(dest,'DEXSeq_summary.tsv')
  if (SKIP_EXISTING && all(file.exists(c(fp,sp)))) {
    logmsg('SKIP completed: ',name);return(fread(sp))
  }
  samples <- as.character(meta$sample_id)
  logmsg('START ',name,' samples=',length(samples))
  ff <- filter_for_model(wide,samples)
  fwrite(ff$audit,file.path(dest,'additional_filter_audit.tsv.gz'),sep='\t')
  if (!length(ff$feature_id)) stop('No transcripts survive additional filtering for ',name)
  logmsg('Filtered: ',length(ff$feature_id),' transcripts / ',uniqueN(ff$gene_id),' genes')
  meta <- as.data.frame(meta)
  meta$sample_id <- as.character(meta$sample_id)
  meta$group <- droplevels(factor(meta$group))
  meta$sex <- droplevels(factor(meta$sex))
  meta$run_pair <- droplevels(factor(meta$run_pair))
  meta[[group_variable]] <- factor(as.character(meta[[group_variable]]),levels=c(reference,target))
  if (anyNA(meta[[group_variable]])) stop('Unexpected group values for ',name)
  rownames(meta) <- meta$sample_id
  if (!identical(colnames(ff$counts),meta$sample_id)) stop('Sample order mismatch')
  if (any(table(meta[[group_variable]])<3L)) stop('Fewer than 3 samples in one tested group')
  if (nlevels(meta$sex)<2L || nlevels(meta$run_pair)<2L)
    logmsg('WARNING: a covariate has only one level; model cannot estimate its interaction')

  # Use only covariates with variation in this subset; omitted covariates
  # are logged and cannot be claimed as adjusted for in that contrast.
  covars <- c('Age_centered','RIN','sex','run_pair')
  if (adjust_for_group) covars <- c(covars,'group')
  variable <- vapply(covars,function(v) length(unique(meta[[v]]))>1L,logical(1))
  omitted <- covars[!variable]
  if (length(omitted)) logmsg('WARNING ',name,' invariant covariates omitted: ',paste(omitted,collapse=', '))
  covars <- covars[variable]
  # Use syntactically simple interaction terms; sample-level main effects
  # are already absorbed by the sample fixed effects.
  base_terms <- c('sample','exon',paste0(covars,':exon'))
  test_term <- paste0(group_variable,':exon')
  full <- as.formula(paste('~',paste(c(base_terms,test_term),collapse=' + ')))
  reduced <- as.formula(paste('~',paste(base_terms,collapse=' + ')))
  logmsg('FULL: ',deparse(full));logmsg('REDUCED: ',deparse(reduced))

  # DEXSeqDataSet constructs transcript-versus-other-transcripts usage bins.
  dxd <- DEXSeq::DEXSeqDataSet(
    countData=ff$counts,
    sampleData=meta,
    design=full,
    featureID=ff$feature_id,
    groupID=ff$gene_id)
  # Check estimability BEFORE fitting, using expanded sample/exon design.
  # DEXSeq may further reject a model if there is insufficient information.
  dxd <- DEXSeq::estimateSizeFactors(dxd)
  dxd <- DEXSeq::estimateDispersions(dxd,BPPARAM=BP)
  dxd <- DEXSeq::testForDEU(dxd,fullModel=full,reducedModel=reduced,BPPARAM=BP)
  # DEXSeqResults is an S4 DataFrame with optional list/S4 columns.
  # Export only scalar atomic columns; feature and group IDs are taken from
  # the original DEXSeqResults and preserved without changing row order.
  dxr <- DEXSeq::DEXSeqResults(dxd)
  required <- c('groupID','featureID','pvalue','padj')
  if (!all(required %in% colnames(dxr)))
    stop('Unexpected DEXSeq results schema: ',paste(colnames(dxr),collapse=', '))
  scalar_cols <- vapply(colnames(dxr),function(nm) {
    v <- dxr[[nm]]
    is.atomic(v) && is.null(dim(v)) && length(v)==nrow(dxr)
  },logical(1))
  export_cols <- colnames(dxr)[scalar_cols]
  if (!all(required %in% export_cols))
    stop('Required DEXSeq result columns are not scalar: ',
         paste(setdiff(required,export_cols),collapse=', '))
  omitted_cols <- setdiff(colnames(dxr),export_cols)
  if (length(omitted_cols)) logmsg('Omitting non-tabular DEXSeq columns from TSV: ',
                                  paste(omitted_cols,collapse=', '))
  dr <- as.data.table(lapply(export_cols,function(nm) as.vector(dxr[[nm]])))
  setnames(dr,export_cols)
  setnames(dr,c('groupID','featureID'),c('gene_id','feature_id'))
  rm(dxr)
  # The statistical fit is expensive; save the scalar results before any
  # additional descriptive calculations, so a later failure can be diagnosed.
  fwrite(dr,file.path(dest,'DEXSeq_raw_scalar_results.tsv.gz'),sep='\t')

  # Descriptive direction from mean of donor-level within-gene proportions.
  # This is NOT a signed DEXSeq model coefficient.
  prop <- ff$counts
  group_idx <- match(ff$gene_id,unique(ff$gene_id))
  gsum <- rowsum(prop,group=group_idx,reorder=TRUE)
  prop <- prop/pmax(gsum[group_idx,,drop=FALSE],1)
  ref_ids <- which(meta[[group_variable]]==reference)
  tgt_ids <- which(meta[[group_variable]]==target)
  mean_ref <- rowMeans(prop[,ref_ids,drop=FALSE])
  mean_tgt <- rowMeans(prop[,tgt_ids,drop=FALSE])
  directions <- data.table(feature_id=ff$feature_id,
    mean_usage_reference=mean_ref,mean_usage_target=mean_tgt,
    delta_usage_percentage_points=100*(mean_tgt-mean_ref))
  dr <- merge(dr,directions,by='feature_id',all.x=TRUE,sort=FALSE)
  dr[,usage_direction:=fifelse(delta_usage_percentage_points>0,'Increased usage',
     fifelse(delta_usage_percentage_points<0,'Decreased usage','No mean change'))]
  dr[,`:=`(comparison=name,reference=reference,target=target,
           test_method='DEXSeq transcript-adapted feature-level LRT')]
  fwrite(dr,fp,sep='\t')
  # Gene table is DESCRIPTIVE only: min transcript p-value is not a
  # gene-level calibrated test and must not be reported as gene-level FDR.
  gs <- dr[,.(n_transcripts_tested=.N,
              n_significant_transcripts=sum(!is.na(padj)&padj<FDR),
              min_transcript_pvalue=if(all(is.na(pvalue))) NA_real_ else min(pvalue,na.rm=TRUE)),by=gene_id]
  fwrite(gs,file.path(dest,'DEXSeq_gene_descriptive_summary.tsv.gz'),sep='\t')
  summary <- data.table(comparison=name,n_samples=nrow(meta),
    n_genes_tested=uniqueN(ff$gene_id),n_transcripts_tested=nrow(dr),
    n_significant_transcripts=sum(!is.na(dr$padj)&dr$padj<FDR),
    n_increased=sum(!is.na(dr$padj)&dr$padj<FDR & dr$delta_usage_percentage_points>0,na.rm=TRUE),
    n_decreased=sum(!is.na(dr$padj)&dr$padj<FDR & dr$delta_usage_percentage_points<0,na.rm=TRUE),
    adjusted_covariates=paste(covars,collapse=';'),
    omitted_invariant_covariates=paste(omitted,collapse=';'),
    fdr=FDR)
  fwrite(summary,sp,sep='\t')
  logmsg('DONE ',name,' significant=',summary$n_significant_transcripts)
  rm(dxd,dr,ff);invisible(gc())
  summary
}

summaries <- list()
for (nm in names(COMPARISONS)) {
  pair <- COMPARISONS[[nm]]
  sub <- md[as.character(md$group) %in% pair,,drop=FALSE]
  sub$test_group <- factor(as.character(sub$group),levels=c(pair[2],pair[1]))
  ans <- tryCatch(fit_comparison(nm,sub,'test_group',pair[2],pair[1]),
                  error=function(e) {logmsg('FAILED ',nm,': ',conditionMessage(e));NULL})
  if (!is.null(ans)) summaries[[nm]] <- ans
}

if (RUN_TDP43) {
  if (!file.exists(META_PATH)) {
    logmsg('TDP43 SKIPPED: metadata file not found')
  } else {
    orig <- fread(META_PATH)
    if (!all(c('sample_id','TDP.43') %in% names(orig))) {
      logmsg('TDP43 SKIPPED: sample_id or TDP.43 missing')
    } else {
      if (anyDuplicated(orig$sample_id)) stop('Duplicate TDP metadata IDs')
      lookup <- setNames(suppressWarnings(as.numeric(orig[['TDP.43']])),as.character(orig$sample_id))
      tmd <- md
      tmd$TDP43 <- unname(lookup[tmd$sample_id])
      tmd <- tmd[!is.na(tmd$TDP43) & tmd$TDP43 %in% c(0,1),,drop=FALSE]
      tmd$TDP43_status <- factor(ifelse(tmd$TDP43==1,'Positive','Negative'),
                                  levels=c('Negative','Positive'))
      tmd$group <- droplevels(tmd$group)
      if (all(table(tmd$TDP43_status)>=3L)) {
        ans <- tryCatch(fit_comparison('TDP43_positive_vs_negative',tmd,
                        'TDP43_status','Negative','Positive',adjust_for_group=TRUE),
                        error=function(e) {logmsg('FAILED TDP43: ',conditionMessage(e));NULL})
        if (!is.null(ans)) summaries[['TDP43_positive_vs_negative']] <- ans
      } else logmsg('TDP43 SKIPPED: <3 samples in one TDP43 status')
    }
  }
}
if (length(summaries)) fwrite(rbindlist(summaries,fill=TRUE),
  file.path(OUT,'DEXSeq_all_comparisons_summary.tsv'),sep='\t')
writeLines(c(
  'Transcript-adapted DEXSeq on filtered Oarfish IsoMatch counts.',
  'Feature=IsoMatch full-length transcript; gene=IsoMatch gene group.',
  'Pairwise disease contrasts are fit separately, adjusted for age, RIN, run pair, sex.',
  'TDP43 contrast additionally adjusts for neuropathological disease group.',
  'Sample fixed effects absorb sample-level main effects; covariates enter as feature interactions.',
  'Feature-level DEXSeq p-values and BH-adjusted p-values; descriptive direction from donor mean usage.',
  'Gene descriptive summary is NOT a gene-level inferential FDR.',
  'Count input: Oarfish estimates rounded to integer counts in existing checkpoint.',
  'Do not describe this as conventional exon usage; these are transcript features.',
  'Samples and results are specific to the saved DTE snapshot, not automatically all 274 donors.'),
  file.path(OUT,'DEXSeq_ANALYSIS_README.txt'))
logmsg('FINISHED. Results: ',OUT)
