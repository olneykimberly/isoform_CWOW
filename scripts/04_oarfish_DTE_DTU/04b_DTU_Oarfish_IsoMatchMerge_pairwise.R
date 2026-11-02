# CWOW Oarfish / IsoMatch DTU: DRIMSeq pairwise analysis
# Run directly in an interactive Posit Workbench R session (source this file).
# Filters: >=1% pooled isoform usage; gene >=5 counts in >=10 samples;
# >=2 surviving isoforms per gene. Starts with the DTE global whitelist.
# Each disease contrast is tested from the SAME adjusted disease model.
# A separate model adjusts TDP43 for neuropathological group.
# Numerical failures are logged and NEVER interpreted as nonsignificant results.

# ---------------- EDITABLE SETTINGS ---------------------------------------
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
DTE_SNAPSHOT <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_174918')
OUT <- file.path(ROOT,'results/DTU_DRIMSeq_pairwise_prop01_gene5_samples10')
META_PATH <- file.path(ROOT,'results/QC_technical_RIN_normalization_CCA',
  'CWOW_n274_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv')
OLD_COUNTS <- file.path(ROOT,'results/DTU_DRIMSeq/DTU_counts.rds')
MIN_ISOFORM_PROP <- 0.01
MIN_GENE_COUNT_PER_SAMPLE <- 5L
MIN_GENE_SAMPLES <- 10L
MIN_ISOFORMS_PER_GENE <- 2L
FDR <- 0.05
RUN_TDP43 <- TRUE
# Use serial fitting to avoid expensive/failing multicore worker copies.
# The full-cohort precision step can fail numerically in DRIMSeq 1.38.0.
# Batch fallback is optional, and is NOT equivalent to a full-cohort fit.
ALLOW_BATCH_FALLBACK <- TRUE
BATCH_GENES <- 100L
PRECISION_SEED <- 20261013L
# --------------------------------------------------------------------------

for (p in c('data.table','DRIMSeq','BiocParallel')) {
  if (!requireNamespace(p,quietly=TRUE)) stop('Please install ',p)
}
suppressPackageStartupMessages({library(data.table);library(DRIMSeq)})
# Number of CPUs allocated to this R session
N_CPUS <- 4L

# Check SLURM allocation
allocated <- suppressWarnings(
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", ""))
)

if (!is.na(allocated) && N_CPUS > allocated) {
  stop("N_CPUS exceeds the SLURM CPU allocation.")
}

BP <- BiocParallel::MulticoreParam(
  workers = N_CPUS,
  progressbar = FALSE,
  stop.on.error = TRUE
)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,'DTU_pairwise.log')
log_msg <- function(...) {
  s <- paste0(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),' | ',paste0(...,collapse=''))
  cat(s,'\n');cat(s,'\n',file=LOG,append=TRUE)
}
save_atomic <- function(x,p) {
  tmp <- paste0(p,'.writing');saveRDS(x,tmp,compress=FALSE)
  if (!file.rename(tmp,p)) stop('Cannot save checkpoint: ',p)
}
read_quant <- function(path) {
  h <- names(fread(path,nrows=0,showProgress=FALSE))
  a <- intersect(c('name','Name','target_id','target','transcript_id','transcript','tname'),h)[1]
  b <- intersect(c('num_reads','NumReads','numReads','est_counts','est_count','estimated_counts',
                   'estimated_count','count','counts','read_count'),h)[1]
  if (is.na(a)||is.na(b)) stop('Unrecognized quant columns in ',path)
  x <- fread(path,select=c(a,b),showProgress=FALSE)
  setnames(x,c(a,b),c('transcript_id','estimated_count'))
  if (anyDuplicated(x$transcript_id)||anyNA(x$estimated_count)||
      any(!is.finite(x$estimated_count))||any(x$estimated_count<0))
    stop('Invalid quant file ',path)
  x
}
GROUPS <- c('CONTROL','AD','LBD_S','LBD_AS','LBD_ATS')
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

# ---------------- READ/REUSE EXACT DTE SAMPLE SNAPSHOT ---------------------
for (f in c('globally_retained_transcripts.tsv.gz','quant_manifest.tsv',
            'disease_model_metadata.tsv'))
  if (!file.exists(file.path(DTE_SNAPSHOT,f))) stop('Missing DTE snapshot input: ',f)
ret <- fread(file.path(DTE_SNAPSHOT,'globally_retained_transcripts.tsv.gz'))
stopifnot(all(c('transcript_id','gene_id') %in% names(ret)))
md <- fread(file.path(DTE_SNAPSHOT,'disease_model_metadata.tsv'))
manifest <- fread(file.path(DTE_SNAPSHOT,'quant_manifest.tsv'))
if (anyDuplicated(md$sample_id)||anyDuplicated(ret$transcript_id)) stop('Duplicate IDs')
if (!all(md$sample_id %in% manifest$sample_id)) stop('Model samples missing from manifest')
md <- as.data.frame(md)
md$group <- factor(as.character(md$group),levels=GROUPS)
md$sex <- droplevels(factor(md$sex))
md$run_pair <- droplevels(factor(md$run_pair))
rownames(md) <- md$sample_id
sample_ids <- md$sample_id
ret <- ret[,.(transcript_id,gene_id)]
ret <- ret[,if (.N>=2L) .SD,by=gene_id]
setorder(ret,gene_id,transcript_id)
log_msg('Input: ',nrow(md),' modeled samples; ',nrow(ret),' transcripts')

# Reuse the UNFILTERED counts checkpoint; never reuse the old v3 filter.
count_path <- file.path(OUT,'DTU_counts_unfiltered.rds')
if (file.exists(count_path)) {
  log_msg('Load unfiltered count checkpoint')
  wide <- readRDS(count_path)
} else if (file.exists(OLD_COUNTS)) {
  log_msg('Reuse old unfiltered count checkpoint: ',OLD_COUNTS)
  wide <- readRDS(OLD_COUNTS)
} else {
  log_msg('Build unfiltered counts from Oarfish quant files')
  mm <- matrix(0L,nrow=nrow(ret),ncol=length(sample_ids),
               dimnames=list(ret$transcript_id,sample_ids))
  manifest <- manifest[match(sample_ids,manifest$sample_id)]
  for (j in seq_along(sample_ids)) {
    log_msg('Read quant ',j,'/',length(sample_ids),' ',sample_ids[j])
    q <- read_quant(manifest$path[j])
    ix <- match(q$transcript_id,ret$transcript_id)
    ok <- !is.na(ix)
    if (any(q$estimated_count[ok]>.Machine$integer.max)) stop('Count overflow')
    mm[ix[ok],j] <- as.integer(round(q$estimated_count[ok]))
    rm(q,ix,ok)
    if (j%%10L==0L) invisible(gc())
  }
  wide <- data.table(gene_id=ret$gene_id,feature_id=ret$transcript_id)
  for (j in seq_along(sample_ids)) wide[[sample_ids[j]]] <- mm[,j]
  rm(mm);invisible(gc())
  save_atomic(wide,count_path)
}
wide <- as.data.table(wide)
if (!all(c('gene_id','feature_id',sample_ids) %in% names(wide)))
  stop('Count checkpoint missing required columns or samples')
if (anyDuplicated(wide$feature_id)) stop('Duplicate feature IDs in checkpoint')
if (!setequal(wide$feature_id,ret$transcript_id))
  stop('Count checkpoint differs from DTE retained multi-isoform universe')
setorder(wide,gene_id,feature_id)

# ---------------- NEW FILTER (NOT THE OLD V3 CHECKPOINT) -------------------
filtered_path <- file.path(OUT,'DTU_filtered_counts_prop01_gene5_samples10.rds')
if (file.exists(filtered_path)) {
  log_msg('Load new filtered checkpoint')
  wide <- readRDS(filtered_path)
} else {
  log_msg('Apply DTU filter: >=1% pooled isoform usage; gene >=5 in >=10 samples')
  x <- as.matrix(wide[,..sample_ids]);storage.mode(x) <- 'double'
  gene_levels <- unique(wide$gene_id)
  gi <- match(wide$gene_id,gene_levels)
  gm <- rowsum(x,group=gi,reorder=TRUE)
  gene_total <- rowSums(gm)
  iso_total <- rowSums(x)
  gene_ok <- rowSums(gm>=MIN_GENE_COUNT_PER_SAMPLE)>=MIN_GENE_SAMPLES
  prop <- iso_total/pmax(gene_total[gi],1)
  iso_ok <- gene_ok[gi] & prop>=MIN_ISOFORM_PROP & iso_total>0
  n_kept <- tabulate(gi[iso_ok],nbins=length(gene_levels))
  keep <- iso_ok & n_kept[gi]>=MIN_ISOFORMS_PER_GENE
  audit <- data.table(gene_id=wide$gene_id,feature_id=wide$feature_id,
                      pooled_usage=prop,isoform_total=iso_total,
                      gene_total=gene_total[gi],
                      n_samples_gene_ge5=rowSums(gm>=MIN_GENE_COUNT_PER_SAMPLE)[gi],
                      retained=keep)
  fwrite(audit,file.path(OUT,'DTU_filter_audit.tsv.gz'),sep='\t')
  wide <- wide[keep]
  if (!nrow(wide)) stop('No transcripts pass the requested filters')
  save_atomic(wide,filtered_path)
  rm(x,gm,audit);invisible(gc())
}
log_msg('FILTER RESULT: ',nrow(wide),' transcripts / ',uniqueN(wide$gene_id),' genes')
fwrite(wide[,.(gene_id,feature_id)],file.path(OUT,'DTU_filtered_ids.tsv.gz'),sep='\t')

# ---------------- FITTING / RECOVERY --------------------------------------
# Full model is attempted first. If it fails, gene batches are tested with
# their own precision estimates and the output is explicitly marked EXPLORATORY.
# Batch-based estimates are NOT statistically equivalent to full-cohort
# common-precision estimation and must not be represented as such.
make_design <- function(meta,tdp=FALSE) {
  f <- if (tdp) ~0+group+Age_centered+RIN+run_pair+sex+TDP43_status else
    ~0+group+Age_centered+RIN+run_pair+sex
  m <- model.matrix(f,data=meta)
  if (qr(m)$rank<ncol(m)) stop('Rank-deficient model: ',paste(colnames(m),collapse=', '))
  if (nrow(m)<=ncol(m)) stop('Insufficient residual degrees of freedom')
  m
}
fit_one <- function(tab,meta,design,prefix) {
  fitfile <- paste0(prefix,'_fit.rds')
  if (file.exists(fitfile)) return(readRDS(fitfile))
  prefile <- paste0(prefix,'_precision.rds')
  if (file.exists(prefile)) {
    obj <- readRDS(prefile)
  } else {
    z <- as.data.frame(tab[,c('gene_id','feature_id',meta$sample_id),with=FALSE])
    s <- data.frame(sample_id=as.character(meta$sample_id),stringsAsFactors=FALSE)
    obj <- DRIMSeq::dmDSdata(counts=z,samples=s)
    rm(z);invisible(gc())
    set.seed(PRECISION_SEED)
    obj <- DRIMSeq::dmPrecision(obj,design=design,BPPARAM=BP)
    save_atomic(obj,prefile)
  }
  obj <- DRIMSeq::dmFit(obj,design=design,BPPARAM=BP)
  save_atomic(obj,fitfile)
  obj
}
get_test <- function(fit,contrast,output_prefix) {
  p <- paste0(output_prefix,'_tested.rds')
  if (file.exists(p)) return(readRDS(p))
  obj <- DRIMSeq::dmTest(fit,contrast=unname(contrast))
  save_atomic(obj,p)
  obj
}
extract_results <- function(test) {
  gene <- as.data.table(DRIMSeq::results(test,level='gene'))
  feat <- as.data.table(DRIMSeq::results(test,level='feature'))
  if (!all(c('gene_id','pvalue') %in% names(gene))) stop('Unexpected gene result schema')
  if (!all(c('gene_id','feature_id','pvalue') %in% names(feat))) stop('Unexpected feature result schema')
  list(gene=gene,feature=feat)
}

# Each successful batch is tested for ALL contrasts. Failed batches are saved.
# BH correction occurs ONCE across the combined tested genes/features.
run_model <- function(tab,meta,model_name,contrast_list,tdp=FALSE) {
  design <- make_design(meta,tdp)
  log_msg('MODEL ',model_name,': samples=',nrow(meta),', coefficients=',ncol(design))
  fwrite(as.data.table(meta),file.path(OUT,paste0(model_name,'_metadata.tsv')),sep='\t')
  model_dir <- file.path(OUT,paste0('model_',model_name))
  dir.create(model_dir,recursive=TRUE,showWarnings=FALSE)
  full_prefix <- file.path(model_dir,'full')
  full_fit <- tryCatch(fit_one(tab,meta,design,full_prefix),error=function(e) {
    log_msg('FULL MODEL ERROR ',model_name,': ',conditionMessage(e));NULL
  })
  full_success <- !is.null(full_fit)
  if (full_success) {
    chunks <- list(list(name='full',genes=unique(tab$gene_id),fit=full_fit))
    fit_method <- 'full_cohort_precision'
  } else {
    if (!ALLOW_BATCH_FALLBACK) stop('Full model failed; inspect log. No results fabricated.')
    log_msg('WARNING: Using EXPLORATORY batch-precision fallback for ',model_name)
    genes <- sort(unique(as.character(tab$gene_id)))
    groups <- split(genes,ceiling(seq_along(genes)/BATCH_GENES))
    chunks <- vector('list',length(groups))
    for (i in seq_along(groups)) {
      bn <- sprintf('batch_%04d',i)
      prefix <- file.path(model_dir,bn)
      b <- tab[gene_id %in% groups[[i]]]
      fit <- tryCatch(fit_one(b,meta,design,prefix),error=function(e) {
        log_msg('FAILED FIT ',model_name,' ',bn,': ',conditionMessage(e));NULL
      })
      chunks[[i]] <- list(name=bn,genes=groups[[i]],fit=fit)
      log_msg('FITTED ',model_name,' ',i,'/',length(groups),' success=',!is.null(fit))
      rm(b,fit);invisible(gc())
    }
    fit_method <- 'exploratory_batch_precision'
  }
  failures <- list()
  summaries <- list()
  for (nm in names(contrast_list)) {
    contrast <- contrast_list[[nm]]
    dest <- file.path(OUT,nm)
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    gp <- file.path(dest,'DTU_gene_results.tsv.gz')
    fp <- file.path(dest,'DTU_transcript_results.tsv.gz')
    sp <- file.path(dest,'DTU_summary.tsv')
    if (all(file.exists(c(gp,fp,sp)))) {
      log_msg('SKIP complete ',nm)
      summaries[[nm]] <- fread(sp)
      next
    }
    gene_parts <- list();feat_parts <- list();ok_genes <- character()
    for (i in seq_along(chunks)) {
      ch <- chunks[[i]]
      if (is.null(ch$fit)) {
        failures[[length(failures)+1L]] <- data.table(comparison=nm,
          batch=ch$name,gene_id=ch$genes,reason='fit_failed')
        next
      }
      prefix <- file.path(model_dir,paste0(ch$name,'_',nm))
      rr <- tryCatch({
        tt <- get_test(ch$fit,contrast,prefix)
        extract_results(tt)
      },error=function(e) {
        log_msg('TEST ERROR ',nm,' ',ch$name,': ',conditionMessage(e));NULL
      })
      if (is.null(rr)) {
        failures[[length(failures)+1L]] <- data.table(comparison=nm,
          batch=ch$name,gene_id=ch$genes,reason='test_failed')
      } else {
        gene_parts[[length(gene_parts)+1L]] <- rr$gene
        feat_parts[[length(feat_parts)+1L]] <- rr$feature
        ok_genes <- c(ok_genes,ch$genes)
      }
      rm(rr);invisible(gc())
    }
    if (!length(gene_parts)) {
      log_msg('NO RESULTS ',nm,'; all fits/tests failed')
      next
    }
    gene <- rbindlist(gene_parts,use.names=TRUE,fill=TRUE)
    feat <- rbindlist(feat_parts,use.names=TRUE,fill=TRUE)
    if (anyDuplicated(gene$gene_id) || anyDuplicated(feat$feature_id))
      stop('Duplicate result IDs for ',nm)
    gene[,padj:=p.adjust(pvalue,method='BH')]
    feat[,padj:=p.adjust(pvalue,method='BH')]
    gene[,fit_method:=fit_method]
    feat[,fit_method:=fit_method]
    fwrite(gene,gp,sep='\t')
    fwrite(feat,fp,sep='\t')
    n_failed <- uniqueN(setdiff(as.character(tab$gene_id),ok_genes))
    s <- data.table(comparison=nm,fit_method=fit_method,
      n_samples=nrow(meta),n_genes_tested=nrow(gene),
      n_transcripts_tested=nrow(feat),n_genes_not_tested=n_failed,
      n_significant_genes=sum(gene$padj<FDR,na.rm=TRUE),
      n_significant_transcripts=sum(feat$padj<FDR,na.rm=TRUE),fdr=FDR,
      results_complete=(n_failed==0L))
    fwrite(s,sp,sep='\t')
    summaries[[nm]] <- s
    log_msg('COMPLETE ',nm,' genes=',nrow(gene),
      ' sig=',s$n_significant_genes,' untested=',n_failed,' method=',fit_method)
    rm(gene,feat,gene_parts,feat_parts);invisible(gc())
  }
  if (length(failures)) fwrite(rbindlist(failures),
    file.path(model_dir,'FAILED_gene_batches.tsv.gz'),sep='\t')
  if (length(summaries)) rbindlist(summaries,fill=TRUE) else data.table()
}

# ---------------- TEN DISEASE CONTRASTS -----------------------------------
design <- make_design(md)
cn <- colnames(design)
cl <- lapply(comparisons,function(pair) {
  v <- setNames(numeric(length(cn)),cn)
  a <- paste0('group',pair[1]);b <- paste0('group',pair[2])
  if (!all(c(a,b) %in% cn)) stop('Missing group coefficient')
  v[a] <- 1;v[b] <- -1;v
})
all_summary <- run_model(wide,md,'disease',cl)

# ---------------- TDP-43 ADJUSTED CONTRAST --------------------------------
if (RUN_TDP43) {
  if (!file.exists(META_PATH)) stop('Missing TDP43 metadata: ',META_PATH)
  orig <- fread(META_PATH)
  if (!all(c('sample_id','TDP.43') %in% names(orig))) stop('Missing TDP43 columns')
  if (anyDuplicated(orig$sample_id)) stop('Duplicate original metadata IDs')
  tstatus <- suppressWarnings(as.numeric(orig[['TDP.43']]))
  lookup <- setNames(tstatus,orig$sample_id)
  tmd <- md
  tmd$TDP43 <- unname(lookup[tmd$sample_id])
  tmd <- tmd[!is.na(tmd$TDP43) & tmd$TDP43 %in% c(0,1),,drop=FALSE]
  tmd$TDP43_status <- factor(ifelse(tmd$TDP43==1,'Positive','Negative'),
                             levels=c('Negative','Positive'))
  tmd$group <- droplevels(tmd$group)
  tmd$sex <- droplevels(tmd$sex)
  tmd$run_pair <- droplevels(tmd$run_pair)
  if (any(table(tmd$TDP43_status)<3L)) {
    log_msg('TDP43 SKIPPED: fewer than 3 samples in one status group')
  } else {
    tdesign <- make_design(tmd,tdp=TRUE)
    tc <- setNames(numeric(ncol(tdesign)),colnames(tdesign))
    if (!'TDP43_statusPositive' %in% names(tc)) stop('Missing TDP43 coefficient')
    tc['TDP43_statusPositive'] <- 1
    ts <- run_model(wide,tmd,'TDP43',
      list(TDP43_positive_vs_negative=tc),tdp=TRUE)
    all_summary <- rbindlist(list(all_summary,ts),fill=TRUE)
  }
}
fwrite(all_summary,file.path(OUT,'DTU_all_comparisons_summary.tsv'),sep='\t')
writeLines(c(
  'DTU analysis: Oarfish estimated counts rounded to integers; IsoMatch genes.',
  paste('DTE snapshot:',DTE_SNAPSHOT),
  'Starting universe: DTE global whitelist (>=5 counts in >=10 samples).',
  'DTU filter: pooled isoform usage >=1%; gene >=5 counts in >=10 modeled samples;',
  'at least two surviving isoforms per gene; no additional isoform-total threshold.',
  'Disease design: ~0+group+Age_centered+RIN+run_pair+sex.',
  'TDP43 design adds TDP43_status; adjusted for disease group.',
  'Gene-level p-values are primary; feature-level BH is exploratory and NOT stageR.',
  'IMPORTANT: exploratory_batch_precision results are NOT equivalent to full-cohort DRIMSeq.',
  'If results_complete=FALSE, missing genes were not tested and must not be called nonsignificant.',
  'Partial cohort: results are preliminary.'),file.path(OUT,'DTU_ANALYSIS_README.txt'))
log_msg('DONE; output=',OUT)
