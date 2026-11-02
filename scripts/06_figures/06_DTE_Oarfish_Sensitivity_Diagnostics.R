# ============================================================================
# 06e | CWOW Oarfish DTE sensitivity diagnostics (NO model refitting)
# Run interactively in Posit Workbench. Uses saved fitted DESeq2 checkpoints.
# Original DTE outputs and fitted checkpoints are NEVER modified.
#
# Tests: sparse expression, coefficient boundaries, Cook's handling,
# independent filtering, and optional ashr log2FC shrinkage.
# NOTE: shrunken LFCs are for effect-size interpretation, not replacement FDR.
# ============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
})
ROOT <- "/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW"
SNAPSHOT <- file.path(ROOT,"results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_194009")
OUT <- file.path(dirname(SNAPSHOT),"DTE_sensitivity_diagnostics_20261012_194009")
FDR <- 0.05
EXTREME_LFC <- 10
SPARSE_ZERO_FRACTION <- 0.90
RUN_SHRINKAGE <- FALSE   # set FALSE for a faster first pass; requires 'ashr'
RUN_ALL_COMPARISONS <- TRUE  # FALSE = only TDP-43 and AD vs Control
SAVE_FULL_COMPARISON_TABLES <- TRUE
TOP_N <- 30L
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,"diagnostics.log")
log_msg <- function(...) {
  msg <- paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),paste0(...,collapse=""),sep=" | ")
  message(msg); cat(msg,"\n",file=LOG,append=TRUE)
}
if (RUN_SHRINKAGE && !requireNamespace("ashr",quietly=TRUE))
  stop("Install 'ashr' or set RUN_SHRINKAGE <- FALSE")
if (!file.exists(file.path(SNAPSHOT,"fitted_disease_dds.rds")))
  stop("Missing fitted disease checkpoint")
if (!file.exists(file.path(SNAPSHOT,"fitted_TDP43_dds.rds")))
  stop("Missing fitted TDP-43 checkpoint")
comparisons <- list(
  AD_vs_CONTROL=c("AD","CONTROL"),
  LBD_S_vs_CONTROL=c("LBD_S","CONTROL"),
  LBD_AS_vs_CONTROL=c("LBD_AS","CONTROL"),
  LBD_ATS_vs_CONTROL=c("LBD_ATS","CONTROL"),
  LBD_S_vs_AD=c("LBD_S","AD"),
  LBD_AS_vs_AD=c("LBD_AS","AD"),
  LBD_ATS_vs_AD=c("LBD_ATS","AD"),
  LBD_AS_vs_LBD_S=c("LBD_AS","LBD_S"),
  LBD_ATS_vs_LBD_S=c("LBD_ATS","LBD_S"),
  LBD_ATS_vs_LBD_AS=c("LBD_ATS","LBD_AS")
)
if (!RUN_ALL_COMPARISONS) comparisons <- comparisons["AD_vs_CONTROL"]
comparisons[["TDP43_positive_vs_negative"]] <- c("Positive","Negative")

# Contrast construction exactly matches the original 04 DTE script.
make_contrast <- function(dds,nm,pair) {
  if (nm=="TDP43_positive_vs_negative")
    return(list(contrast=c("TDP43_status","Positive","Negative"),type="TDP43"))
  co <- resultsNames(dds)
  a <- paste0("group",pair[1]); b <- paste0("group",pair[2])
  if (!all(c(a,b) %in% co)) stop("Missing coefficients: ",a,", ",b)
  v <- setNames(numeric(length(co)),co); v[a] <- 1; v[b] <- -1
  list(contrast=unname(v),type="disease")
}
as_dt <- function(res) as.data.table(as.data.frame(res),keep.rownames="transcript_id")
safe_cor <- function(a,b) {
  ok <- is.finite(a)&is.finite(b)
  if (sum(ok)<3L || sd(a[ok])==0 || sd(b[ok])==0) return(NA_real_)
  suppressWarnings(cor(a[ok],b[ok],method="spearman"))
}
# This evaluates Cook's screening on the FULL result, not on chunks.
# independentFiltering=TRUE also calculates its own BH adjustment on the FULL set.
run_one <- function(dds,nm,pair) {
  log_msg("START ",nm)
  dest <- file.path(OUT,nm);dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  cfg <- make_contrast(dds,nm,pair)
  orig_path <- file.path(SNAPSHOT,nm,"DTE_results.tsv.gz")
  if (!file.exists(orig_path)) stop("Missing original results: ",orig_path)
  orig <- fread(orig_path,select=c("transcript_id","baseMean","log2FoldChange",
                                   "lfcSE","stat","pvalue","padj"))
  if (anyDuplicated(orig$transcript_id)) stop("Duplicate original transcript IDs: ",nm)
  # Full-transcript re-extraction uses the fitted checkpoint, not DESeq().
  # Baseline matches original: independentFiltering=FALSE, cooksCutoff=FALSE.
  log_msg("  Re-extract baseline / Cook / independent filtering (full contrast)")
  baseline <- as_dt(results(dds,contrast=cfg$contrast,alpha=FDR,
                            independentFiltering=FALSE,cooksCutoff=FALSE))
  cooks <- as_dt(results(dds,contrast=cfg$contrast,alpha=FDR,
                         independentFiltering=FALSE,cooksCutoff=TRUE))
  filtered <- results(dds,contrast=cfg$contrast,alpha=FDR,
                      independentFiltering=TRUE,cooksCutoff=FALSE)
  filtered_dt <- as_dt(filtered)
  both <- as_dt(results(dds,contrast=cfg$contrast,alpha=FDR,
                        independentFiltering=TRUE,cooksCutoff=TRUE))
  setnames(baseline,c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"),
           paste0(c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"),"_refit"))
  baseline <- baseline[,.(transcript_id,log2FoldChange_refit,pvalue_refit,padj_refit)]
  cooks <- cooks[,.(transcript_id,pvalue_cooks=pvalue,padj_cooks=padj)]
  filtered_dt <- filtered_dt[,.(transcript_id,pvalue_IF=pvalue,padj_IF=padj)]
  both <- both[,.(transcript_id,pvalue_both=pvalue,padj_both=padj)]
  x <- merge(orig,baseline,by="transcript_id",all.x=TRUE,sort=FALSE)
  x <- merge(x,cooks,by="transcript_id",all.x=TRUE,sort=FALSE)
  x <- merge(x,filtered_dt,by="transcript_id",all.x=TRUE,sort=FALSE)
  x <- merge(x,both,by="transcript_id",all.x=TRUE,sort=FALSE)
  if (nrow(x)!=nrow(orig)) stop("Join changed number of rows for ",nm)
  x[,sig_original:=!is.na(padj)&padj<FDR]
  x[,sig_cooks:=!is.na(padj_cooks)&padj_cooks<FDR]
  x[,sig_IF:=!is.na(padj_IF)&padj_IF<FDR]
  x[,sig_both:=!is.na(padj_both)&padj_both<FDR]
  x[,extreme:=is.finite(log2FoldChange)&abs(log2FoldChange)>=EXTREME_LFC]
  x[,exact_neg30:=!is.na(log2FoldChange)&log2FoldChange== -30]
  x[,exact_pos30:=!is.na(log2FoldChange)&log2FoldChange== 30]

  # Get only the extreme and top-hit rows from the count assay.
  selected_ids <- unique(c(
    x[extreme==TRUE,transcript_id],
    x[!is.na(padj),head(transcript_id[order(padj)],TOP_N)],
    x[!is.na(padj)&is.finite(log2FoldChange),
      head(transcript_id[order(-abs(log2FoldChange))],TOP_N)]
  ))
  selected_ids <- intersect(selected_ids,rownames(dds))
  if (length(selected_ids)) {
    count_mat <- counts(dds[selected_ids,,drop=FALSE],normalized=TRUE)
    grp <- if (nm=="TDP43_positive_vs_negative")
      as.character(dds$TDP43_status) else as.character(dds$group)
    if (!all(pair %in% grp)) stop("Group/status missing from fitted DDS: ",nm)
    ca <- count_mat[,grp==pair[1],drop=FALSE]
    cb <- count_mat[,grp==pair[2],drop=FALSE]
    diag <- data.table(
      transcript_id=rownames(count_mat),
      mean_first=rowMeans(ca),mean_second=rowMeans(cb),
      fraction_zero_first=rowMeans(ca==0),fraction_zero_second=rowMeans(cb==0),
      n_detected_first=rowSums(ca>0),n_detected_second=rowSums(cb>0),
      max_count_first=apply(ca,1,max),max_count_second=apply(cb,1,max)
    )
    diag[,all_zero_first:=fraction_zero_first==1]
    diag[,all_zero_second:=fraction_zero_second==1]
    diag[,sparse_either:=fraction_zero_first>=SPARSE_ZERO_FRACTION |
                            fraction_zero_second>=SPARSE_ZERO_FRACTION]
    x <- merge(x,diag,by="transcript_id",all.x=TRUE,sort=FALSE)
    fwrite(x[extreme==TRUE],file.path(dest,"extreme_transcript_diagnostics.tsv.gz"),sep="\t")
    fwrite(x[transcript_id %in% selected_ids],
           file.path(dest,"selected_count_diagnostics.tsv.gz"),sep="\t")
  }

  if (RUN_SHRINKAGE) {
    log_msg("  Computing ashr shrunken log2FC; may take time/RAM")
    # Contrast-based ashr shrinkage works for both the disease contrast and TDP43.
    # DESeq2 may re-evaluate the full results internally. No DESeq() fitting.
    sh <- lfcShrink(dds,contrast=cfg$contrast,type="ashr",quiet=TRUE)
    shdt <- as_dt(sh)[,.(transcript_id,log2FC_shrunken=log2FoldChange,
                         lfcSE_shrunken=lfcSE)]
    x <- merge(x,shdt,by="transcript_id",all.x=TRUE,sort=FALSE)
    x[,absolute_lfc_reduction:=abs(log2FoldChange)-abs(log2FC_shrunken)]
    fwrite(x[is.finite(log2FoldChange)&is.finite(log2FC_shrunken)][
      order(-abs(log2FoldChange))][seq_len(min(.N,TOP_N))],
      file.path(dest,"top_original_effects_after_shrinkage.tsv"),sep="\t")
    fwrite(x[is.finite(log2FC_shrunken)][order(-abs(log2FC_shrunken))][
      seq_len(min(.N,TOP_N))],
      file.path(dest,"top_shrunken_effects.tsv"),sep="\t")
  }

  # A compact summary of changes in significance calls.
  sumrow <- data.table(
    comparison=nm,n_tested=nrow(x),
    n_significant_original=sum(x$sig_original),
    n_significant_cooks=sum(x$sig_cooks),
    n_significant_IF=sum(x$sig_IF),
    n_significant_both=sum(x$sig_both),
    n_lost_cooks=sum(x$sig_original & !x$sig_cooks),
    n_gained_cooks=sum(!x$sig_original & x$sig_cooks),
    n_lost_IF=sum(x$sig_original & !x$sig_IF),
    n_gained_IF=sum(!x$sig_original & x$sig_IF),
    n_lost_both=sum(x$sig_original & !x$sig_both),
    n_gained_both=sum(!x$sig_original & x$sig_both),
    n_cooks_pvalue_NA=sum(!is.na(x$pvalue)&is.na(x$pvalue_cooks)),
    n_IF_padj_NA=sum(!is.na(x$padj)&is.na(x$padj_IF)),
    n_extreme_abs_lfc=sum(x$extreme),
    n_exact_negative_30=sum(x$exact_neg30),
    n_exact_positive_30=sum(x$exact_pos30),
    n_extreme_zero_first=if("all_zero_first" %in% names(x))
      sum(x$extreme & x$all_zero_first,na.rm=TRUE) else NA_integer_,
    n_extreme_zero_second=if("all_zero_second" %in% names(x))
      sum(x$extreme & x$all_zero_second,na.rm=TRUE) else NA_integer_,
    max_baseline_pvalue_difference=if(any(is.finite(x$pvalue)&is.finite(x$pvalue_refit)))
      max(abs(x$pvalue-x$pvalue_refit),na.rm=TRUE) else NA_real_
  )
  if (RUN_SHRINKAGE) {
    sumrow[,median_abs_lfc_extreme_before:=
             if(any(x$extreme)) median(abs(x$log2FoldChange[x$extreme]),na.rm=TRUE)
             else NA_real_]
    sumrow[,median_abs_lfc_extreme_after:=
             if(any(x$extreme)) median(abs(x$log2FC_shrunken[x$extreme]),na.rm=TRUE)
             else NA_real_]
    sumrow[,spearman_lfc_original_shrunken:=
             safe_cor(x$log2FoldChange,x$log2FC_shrunken)]
  }
  fwrite(sumrow,file.path(dest,"comparison_sensitivity_summary.tsv"),sep="\t")
  changed <- x[(sig_original!=sig_both) | (sig_original!=sig_cooks) |
                 (sig_original!=sig_IF)]
  fwrite(changed,file.path(dest,"changed_significance_calls.tsv.gz"),sep="\t")
  if (SAVE_FULL_COMPARISON_TABLES)
    fwrite(x,file.path(dest,"full_sensitivity_comparison.tsv.gz"),sep="\t")

  if (RUN_SHRINKAGE) {
    plot_dt <- x[is.finite(log2FoldChange)&is.finite(log2FC_shrunken)]
    if (nrow(plot_dt)) {
      p <- ggplot(plot_dt,aes(log2FoldChange,log2FC_shrunken))+
        geom_point(alpha=.15,size=.45)+
        geom_abline(slope=1,intercept=0,linetype="dashed",color="red")+
        coord_cartesian(xlim=c(-30,30),ylim=c(-30,30))+
        labs(title=paste(nm,"| original vs shrunken log2FC"),
             subtitle="Dashed line: unchanged effect; view limited to ±30",
             x="Original log2FC",y="ashr shrunken log2FC")+
        theme_classic(base_size=11)
      ggsave(file.path(dest,"original_vs_shrunken_log2FC.pdf"),
             p,width=7,height=6)
      ggsave(file.path(dest,"original_vs_shrunken_log2FC.png"),
             p,width=7,height=6,dpi=300,bg="white")
    }
  }
  log_msg("END ",nm," | original significant=",sumrow$n_significant_original,
          " | Cook+IF significant=",sumrow$n_significant_both,
          " | extreme=",sumrow$n_extreme_abs_lfc)
  sumrow
}

log_msg("START diagnostics | snapshot=",SNAPSHOT)
writeLines(c(
  "CWOW Oarfish DTE sensitivity analysis; existing DESeq2 fits, NO model refitting.",
  "Original results: independentFiltering=FALSE; cooksCutoff=FALSE; BH over full contrast.",
  "Cook only: independentFiltering=FALSE; cooksCutoff=TRUE.",
  "IF only: independentFiltering=TRUE; cooksCutoff=FALSE.",
  "Both: independentFiltering=TRUE; cooksCutoff=TRUE.",
  "Full results() calls preserve valid full-contrast BH adjustment.",
  "ashr LFC shrinkage is optional and intended for interpretation and ranking.",
  "FDR counts in the summary use Wald p-values, not shrunken LFC estimates.",
  "Extreme normalized counts are extracted only for selected transcripts.",
  "No results are written to the source snapshot."
),file.path(OUT,"README.txt"))
all_summaries <- list()
# Load one checkpoint at a time to limit RAM.
for (kind in c("disease","TDP43")) {
  nmset <- names(comparisons)
  if (kind=="disease") nmset <- setdiff(nmset,"TDP43_positive_vs_negative")
  else nmset <- "TDP43_positive_vs_negative"
  if (!length(nmset)) next
  file <- file.path(SNAPSHOT,if(kind=="disease") "fitted_disease_dds.rds" else "fitted_TDP43_dds.rds")
  log_msg("Loading ",file)
  dds <- readRDS(file)
  if (is.null(sizeFactors(dds)) && is.null(normalizationFactors(dds)))
    stop("No normalization factors in ",file)
  if (kind=="TDP43") {
    ct <- as.data.table(table(
      neuropathological_group=as.character(dds$group),
      TDP43_status=as.character(dds$TDP43_status)))
    fwrite(ct,file.path(OUT,"TDP43_status_by_neuropathology.tsv"),sep="\t")
    log_msg("TDP43 group-by-status table exported")
  }
  for (nm in nmset) {
    all_summaries[[nm]] <- run_one(dds,nm,comparisons[[nm]])
    fwrite(rbindlist(all_summaries,use.names=TRUE,fill=TRUE),
           file.path(OUT,"ALL_comparison_sensitivity_summary.tsv"),sep="\t")
    invisible(gc())
  }
  rm(dds); invisible(gc())
}
log_msg("COMPLETE | ",OUT)
print(rbindlist(all_summaries,use.names=TRUE,fill=TRUE))
