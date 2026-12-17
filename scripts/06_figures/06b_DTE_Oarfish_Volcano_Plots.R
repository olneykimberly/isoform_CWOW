# ============================================================================
# 06b | CWOW Oarfish DTE volcano plots — one per pairwise comparison
# Run interactively in Posit Workbench. Does NOT rerun DESeq2.
#
# Labels per comparison (FDR < 0.05):
#   Top 5 up by smallest FDR; top 5 down by smallest FDR
#   Top 5 up by largest log2FC; top 5 down by most negative log2FC
# Overlapping selections are labeled once. Thus <= 20 transcripts/plot.
# These are TRANSCRIPT-level results (DTE), not gene-level DEGs.
# Input: newest finished 04a DTE snapshot (or SNAPSHOT_NAME) + its 05b annotation.
# Output: <DTE snapshot>/DTE_Figures/volcano_plots/. Paths/style: cwow_plot_functions.R.
# ============================================================================

source("/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R")
suppressPackageStartupMessages(library(ggrepel))

# -------------------------- EDITABLE SETTINGS -------------------------------
SNAPSHOT_NAME <- NULL   # NULL = newest finished 04a snapshot; or "snapshot_<time>"
SNAPSHOT <- dte_snapshot(SNAPSHOT_NAME)
ANNOTATED <- file.path(SNAPSHOT, "DTE_with_gene_names")   # from 05b
OUT <- file.path(SNAPSHOT, "DTE_Figures", "volcano_plots")

FDR_CUTOFF <- 0.05
TOP_N <- 5L
MIN_ABS_LOG2FC <- 0  # 0 = no additional effect-size threshold
INCLUDE_TDP43 <- TRUE
REQUIRE_GENE_NAMES <- TRUE  # fail rather than silently use unannotated DTE files
LABEL_MISSING_SYMBOL_WITH_TRANSCRIPT_ID <- TRUE
MAX_LABEL_OVERLAPS <- Inf
FIG_WIDTH <- 3.2
FIG_HEIGHT <- 3

UP_COLOR <- up_color
DOWN_COLOR <- down_color
NS_COLOR <- ns_color
LABEL_FONT_SIZE <- (font_size-2)/.pt
POINT_SIZE <- 0.4
POINT_ALPHA <- 0.55
# ---------------------------------------------------------------------------

dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

comparisons <- names(DISEASE_COMPARISONS)
# TDP-43 only when 04a fitted it
if (INCLUDE_TDP43 && dir.exists(file.path(SNAPSHOT,TDP43_COMPARISON)))
  comparisons <- c(comparisons,TDP43_COMPARISON)
comparison_labels <- setNames(comparison_label(comparisons),comparisons)

read_results <- function(nm) {
  candidates <- c(
    file.path(ANNOTATED,nm,"DTE_results_structure_annotated.tsv.gz"),
    file.path(ANNOTATED,nm,"DTE_results_structure_annotated.tsv")
  )
  found <- candidates[file.exists(candidates)]
  if (!length(found) && REQUIRE_GENE_NAMES) {
    stop("Annotated full DTE results missing for ", nm,
         ". Run script 05b first. Expected: ", candidates[1])
  }
  if (!length(found)) {
    candidates <- c(
      file.path(SNAPSHOT,nm,"DTE_results.tsv.gz"),
      file.path(SNAPSHOT,nm,"DTE_results.tsv")
    )
    found <- candidates[file.exists(candidates)]
  }
  if (!length(found)) stop("No full DTE results for ",nm)
  f <- found[1]
  d <- fread(f,showProgress=FALSE)
  required <- c("transcript_id","log2FoldChange","padj")
  missing <- setdiff(required,names(d))
  if (length(missing)) stop("Missing columns in ",f,": ",paste(missing,collapse=", "))
  if (anyNA(d$transcript_id) || anyDuplicated(d$transcript_id))
    stop("Missing or duplicated transcript IDs: ",f)
  if (!"gene_name" %in% names(d)) d[,gene_name:=NA_character_]
  if (!"gencode_gene_id" %in% names(d)) d[,gencode_gene_id:=NA_character_]
  if (!"annotation_status" %in% names(d)) d[,annotation_status:=NA_character_]
  d[,transcript_id:=as.character(transcript_id)]
  d[,gene_name:=as.character(gene_name)]
  d[,log2FoldChange:=as.numeric(log2FoldChange)]
  d[,padj:=as.numeric(padj)]
  d[,source_file:=f]
  d
}

# Select independently by direction and ranking, then collapse duplicates.
# Rank by FDR uses padj; rank by effect uses |log2FC|.
select_labels <- function(d) {
  z <- d[!is.na(padj) & is.finite(padj) & padj < FDR_CUTOFF &
         is.finite(log2FoldChange) & abs(log2FoldChange) > MIN_ABS_LOG2FC]
  if (!nrow(z)) return(z[0][,selection_reason:=character()])
  parts <- list()
  for (direction in c("Up","Down")) {
    zz <- if (direction=="Up") z[log2FoldChange>0] else z[log2FoldChange<0]
    if (!nrow(zz)) next
    n_take <- min(TOP_N,nrow(zz))
    fdr_top <- zz[order(padj,-abs(log2FoldChange),transcript_id)][seq_len(n_take)]
    fc_top <- zz[order(-abs(log2FoldChange),padj,transcript_id)][seq_len(n_take)]
    parts[[length(parts)+1L]] <- fdr_top[,.(transcript_id,
                                            selection_reason=paste(direction,"top FDR"))]
    parts[[length(parts)+1L]] <- fc_top[,.(transcript_id,
                                           selection_reason=paste(direction,"top log2FC"))]
  }
  if (!length(parts)) return(z[0][,selection_reason:=character()])
  reasons <- rbindlist(parts)[,.(selection_reason=paste(unique(selection_reason),
                                                      collapse="; ")),by=transcript_id]
  selected <- merge(z,reasons,by="transcript_id",sort=FALSE)
  selected[,direction:=ifelse(log2FoldChange>0,"Upregulated","Downregulated")]
  selected[, abs_log2FC_sort := abs(log2FoldChange)]
  setorder(selected, direction, padj, -abs_log2FC_sort, transcript_id)
  selected[, abs_log2FC_sort := NULL]
  selected
}

make_label_text <- function(selected) {
  if (!nrow(selected)) return(selected[,label:=character()])
  selected <- copy(selected)
  selected[,label:=trimws(gene_name)]
  selected[is.na(label) | !nzchar(label),label:=NA_character_]
  if (LABEL_MISSING_SYMBOL_WITH_TRANSCRIPT_ID) {
    selected[is.na(label),label:=transcript_id]
  }
  # If a gene is represented by multiple selected isoforms, append a compact
  # transcript identifier so labels remain distinguishable.
  selected[,gene_repeats:=.N,by=label]
  selected[!is.na(label) & gene_repeats>1L,
           label:=paste0(label," [",transcript_id,"]")]
  selected[,gene_repeats:=NULL]
  selected
}

make_volcano <- function(d,selected,title_text) {
  d <- copy(d)
  d[,category:="Not significant"]
  good <- !is.na(d$padj) & is.finite(d$padj) &
          d$padj < FDR_CUTOFF & is.finite(d$log2FoldChange)
  d[good & log2FoldChange>0,category:="Upregulated"]
  d[good & log2FoldChange<0,category:="Downregulated"]
  d[,category:=factor(category,
                       levels=c("Not significant","Downregulated","Upregulated"))]

  # Preserve finite plot coordinates even when adjusted p-values underflow to 0.
  positive_p <- d$padj[!is.na(d$padj) & is.finite(d$padj) & d$padj>0]
  floor_p <- if (length(positive_p)) max(min(positive_p)/10,1e-300) else 1e-300
  d[,neglog10FDR:=ifelse(!is.na(padj) & is.finite(padj),
                         -log10(pmax(padj,floor_p)),NA_real_)]
  d <- d[is.finite(log2FoldChange) & is.finite(neglog10FDR)]
  selected <- copy(selected)
  if (nrow(selected)) {
    selected[,neglog10FDR:=-log10(pmax(padj,floor_p))]
    selected <- selected[is.finite(neglog10FDR) & is.finite(log2FoldChange)]
  }

  n_up <- sum(d$category=="Upregulated")
  n_down <- sum(d$category=="Downregulated")
  # Counts shown in-plot (no subtitles in the shared style)
  count_text <- data.table(x=c(-Inf,Inf),y=Inf,hjust=c(-0.1,1.1),
                           lab=c(paste0("Down: ",comma(n_down)),paste0("Up: ",comma(n_up))),
                           col=c(DOWN_COLOR,UP_COLOR))

  p <- ggplot(d,aes(x=log2FoldChange,y=neglog10FDR))+
    geom_point(aes(color=category),size=POINT_SIZE,alpha=POINT_ALPHA,
               stroke=0,na.rm=TRUE)+
    geom_hline(yintercept=-log10(FDR_CUTOFF),linetype="dashed",
               linewidth=0.3,color="#666666")+
    geom_vline(xintercept=0,linetype="solid",linewidth=0.25,
               color="#999999")+
    geom_text(data=count_text,aes(x=x,y=y,label=lab,hjust=hjust),vjust=1.5,
              color=count_text$col,size=(font_size-1)/.pt,inherit.aes=FALSE)+
    scale_color_manual(
      values=c("Not significant"=NS_COLOR,"Downregulated"=DOWN_COLOR,
               "Upregulated"=UP_COLOR),
      breaks=c("Downregulated","Upregulated","Not significant"),
      drop=FALSE,name=NULL)+
    guides(color=guide_legend(override.aes=list(size=1.5,alpha=1)))+
    scale_y_continuous(expand=expansion(mult=c(0.02,0.14)))+
    labs(title=title_text,
         x=expression(log[2]~"fold change"),
         y=expression(-log[10]~"FDR"))+
    theme_cwow()
  if (nrow(selected)) {
    p <- p+
      geom_point(data=selected,aes(x=log2FoldChange,y=neglog10FDR),
                 inherit.aes=FALSE,size=0.9,shape=21,stroke=0.25,
                 fill="white",color="black")+
      ggrepel::geom_text_repel(
        data=selected[!is.na(label)],
        aes(x=log2FoldChange,y=neglog10FDR,label=label),
        inherit.aes=FALSE,size=LABEL_FONT_SIZE,color="black",
        max.overlaps=MAX_LABEL_OVERLAPS,seed=20261013,
        box.padding=0.2,point.padding=0.1,
        min.segment.length=0,segment.color="#888888",segment.size=0.2,
        force=1.2,force_pull=0.5,ylim=c(NA,max(d$neglog10FDR,na.rm=TRUE)))
  }
  p
}

summaries <- list()
selection_tables <- list()
for (nm in names(comparison_labels)) {
  message("Processing volcano: ",nm)
  d <- read_results(nm)
  sel <- make_label_text(select_labels(d))
  p <- make_volcano(d,sel,unname(comparison_labels[[nm]]))
  save_plot(p,paste0("DTE_volcano_",nm),width=FIG_WIDTH,height=FIG_HEIGHT)
  fwrite(sel,file.path(OUT,paste0("DTE_volcano_selected_labels_",nm,".tsv")),
         sep="\t")
  summaries[[nm]] <- data.table(
    comparison=nm,label=unname(comparison_labels[[nm]]),
    n_tested=nrow(d),
    n_up=sum(!is.na(d$padj)&d$padj<FDR_CUTOFF&
             is.finite(d$log2FoldChange)&d$log2FoldChange>0),
    n_down=sum(!is.na(d$padj)&d$padj<FDR_CUTOFF&
               is.finite(d$log2FoldChange)&d$log2FoldChange<0),
    n_labeled=nrow(sel),
    n_labeled_without_symbol=sum(is.na(sel$gene_name)|!nzchar(trimws(sel$gene_name))),
    source_file=if(nrow(d)) d$source_file[1] else NA_character_
  )
  if (nrow(sel)) {
    selection_tables[[nm]] <- sel[,.(comparison=nm,transcript_id,gene_name,
                                     gencode_gene_id,annotation_status,
                                     log2FoldChange,padj,selection_reason,label)]
  }
  rm(d,sel,p)
  invisible(gc())
}
fwrite(rbindlist(summaries,use.names=TRUE,fill=TRUE),
       file.path(OUT,"DTE_volcano_summary.tsv"),sep="\t")
if (length(selection_tables)) {
  fwrite(rbindlist(selection_tables,use.names=TRUE,fill=TRUE),
         file.path(OUT,"DTE_volcano_all_selected_labels.tsv"),sep="\t")
}
writeLines(c(
  "CWOW Oarfish DTE volcano plots",
  paste("Input snapshot:",SNAPSHOT),
  paste("Annotated results:",ANNOTATED),
  paste("FDR cutoff:",FDR_CUTOFF),
  paste("Top N per direction per ranking:",TOP_N),
  "Labels: up/down separately ranked by adjusted p-value and by |log2FC|.",
  "Only FDR-significant transcripts are eligible for labeling.",
  "Overlapping FDR and fold-change selections are labeled once.",
  "A gene may appear multiple times when different transcripts are selected.",
  "DTE results are transcript-level; no gene-level aggregation is performed.",
  "Direction is relative to the first group in the comparison.",
  "Original DTE files are unchanged."
),file.path(OUT,"README_volcano_plots.txt"))
message("Completed volcano plots: ",OUT)
