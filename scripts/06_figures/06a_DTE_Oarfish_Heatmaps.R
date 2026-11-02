# CWOW Oarfish DTE heatmaps | Run interactively in Posit Workbench
# Summary: 10 pairwise comparisons + disease-versus-control.
# Individual: top 5 up/down by FDR and top 5 up/down by absolute log2FC.
# Per-comparison heatmaps show row-scaled normalized transcript expression
# across individual samples from the fitted DESeq2 disease model.
# Original DTE outputs are never modified.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(DESeq2)
})

# -------------------- EDITABLE PATHS / SETTINGS --------------------
ROOT <- "/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW"
SNAPSHOT <- file.path(ROOT, "results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_194009")
ANNOTATED <- file.path(ROOT, "results/DTE_Oarfish_IsoMatchMerge/DTE_with_gene_names")
OUT <- file.path(ROOT, "results/DTE_Oarfish_IsoMatchMerge/DTE_Figures")
FITTED_DDS <- file.path(SNAPSHOT, "fitted_disease_dds.rds")
FDR <- 0.05
TOP_N <- 5L
MIN_ABS_LOG2FC <- 0   # optional effect-size cutoff for selected transcripts
INCLUDE_TDP43_SUMMARY <- FALSE
MAKE_SAMPLE_EXPRESSION_HEATMAPS <- TRUE
MAKE_LOG2FC_HEATMAPS <- TRUE
DPI <- 300
DOWN_COLOR <- "#377EB8"
UP_COLOR <- "#E41A1C"
ZERO_COLOR <- "#FFFFFF"
# ---------------------------------------------------------------

dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
OUT_SUM <- file.path(OUT, "summary")
OUT_PER <- file.path(OUT, "per_comparison")
dir.create(OUT_SUM, recursive=TRUE, showWarnings=FALSE)
dir.create(OUT_PER, recursive=TRUE, showWarnings=FALSE)

comparison_labels <- c(
  AD_vs_CONTROL="AD(AT) vs Control",
  LBD_S_vs_CONTROL="LBD(S) vs Control",
  LBD_AS_vs_CONTROL="LBD(AS) vs Control",
  LBD_ATS_vs_CONTROL="LBD(ATS) vs Control",
  LBD_S_vs_AD="LBD(S) vs AD(AT)",
  LBD_AS_vs_AD="LBD(AS) vs AD(AT)",
  LBD_ATS_vs_AD="LBD(ATS) vs AD(AT)",
  LBD_AS_vs_LBD_S="LBD(AS) vs LBD(S)",
  LBD_ATS_vs_LBD_S="LBD(ATS) vs LBD(S)",
  LBD_ATS_vs_LBD_AS="LBD(ATS) vs LBD(AS)"
)
comparison_groups <- list(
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
control_names <- names(comparison_labels)[1:4]

theme_fig <- function() {
  theme_minimal(base_size=11) +
    theme(panel.grid=element_blank(),
          plot.title=element_text(face="plain", size=13),
          plot.subtitle=element_text(size=9, color="#555555"),
          axis.title=element_text(face="plain"),
          axis.text.y=element_text(size=9),
          legend.title=element_text(size=10))
}
save_both <- function(p, prefix, width, height) {
  ggsave(paste0(prefix,".pdf"), p, width=width, height=height, limitsize=FALSE)
  ggsave(paste0(prefix,".png"), p, width=width, height=height,
         dpi=DPI, bg="white", limitsize=FALSE)
}

read_dte <- function(nm) {
  # Prefer annotated FULL DTE results, so selection can be rechecked.
  paths <- c(
    file.path(ANNOTATED,nm,"DTE_results_structure_annotated.tsv.gz"),
    file.path(ANNOTATED,nm,"DTE_results_structure_annotated.tsv"),
    file.path(SNAPSHOT,nm,"DTE_results.tsv.gz"),
    file.path(SNAPSHOT,nm,"DTE_results.tsv")
  )
  f <- paths[file.exists(paths)][1]
  if (is.na(f)) stop("Missing DTE results for ",nm,
                     ". Run 05b to add gene symbols.")
  d <- fread(f, showProgress=FALSE)
  needed <- c("transcript_id","log2FoldChange","padj")
  if (!all(needed %in% names(d)))
    stop("Missing columns in ",f,": ",paste(setdiff(needed,names(d)),collapse=", "))
  if (anyDuplicated(d$transcript_id)) stop("Duplicate transcript IDs: ",f)
  if (!"gene_name" %in% names(d)) d[,gene_name:=NA_character_]
  if (!"gene_id" %in% names(d)) d[,gene_id:=NA_character_]
  d[,transcript_id:=as.character(transcript_id)]
  d[,gene_name:=as.character(gene_name)]
  d[,gene_id:=as.character(gene_id)]
  d
}

# -------------------- 1. COUNT SUMMARY --------------------
all_names <- names(comparison_labels)
if (INCLUDE_TDP43_SUMMARY) {
  all_names <- c(all_names,"TDP43_positive_vs_negative")
  comparison_labels <- c(comparison_labels,
                         TDP43_positive_vs_negative="TDP-43+ vs TDP-43-")
}
summary_list <- vector("list",length(all_names))
names(summary_list) <- all_names
for (nm in all_names) {
  message("Reading ",nm)
  d <- read_dte(nm)
  sig <- d[!is.na(padj) & padj<FDR & is.finite(log2FoldChange)]
  summary_list[[nm]] <- data.table(
    comparison=nm, label=unname(comparison_labels[[nm]]),
    Upregulated=sum(sig$log2FoldChange>0),
    Downregulated=sum(sig$log2FoldChange<0),
    Zero_log2FC=sum(sig$log2FoldChange==0),
    Total_significant=nrow(sig))
  rm(d,sig); invisible(gc())
}
summary_dt <- rbindlist(summary_list)
summary_dt[,comparison:=factor(comparison,levels=all_names)]
setorder(summary_dt,comparison)
fwrite(summary_dt,file.path(OUT_SUM,"DTE_up_down_summary_all_comparisons.tsv"),sep="\t")
fwrite(summary_dt[comparison %in% control_names],
       file.path(OUT_SUM,"DTE_up_down_summary_disease_vs_control.tsv"),sep="\t")

hm <- melt(summary_dt,id.vars=c("comparison","label"),
           measure.vars=c("Upregulated","Downregulated"),
           variable.name="Direction",value.name="N_DTE")
hm[,signed_count:=ifelse(Direction=="Downregulated",-N_DTE,N_DTE)]
max_count <- max(1,abs(hm$signed_count))
make_summary <- function(z,title,order) {
  z <- copy(z)
  z[,label:=factor(label,levels=rev(unname(comparison_labels[order])))]
  z[,Direction:=factor(Direction,levels=c("Upregulated","Downregulated"))]
  ggplot(z,aes(Direction,label,fill=signed_count))+
    geom_tile(color="white",linewidth=0.9)+
    geom_text(aes(label=comma(N_DTE)),size=3.5)+
    scale_fill_gradient2(low=DOWN_COLOR,mid=ZERO_COLOR,high=UP_COLOR,
                         midpoint=0,limits=c(-max_count,max_count),
                         labels=function(x) comma(abs(x)),
                         name="Number of DTEs")+
    scale_x_discrete(position="top")+
    labs(title=title,
         subtitle="FDR < 0.05; direction relative to the first group in each comparison",
         x=NULL,y=NULL)+theme_fig()
}
p_all <- make_summary(hm,
  "Differential transcript expression across neuropathological comparisons",
  all_names)
save_both(p_all,file.path(OUT_SUM,"DTE_up_down_heatmap_all_comparisons"),
          9,if(INCLUDE_TDP43_SUMMARY)7 else 6.5)
p_control <- make_summary(hm[comparison %in% control_names],
  "Differential transcript expression in disease groups versus controls",
  control_names)
save_both(p_control,file.path(OUT_SUM,"DTE_up_down_heatmap_disease_vs_control"),
          9,4.5)

# -------------------- 2. TOP TRANSCRIPT SELECTION --------------------
# Select top N independently within each direction and ranking criterion.
# If the same transcript meets both criteria, retain one heatmap row and
# record BOTH selection reasons.
pick_top <- function(d,n=TOP_N) {
  d <- copy(d[!is.na(padj) & padj<FDR &
              is.finite(log2FoldChange) &
              abs(log2FoldChange)>MIN_ABS_LOG2FC])
  if (!nrow(d)) return(d[0][,selection_reason:=character()])
  parts <- list()
  k <- 0L
  for (direction in c("Up","Down")) {
    z <- d[if(direction=="Up") log2FoldChange>0 else log2FoldChange<0]
    if (!nrow(z)) next
    by_fdr <- z[order(padj,-abs(log2FoldChange),transcript_id)][seq_len(min(n,.N))]
    by_fc <- z[order(-abs(log2FoldChange),padj,transcript_id)][seq_len(min(n,.N))]
    k<-k+1L; parts[[k]]<-by_fdr[,.(transcript_id,reason=paste(direction,"FDR"))]
    k<-k+1L; parts[[k]]<-by_fc[,.(transcript_id,reason=paste(direction,"log2FC"))]
  }
  if (!length(parts)) return(d[0][,selection_reason:=character()])
  reasons <- rbindlist(parts)[,.(selection_reason=paste(unique(reason),collapse="; ")),
                              by=transcript_id]
  z <- merge(d,reasons,by="transcript_id",sort=FALSE)
  setorder(z,-log2FoldChange,padj)
  z
}
make_labels <- function(d) {
  # Preserve unique isoform identity even when several transcripts share a gene.
  gene <- ifelse(!is.na(d$gene_name) & nzchar(d$gene_name),
                 d$gene_name,
                 ifelse(!is.na(d$gene_id)&nzchar(d$gene_id),
                        d$gene_id,"Unannotated"))
  paste0(gene," | ",d$transcript_id)
}
selected_by_comp <- list()
for (nm in names(comparison_groups)) {
  d <- read_dte(nm)
  z <- pick_top(d)
  if (!nrow(z)) {
    message("No significant transcripts selected for ",nm)
    next
  }
  z[,plot_label:=make_labels(z)]
  selected_by_comp[[nm]] <- z
  dir.create(file.path(OUT_PER,nm),recursive=TRUE,showWarnings=FALSE)
  fwrite(z,file.path(OUT_PER,nm,"selected_top_transcripts.tsv"),sep="\t")
  rm(d); invisible(gc())
}

# -------------------- 3. LOG2FC HEATMAP FOR EACH COMPARISON --------------------
# This is a transcript-effect heatmap, NOT an expression heatmap.
if (MAKE_LOG2FC_HEATMAPS) {
  for (nm in names(selected_by_comp)) {
    z <- copy(selected_by_comp[[nm]])
    z[,plot_label:=factor(plot_label,levels=rev(plot_label))]
    p <- ggplot(z,aes(x="log2 fold change",y=plot_label,fill=log2FoldChange))+
      geom_tile(color="white",linewidth=0.6,width=0.9,height=0.94)+
      geom_text(aes(label=sprintf("%+.2f",log2FoldChange)),size=2.8)+
      scale_fill_gradient2(low=DOWN_COLOR,mid=ZERO_COLOR,high=UP_COLOR,
                           midpoint=0,name="log2FC")+
      labs(title=paste0(comparison_labels[[nm]],": top differentially expressed transcripts"),
           subtitle="Top 5 up/down by FDR and top 5 up/down by |log2FC|; FDR < 0.05",
           x=NULL,y=NULL)+theme_fig()+
      theme(axis.text.x=element_text(size=10))
    save_both(p,file.path(OUT_PER,nm,"top_transcripts_log2FC_heatmap"),
              10,max(5,0.30*nrow(z)+2))
  }
}

# -------------------- 4. SAMPLE-LEVEL EXPRESSION HEATMAPS --------------------
# Uses normalized counts from the already-fitted DESeq2 model.
# Only selected transcript rows are extracted; DESeq2 is NOT refitted.
# The fitted object can be large; this section may require substantial RAM.
if (MAKE_SAMPLE_EXPRESSION_HEATMAPS && length(selected_by_comp)) {
  if (!file.exists(FITTED_DDS)) {
    warning("Missing fitted DESeq2 checkpoint: ",FITTED_DDS,
            ". Skipping sample-level expression heatmaps.")
  } else {
    message("Loading fitted disease DESeq2 object (may be large): ",FITTED_DDS)
    dds <- readRDS(FITTED_DDS)
    if (is.null(sizeFactors(dds)) && is.null(normalizationFactors(dds)))
      stop("Fitted DESeq2 object has no size/normalization factors.")
    sample_md <- as.data.table(as.data.frame(colData(dds)),keep.rownames="sample_id")
    if (!"group" %in% names(sample_md)) stop("Fitted object missing group.")
    sample_md[,group:=as.character(group)]
    for (nm in names(selected_by_comp)) {
      z <- copy(selected_by_comp[[nm]])
      groups <- comparison_groups[[nm]]
      samples <- sample_md[group %in% groups,sample_id]
      samples <- samples[samples %in% colnames(dds)]
      ids <- intersect(z$transcript_id,rownames(dds))
      if (!length(ids) || !length(samples)) {
        warning("No matching transcripts/samples for ",nm)
        next
      }
      if (length(ids)<nrow(z))
        warning(nrow(z)-length(ids)," selected transcripts missing from fitted model: ",nm)
      # Pull only the required rows and columns.
      subdds <- dds[ids, samples, drop=FALSE]
      norm <- as.matrix(counts(subdds, normalized=TRUE))
      # Explicitly restore IDs from the indexed DESeq2 object; this is robust
      # to operations (notably pmax/pmin) that can drop matrix dimnames.
      if (!identical(dim(norm), c(length(ids), length(samples)))) {
        stop("Unexpected normalized count matrix dimensions for ", nm)
      }
      dimnames(norm) <- list(ids, samples)
      logexpr <- log2(norm + 1)
      row_mu <- rowMeans(logexpr)
      row_sd <- apply(logexpr, 1, sd)
      row_sd[!is.finite(row_sd) | row_sd == 0] <- 1
      scaled <- sweep(sweep(logexpr, 1, row_mu, "-"), 1, row_sd, "/")
      # Clip without pmax/pmin, which may strip dimnames on some R versions.
      scaled[scaled < -2.5] <- -2.5
      scaled[scaled >  2.5] <-  2.5
      dimnames(scaled) <- list(ids, samples)
      # Build long-format table directly using explicit row/column identifiers.
      # R matrices are column-major: each sample contributes all transcript rows.
      long <- data.table(
        transcript_id = rep(ids, times=length(samples)),
        sample_id = rep(samples, each=length(ids)),
        z_score = as.vector(scaled)
      )
      if (nrow(long) != length(ids) * length(samples)) {
        stop("Unexpected long-format row count for ", nm)
      }
      labels <- z[,.(transcript_id,plot_label)]
      long <- merge(long,labels,by="transcript_id",sort=FALSE)
      long <- merge(long,sample_md[,.(sample_id,group)],by="sample_id",sort=FALSE)
      long[,group:=factor(group,levels=groups)]
      sample_order <- sample_md[sample_id %in% samples][
        order(match(group,groups),sample_id),sample_id]
      long[,sample_id:=factor(sample_id,levels=sample_order)]
      row_order <- z[transcript_id %in% ids,plot_label]
      long[,plot_label:=factor(plot_label,levels=rev(row_order))]
      fwrite(long,file.path(OUT_PER,nm,"top_transcripts_sample_expression_long.tsv.gz"),sep="\t")
      p <- ggplot(long,aes(sample_id,plot_label,fill=z_score))+
        geom_tile(linewidth=0)+
        facet_grid(~group,scales="free_x",space="free_x")+
        scale_fill_gradient2(low=DOWN_COLOR,mid=ZERO_COLOR,high=UP_COLOR,
                             midpoint=0,limits=c(-2.5,2.5),
                             name="Row Z-score")+
        labs(title=paste0(comparison_labels[[nm]],": top transcript expression"),
             subtitle="Normalized DESeq2 counts; log2(count+1), row Z-score within comparison",
             x="Samples",y=NULL)+theme_fig()+
        theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
              panel.spacing.x=grid::unit(0.15,"lines"),
              strip.text=element_text(face="plain"))
      save_both(p,file.path(OUT_PER,nm,"top_transcripts_sample_expression_heatmap"),
                max(9,length(samples)*0.055+4),
                max(5,0.30*length(ids)+2))
      rm(subdds,norm,logexpr,scaled,long,p); invisible(gc())
      message("Completed sample expression heatmap: ",nm)
    }
    rm(dds); invisible(gc())
  }
}

message("ALL FINISHED. Outputs: ",OUT)
