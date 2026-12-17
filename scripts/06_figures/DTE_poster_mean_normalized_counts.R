# Mean normalized transcript counts by group for ITPKB, SNCA and MAPT
# Run interactively in Posit Workbench. No DESeq2 refitting.
# Inputs (one DTE snapshot): fitted disease DDS and isoform_structure.R output.
# Output: <DTE snapshot>/DTE_Figures/isoform_structure_investigation/mean_normalized_counts/
# Paths/style: cwow_plot_functions.R.
source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
suppressPackageStartupMessages(library(DESeq2))

# ---- EDITABLE SETTINGS ----
SNAPSHOT_NAME <- NULL   # NULL = newest finished 04a snapshot; or 'snapshot_<time>'
SNAPSHOT <- dte_snapshot(SNAPSHOT_NAME, c(DTE_COMPLETE_FILES,'fitted_disease_dds.rds'))
DDS_FILE <- file.path(SNAPSHOT,'fitted_disease_dds.rds')
ATLAS_DIR <- file.path(SNAPSHOT,'DTE_Figures','isoform_structure_investigation')   # isoform_structure.R
OUT_DIR <- file.path(ATLAS_DIR, 'mean_normalized_counts')
GENES <- c('ITPKB','SNCA','MAPT')
PLOT_WIDTH <- 3.4
# FALSE: selected isoforms from your previous atlas; TRUE: all modeled isoforms for each gene.
PLOT_ALL_MODELED <- FALSE
# TRUE adds one additional figure per gene with a log10(1+x) color transform.
SAVE_LOG_COLOR_VERSION <- TRUE

GROUP_ORDER <- group_levels
GROUP_LABELS <- group_labels
if (!dir.exists(ATLAS_DIR)) stop('Missing ',ATLAS_DIR,'; run isoform_structure.R first')
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

message('Reading fitted DDS: ', DDS_FILE)
dds <- readRDS(DDS_FILE)
if (!'group' %in% names(SummarizedExperiment::colData(dds))) {
  stop('The fitted DDS does not contain a group column.')
}
groups <- as.character(SummarizedExperiment::colData(dds)$group)
if (!all(groups %in% GROUP_ORDER)) {
  stop('Unrecognized DDS group values: ', paste(setdiff(unique(groups),GROUP_ORDER),collapse=', '),
       '\nGroups must match group_levels in cwow_plot_functions.R.')
}
if (!identical(length(groups),ncol(dds))) stop('DDS group metadata mismatch')

# Subset to selected transcript IDs BEFORE calculating normalized counts to limit memory use.
for (gene in GENES) {
  gene_dir <- file.path(ATLAS_DIR, gene)
  selected_file <- file.path(gene_dir, 'selected_transcripts.tsv')
  rank_file <- file.path(gene_dir, 'transcript_abundance_ranks.tsv')
  if (!file.exists(selected_file) || !file.exists(rank_file)) {
    warning('Skipping ',gene,': atlas tables missing in ',gene_dir)
    next
  }
  selected <- fread(selected_file)
  ranked <- fread(rank_file)
  if (!'transcript_id' %in% names(selected) || !'transcript_id' %in% names(ranked)) {
    warning('Skipping ',gene,': missing transcript_id in atlas tables')
    next
  }
  ids <- if (PLOT_ALL_MODELED) unique(ranked$transcript_id) else unique(selected$transcript_id)
  ids <- ids[!is.na(ids) & ids %in% rownames(dds)]
  if (!length(ids)) { warning('Skipping ',gene,': no selected transcript IDs in fitted DDS'); next }
  counts_mat <- DESeq2::counts(dds[ids, , drop=FALSE], normalized=TRUE)
  counts_dt <- as.data.table(as.table(counts_mat))
  setnames(counts_dt, c('transcript_id','sample_id','normalized_count'))
  counts_dt[, group:=groups[match(sample_id,colnames(dds))]]
  if (anyNA(counts_dt$group)) stop('Sample ID mismatch for ',gene)
  means <- counts_dt[, .(mean_normalized_count=mean(normalized_count),
                         median_normalized_count=median(normalized_count),
                         n_donors=.N,
                         n_detected=sum(normalized_count>0)),
                     by=.(transcript_id,group)]
  means[,pct_detected:=100*n_detected/n_donors]
  order_ids <- ranked[transcript_id %in% ids][order(abundance_rank), unique(transcript_id)]
  order_ids <- c(order_ids,setdiff(ids,order_ids))
  means[,transcript_id:=factor(transcript_id,levels=rev(order_ids))]
  means[,group:=factor(group,levels=GROUP_ORDER,labels=unname(GROUP_LABELS[GROUP_ORDER]))]
  gene_out <- file.path(OUT_DIR,gene)
  dir.create(gene_out,recursive=TRUE,showWarnings=FALSE)
  fwrite(means,file.path(gene_out,'mean_normalized_counts_by_group.tsv'),sep='\t')
  plot_height <- 0.16*length(ids) + 0.9
  # Arithmetic mean of DESeq2-normalized counts by neuropathological group
  base <- ggplot(means,aes(x=group,y=transcript_id,fill=mean_normalized_count)) +
    geom_tile(color='white',linewidth=0.5) +
    geom_text(aes(label=sprintf('%.1f',mean_normalized_count)),size=(font_size-1)/.pt) +
    scale_x_discrete(expand=expansion(mult=0.01)) +
    scale_y_discrete(expand=expansion(mult=0.02)) +
    labs(title=paste(gene,'mean normalized counts'),
         x=NULL,y=NULL,fill='Mean normalized\ncounts') +
    theme_cwow(legend_position='right') + theme_rotate_x() +
    theme(panel.grid=element_blank())
  p <- base + scale_fill_gradient(low='white',high=down_color,na.value='grey85')
  save_plot(p,'mean_normalized_counts',width=PLOT_WIDTH,height=plot_height,out_dir=gene_out)
  if (SAVE_LOG_COLOR_VERSION) {
    p_log <- base + scale_fill_gradient(low='white',high=down_color,
                                       trans='log1p',na.value='grey85')
    save_plot(p_log,'mean_normalized_counts_log_color',width=PLOT_WIDTH,height=plot_height,out_dir=gene_out)
  }
  message(gene,': saved ',length(ids),' isoforms to ',gene_out)
}
message('DONE. Output: ',OUT_DIR)
