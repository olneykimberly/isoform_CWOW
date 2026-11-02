# Poster-ready mean normalized transcript counts for ITPKB, SNCA and MAPT
# Run interactively in Posit Workbench. No DESeq2 refitting.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(DESeq2)
})

# ---- EDITABLE SETTINGS ----
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
DDS_FILE <- file.path(ROOT, 'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_194009/fitted_disease_dds.rds')
ATLAS_DIR <- file.path(ROOT, 'results/DTE_isoform_structure_investigation')
OUT_DIR <- file.path(ATLAS_DIR, 'poster_mean_normalized_counts')
GENES <- c('ITPKB','SNCA','MAPT')
FONT_SIZE <- 20
PLOT_WIDTH <- 12
DPI <- 300
# FALSE: selected isoforms from your previous atlas; TRUE: all modeled isoforms for each gene.
PLOT_ALL_MODELED <- FALSE
# TRUE adds one additional figure per gene with a log10(1+x) color transform.
SAVE_LOG_COLOR_VERSION <- TRUE

GROUP_ORDER <- c('CONTROL','AD','LBD_S','LBD_AS','LBD_ATS')
GROUP_LABELS <- c(CONTROL='Control',AD='AD(AT)',LBD_S='LBD(S)',LBD_AS='LBD(AS)',LBD_ATS='LBD(ATS)')
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
stopifnot(file.exists(DDS_FILE))

message('Reading fitted DDS: ', DDS_FILE)
dds <- readRDS(DDS_FILE)
if (!'group' %in% names(SummarizedExperiment::colData(dds))) {
  stop('The fitted DDS does not contain a group column.')
}
groups <- as.character(SummarizedExperiment::colData(dds)$group)
if (!all(groups %in% GROUP_ORDER)) {
  stop('Unrecognized DDS group values: ', paste(setdiff(unique(groups),GROUP_ORDER),collapse=', '),
       '\nEdit GROUP_ORDER and GROUP_LABELS to match your DDS metadata.')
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
  plot_height <- max(5.5, 2.6 + 0.58*length(ids))
  # Labels are 20-point and the plot expands vertically as needed to prevent overlap.
  base <- ggplot(means,aes(x=group,y=transcript_id,fill=mean_normalized_count)) +
    geom_tile(color='white',linewidth=0.9) +
    geom_text(aes(label=sprintf('%.1f',mean_normalized_count)),size=FONT_SIZE/2.845276) +
    scale_x_discrete(expand=expansion(mult=0.01)) +
    scale_y_discrete(expand=expansion(mult=0.02)) +
    labs(title=paste(gene,'mean normalized transcript counts'),
         subtitle='Arithmetic mean of DESeq2-normalized counts by neuropathological group',
         x=NULL,y=NULL,fill='Mean normalized\ncounts') +
    theme_minimal(base_size=FONT_SIZE) +
    theme(plot.title=element_text(size=FONT_SIZE,face='bold',margin=margin(b=10)),
          plot.subtitle=element_text(size=FONT_SIZE-4,margin=margin(b=12)),
          axis.text.x=element_text(size=FONT_SIZE,angle=0,hjust=0.5),
          axis.text.y=element_text(size=FONT_SIZE),
          legend.title=element_text(size=FONT_SIZE-3),
          legend.text=element_text(size=FONT_SIZE-3),
          panel.grid=element_blank(),
          plot.margin=margin(15,15,15,15))
  p <- base + scale_fill_gradient(low='white',high='#377EB8',na.value='grey85')
  stem <- file.path(gene_out,'mean_normalized_counts_poster')
  ggsave(paste0(stem,'.pdf'),p,width=PLOT_WIDTH,height=plot_height,units='in',bg='white',limitsize=FALSE)
  ggsave(paste0(stem,'.png'),p,width=PLOT_WIDTH,height=plot_height,units='in',dpi=DPI,bg='white',limitsize=FALSE)
  if (SAVE_LOG_COLOR_VERSION) {
    p_log <- base + scale_fill_gradient(low='white',high='#377EB8',
                                       trans='log1p',na.value='grey85')
    stem_log <- file.path(gene_out,'mean_normalized_counts_poster_log_color')
    ggsave(paste0(stem_log,'.pdf'),p_log,width=PLOT_WIDTH,height=plot_height,units='in',bg='white',limitsize=FALSE)
    ggsave(paste0(stem_log,'.png'),p_log,width=PLOT_WIDTH,height=plot_height,units='in',dpi=DPI,bg='white',limitsize=FALSE)
  }
  message(gene,': saved ',length(ids),' isoforms to ',gene_out)
}
message('DONE. Output: ',OUT_DIR)
