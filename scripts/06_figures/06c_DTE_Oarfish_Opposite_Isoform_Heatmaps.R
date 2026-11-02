# ============================================================================
# 06d | Opposite-direction significant isoforms within the same gene
# Run directly in Posit Workbench. No DESeq2 fitting is performed.
# ============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# --------------------------- EDITABLE SETTINGS ------------------------------
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
SNAPSHOT <- file.path(ROOT, 'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_194009')
ANNOTATED <- file.path(ROOT, 'results/DTE_Oarfish_IsoMatchMerge/DTE_with_gene_names')
OUT <- file.path(ROOT, 'results/DTE_Oarfish_IsoMatchMerge/DTE_Figures/opposite_isoforms')
FDR <- 0.05
MIN_ABS_LOG2FC <- 0          # 0 means any nonzero fold change
MAX_GENES_PER_FIGURE <- 35L # choose genes with strongest opposite-direction evidence
MAX_TRANSCRIPTS_PER_GENE <- 10L # include strongest significant transcripts per direction
INCLUDE_TDP43 <- FALSE
MAKE_ALL_COMPARISONS_HEATMAP <- TRUE
MAKE_SAMPLE_MEAN_HEATMAPS <- TRUE  # group-mean normalized expression from fitted DDS
DDS_FILE <- file.path(SNAPSHOT, 'fitted_disease_dds.rds')
DPI <- 300
DOWN_COLOR <- '#377EB8'
UP_COLOR <- '#E41A1C'
# ---------------------------------------------------------------------------

dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
LOG <- file.path(OUT, 'opposite_isoform_heatmaps.log')
log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), '%Y-%m-%d %H:%M:%S'), ' | ', paste0(..., collapse=''))
  message(msg)
  cat(msg, '\n', file=LOG, append=TRUE)
}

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
  LBD_ATS_vs_LBD_AS=c('LBD_ATS','LBD_AS')
)
LABELS <- c(CONTROL='Control', AD='AD(AT)', LBD_S='LBD(S)',
            LBD_AS='LBD(AS)', LBD_ATS='LBD(ATS)')
if (INCLUDE_TDP43) COMPARISONS[['TDP43_positive_vs_negative']] <- c('Positive','Negative')

save_plot <- function(p, stem, width, height) {
  ggsave(paste0(stem,'.pdf'), p, width=width, height=height, limitsize=FALSE)
  ggsave(paste0(stem,'.png'), p, width=width, height=height,
         dpi=DPI, bg='white', limitsize=FALSE)
}

display_group <- function(x) ifelse(x %in% names(LABELS), unname(LABELS[x]), x)

read_annotated <- function(nm) {
  candidates <- file.path(ANNOTATED, nm,
                          c('DTE_results_structure_annotated.tsv.gz',
                            'DTE_results_structure_annotated.tsv'))
  f <- candidates[file.exists(candidates)][1]
  if (is.na(f)) stop('Missing annotated full DTE results for ',nm,
                     '. Run 05b first. Expected: ',candidates[1])
  cols <- names(fread(f,nrows=0))
  needed <- c('transcript_id','gene_id','gencode_gene_id','gene_name',
              'annotation_status','log2FoldChange','padj')
  if (!all(needed %in% cols)) stop('Missing columns in ',f,': ',
                                   paste(setdiff(needed,cols),collapse=', '))
  d <- fread(f, select=needed, showProgress=FALSE)
  if (anyDuplicated(d$transcript_id)) stop('Duplicate transcript IDs in ',f)
  d[,transcript_id:=as.character(transcript_id)]
  d[,gene_name:=as.character(gene_name)]
  d[,gencode_gene_id:=as.character(gencode_gene_id)]
  # Do NOT use IsoMatch gene_id to merge unrelated genes; use assigned GENCODE IDs.
  # No supported assignment -> exclude from opposite-isoform grouping.
  d <- d[!is.na(gencode_gene_id) & nzchar(gencode_gene_id) &
           !is.na(padj) & is.finite(padj) & padj < FDR &
           is.finite(log2FoldChange) & abs(log2FoldChange)>MIN_ABS_LOG2FC]
  d[,direction:=fifelse(log2FoldChange>0,'Up','Down')]
  d
}

# A gene qualifies only when >=1 distinct significant transcript is Up AND >=1 is Down.
# All qualifying significant transcripts are exported, even when the plot is capped.
select_opposite <- function(d) {
  if (!nrow(d)) return(d)
  qualifying <- d[,.(n_up=uniqueN(transcript_id[direction=='Up']),
                     n_down=uniqueN(transcript_id[direction=='Down']),
                     best_up_fdr=if(any(direction=='Up')) min(padj[direction=='Up']) else NA_real_,
                     best_down_fdr=if(any(direction=='Down')) min(padj[direction=='Down']) else NA_real_),
                  by=gencode_gene_id][n_up>=1 & n_down>=1]
  if (!nrow(qualifying)) return(d[0])
  qualifying[,gene_rank_fdr:=pmax(best_up_fdr,best_down_fdr)]
  setorder(qualifying,gene_rank_fdr,gencode_gene_id)
  qualifying[,gene_rank:=seq_len(.N)]
  ans <- merge(d,qualifying,by='gencode_gene_id',sort=FALSE)
  setorder(ans,gene_rank,-log2FoldChange,padj,transcript_id)
  ans
}

# Plot cap is applied by gene; for selected genes retain BOTH directions.
plot_subset <- function(d) {
  if (!nrow(d)) return(d)
  z <- copy(d[gene_rank<=MAX_GENES_PER_FIGURE])
  z <- z[order(padj,-abs(log2FoldChange),transcript_id),
         head(.SD,MAX_TRANSCRIPTS_PER_GENE),by=.(gencode_gene_id,direction)]
  setorder(z,gene_rank,-log2FoldChange,padj,transcript_id)
  z[,gene_label:=fifelse(!is.na(gene_name) & nzchar(gene_name),
                         gene_name,gencode_gene_id)]
  # Unique labels even when the same gene has several transcript models.
  z[,row_label:=paste0(gene_label,' | ',transcript_id)]
  z
}

# One-column signed-log2FC heatmap with grouping by gene.
plot_effect <- function(z,nm) {
  if (!nrow(z)) return(invisible(NULL))
  z <- copy(z)
  z[,row_label:=factor(row_label,levels=rev(unique(row_label)))]
  group_text <- paste(display_group(COMPARISONS[[nm]]),collapse=' vs ')
  max_fc <- max(1,abs(z$log2FoldChange))
  p <- ggplot(z,aes(x='log2FC',y=row_label,fill=log2FoldChange))+
    geom_tile(color='white',linewidth=0.4,width=0.85,height=0.95)+
    geom_text(aes(label=sprintf('%+.2f',log2FoldChange)),size=2.5)+
    scale_fill_gradient2(low=DOWN_COLOR,mid='white',high=UP_COLOR,
                         midpoint=0,limits=c(-max_fc,max_fc),name='log2FC')+
    labs(title=paste0('Oppositely regulated isoforms: ',group_text),
         subtitle=paste0('Both directions significant (FDR < ',FDR,
                         '); positive log2FC = higher in first group'),x=NULL,y=NULL)+
    theme_minimal(base_size=11)+
    theme(panel.grid=element_blank(),axis.text.y=element_text(size=7.5),
          plot.title=element_text(face='plain',size=13),
          plot.subtitle=element_text(size=9),axis.title=element_text(face='plain'))
  save_plot(p,file.path(OUT,nm,'opposite_isoforms_log2FC'),
            11,max(5,0.28*nrow(z)+2.3))
}

all_hits <- list()
all_summary <- list()
selected <- list()
for (nm in names(COMPARISONS)) {
  log_msg('START ',nm)
  dir.create(file.path(OUT,nm),recursive=TRUE,showWarnings=FALSE)
  d <- read_annotated(nm)
  opp <- select_opposite(d)
  all_hits[[nm]] <- copy(opp)[,comparison:=nm]
  n_genes <- uniqueN(opp$gencode_gene_id)
  all_summary[[nm]] <- data.table(comparison=nm,
    n_significant_transcripts=nrow(d),n_opposite_genes=n_genes,
    n_significant_transcripts_in_opposite_genes=nrow(opp),
    n_up_transcripts=sum(opp$direction=='Up'),
    n_down_transcripts=sum(opp$direction=='Down'))
  fwrite(opp,file.path(OUT,nm,'ALL_significant_opposite_isoforms.tsv.gz'),sep='\t')
  gene_table <- if(nrow(opp)) unique(opp[,.(gencode_gene_id,gene_name,n_up,n_down,
                                              best_up_fdr,best_down_fdr,gene_rank_fdr,gene_rank)])
                else data.table(gencode_gene_id=character(),gene_name=character(),
                                n_up=integer(),n_down=integer(),best_up_fdr=numeric(),
                                best_down_fdr=numeric(),gene_rank_fdr=numeric(),gene_rank=integer())
  fwrite(gene_table,file.path(OUT,nm,'opposite_gene_summary.tsv'),sep='\t')
  z <- plot_subset(opp)
  selected[[nm]] <- z
  fwrite(z,file.path(OUT,nm,'PLOTTED_opposite_isoforms.tsv'),sep='\t')
  if (nrow(z)) plot_effect(z,nm)
  else log_msg('No genes with opposite-direction significant isoforms: ',nm)
  log_msg('END ',nm,': ',n_genes,' genes, ',nrow(opp),' significant transcripts')
  rm(d,opp,z); invisible(gc())
}

summary_dt <- rbindlist(all_summary,use.names=TRUE,fill=TRUE)
fwrite(summary_dt,file.path(OUT,'opposite_isoform_summary_all_comparisons.tsv'),sep='\t')
all_dt <- rbindlist(all_hits,use.names=TRUE,fill=TRUE)
fwrite(all_dt,file.path(OUT,'ALL_opposite_isoforms_across_comparisons.tsv.gz'),sep='\t')

# Cross-comparison heatmap: rows are distinct transcripts, columns are comparisons.
# To keep interpretation clear, NA means NOT significant or NOT in an opposite-
# direction gene for that comparison; NA is NOT interpreted as log2FC=0.
if (MAKE_ALL_COMPARISONS_HEATMAP && nrow(all_dt)) {
  log_msg('Building cross-comparison signed-log2FC heatmap')
  chosen_genes <- unique(all_dt[,.(comparison,gencode_gene_id,gene_rank_fdr)])[
    ,.(best_opposite_fdr=min(gene_rank_fdr)),by=gencode_gene_id][
      order(best_opposite_fdr,gencode_gene_id)][seq_len(min(.N,MAX_GENES_PER_FIGURE)),gencode_gene_id]
  sub <- all_dt[gencode_gene_id %chin% chosen_genes]
  sub[,gene_label:=fifelse(!is.na(gene_name)&nzchar(gene_name),gene_name,gencode_gene_id)]
  sub[,row_label:=paste0(gene_label,' | ',transcript_id)]
  # One transcript can be eligible in multiple comparisons.
  sub <- unique(sub,by=c('comparison','transcript_id'))
  sub[,comparison:=factor(comparison,levels=names(COMPARISONS))]
  gene_order <- unique(sub[,.(gencode_gene_id,best=gene_rank_fdr)])[
    ,.(best=min(best)),by=gencode_gene_id][order(best,gencode_gene_id),gencode_gene_id]
  sub[,gene_order:=match(gencode_gene_id,gene_order)]
  setorder(sub,gene_order,-log2FoldChange,transcript_id)
  rows <- unique(sub$row_label)
  sub[,row_label:=factor(row_label,levels=rev(rows))]
  mx <- max(1,abs(sub$log2FoldChange))
  p <- ggplot(sub,aes(x=comparison,y=row_label,fill=log2FoldChange))+
    geom_tile(color='white',linewidth=0.25)+
    scale_fill_gradient2(low=DOWN_COLOR,mid='white',high=UP_COLOR,
                         midpoint=0,limits=c(-mx,mx),na.value='grey92',name='log2FC')+
    scale_x_discrete(drop=FALSE)+
    labs(title='Significant opposite-direction isoforms across comparisons',
         subtitle='Only significant isoforms from genes with both up- and downregulated transcripts in each comparison',
         x=NULL,y=NULL)+
    theme_minimal(base_size=10)+theme(panel.grid=element_blank(),
      axis.text.x=element_text(angle=45,hjust=1,size=8),
      axis.text.y=element_text(size=6.5),plot.title=element_text(face='plain'))
  save_plot(p,file.path(OUT,'opposite_isoforms_across_comparisons_log2FC'),
            13,max(6,0.23*length(rows)+2.8))
  fwrite(sub,file.path(OUT,'cross_comparison_plotted_transcripts.tsv'),sep='\t')
}

# Optional group-mean normalized expression (NOT log2FC) heatmaps.
# Extract only selected transcript rows from fitted DDS. Means are calculated
# on log2(normalized counts + 1), then row Z-scaled across the two groups.
# With only two columns, row Z-scores emphasize direction, not variability.
if (MAKE_SAMPLE_MEAN_HEATMAPS) {
  if (!file.exists(DDS_FILE)) {
    log_msg('WARNING: fitted DDS not found; skipping group-mean expression plots: ',DDS_FILE)
  } else {
    log_msg('Loading fitted disease DDS (may require substantial RAM)')
    dds <- readRDS(DDS_FILE)
    if (!'group' %in% colnames(as.data.frame(SummarizedExperiment::colData(dds))))
      stop('Fitted DDS has no group metadata')
    all_selected_ids <- unique(unlist(lapply(selected, function(x) x$transcript_id),use.names=FALSE))
    present_ids <- intersect(all_selected_ids,rownames(dds))
    log_msg('Selected transcripts present in fitted DDS: ',length(present_ids),'/',length(all_selected_ids))
    if (length(present_ids)) {
      expr <- DESeq2::counts(dds[present_ids,,drop=FALSE],normalized=TRUE)
      expr <- log2(expr+1)
      md <- as.data.frame(SummarizedExperiment::colData(dds))
      md$group <- as.character(md$group)
      for (nm in intersect(names(selected),names(COMPARISONS))) {
        z <- copy(selected[[nm]][transcript_id %chin% rownames(expr)])
        if (!nrow(z)) next
        pair <- COMPARISONS[[nm]]
        samples <- which(md$group %in% pair)
        if (!length(samples) || any(!pair %in% md$group[samples])) {
          log_msg('Skipping group means for ',nm,': group missing in fitted DDS')
          next
        }
        subexpr <- expr[z$transcript_id,samples,drop=FALSE]
        sample_groups <- md$group[samples]
        means <- sapply(pair,function(g) rowMeans(subexpr[,sample_groups==g,drop=FALSE]))
        if (is.null(dim(means))) means <- matrix(means,ncol=2,
                                                 dimnames=list(z$transcript_id,pair))
        rownames(means) <- z$transcript_id
        # Row-centered log2 normalized counts: negative means below that
        # transcript's two-group average, positive means above.
        # Explicitly preserve matrix identities. as.table() -> data.table
        # is version-dependent and may not yield Var1/Var2/N columns.
        means <- as.matrix(means)
        stopifnot(nrow(means) == nrow(z), ncol(means) == length(pair))
        rownames(means) <- z$transcript_id
        colnames(means) <- pair
        centered <- sweep(means, 1L, rowMeans(means), FUN='-')
        # R matrices are column-major: each group contains all transcript rows.
        long <- data.table(
          transcript_id=rep(rownames(centered), times=ncol(centered)),
          group=rep(colnames(centered), each=nrow(centered)),
          centered_expression=as.vector(centered)
        )
        stopifnot(nrow(long) == length(centered),
                  !anyNA(long$transcript_id),
                  !anyNA(long$group),
                  all(is.finite(long$centered_expression)))
        z[,row_label:=factor(row_label,levels=rev(unique(row_label)))]
        long <- merge(long,z[,.(transcript_id,row_label)],by='transcript_id',sort=FALSE)
        long[,group:=factor(group,levels=rev(pair))]
        p <- ggplot(long,aes(x=group,y=row_label,fill=centered_expression))+
          geom_tile(color='white',linewidth=0.3)+
          scale_fill_gradient2(low=DOWN_COLOR,mid='white',high=UP_COLOR,
                               midpoint=0,name='Centered log2\nnormalized counts')+
          scale_x_discrete(labels=function(x) display_group(x))+
          labs(title=paste0('Opposite isoform expression: ',
                            paste(display_group(pair),collapse=' vs ')),
               subtitle='Mean log2(normalized counts + 1), centered per transcript across the two groups',
               x=NULL,y=NULL)+
          theme_minimal(base_size=11)+theme(panel.grid=element_blank(),
               axis.text.y=element_text(size=7.5),plot.title=element_text(face='plain'))
        save_plot(p,file.path(OUT,nm,'opposite_isoforms_group_mean_expression'),
                  11,max(5,0.28*nrow(z)+2.3))
        fwrite(data.table(transcript_id=rownames(means),
                          group1=pair[1],mean_log2_group1=means[,1],
                          group2=pair[2],mean_log2_group2=means[,2]),
               file.path(OUT,nm,'group_mean_log2_normalized_counts.tsv'),sep='\t')
      }
    }
    rm(dds); invisible(gc())
  }
}

writeLines(c(
  'Opposite-direction isoforms: interpretation and selection',
  paste('DTE snapshot:',SNAPSHOT),paste('Annotation folder:',ANNOTATED),
  paste('FDR threshold:',FDR),paste('Minimum absolute log2FC:',MIN_ABS_LOG2FC),
  'A gene qualifies when at least one significant isoform has log2FC > 0',
  'AND a different significant isoform from that GENCODE gene has log2FC < 0.',
  'Grouping uses the conservative structure-aware GENCODE gene assignment,',
  'not the IsoMatch gene-group ID. Unassigned/ambiguous transcripts are excluded.',
  'All qualifying significant isoforms are saved in ALL_significant_opposite_isoforms.tsv.gz.',
  'Figure limits affect display only; they do not affect discovery/export.',
  'Positive log2FC means higher in the FIRST comparison group.',
  'Cross-comparison blank cells mean the transcript was not eligible in that comparison.',
  'Opposite DTE directions are NOT formal evidence of differential transcript usage.',
  'Formal DTU should be tested independently (e.g., DRIMSeq).'
),file.path(OUT,'README_interpretation.txt'))
log_msg('COMPLETE: ',OUT)
print(summary_dt)
