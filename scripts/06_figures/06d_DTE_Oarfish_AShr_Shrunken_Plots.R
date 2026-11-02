# ============================================================================
# 06f | CWOW Oarfish DTE: ASHR SHRUNKEN log2FC TABLES + FIGURES
# Source directly in Posit Workbench (no command-line arguments).
# DOES NOT LOAD FITTED DDS, RUN DESeq2, OR MODIFY ORIGINAL RESULTS.
# Designed to run alongside 06e with modest additional memory.
#
# Shrinkage: ashr::ash on the ORIGINAL DESeq2 Wald log2FC and lfcSE, jointly
# over all finite transcripts in each contrast. This is an empirical-Bayes
# ashr shrinkage of coefficient estimates; it is not a DESeq2 refit.
# Original pvalue/padj are unchanged; 06e sensitivity checks are pending.
# Transcript-level DTE, not gene-level DEG. Zero shrunken LFC => no direction.
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(ashr)
})

# --------------------------- EDITABLE SETTINGS ------------------------------
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
DTE_ROOT <- file.path(ROOT, 'results', 'DTE_Oarfish_IsoMatchMerge')
SNAPSHOT <- file.path(DTE_ROOT, 'snapshot_20261012_194009')
ANNOTATED <- file.path(DTE_ROOT, 'DTE_with_gene_names')
OUT <- file.path(DTE_ROOT, 'DTE_Figures', '06f_ashr_shrunken_20261012_194009')
INCLUDE_TDP43 <- TRUE
FDR <- 0.05
TOP_N_LABELS <- 5L
TOP_N_HEATMAP <- 10L  # per direction per comparison
TOP_N_CROSS <- 8L    # per direction per comparison, union across comparisons
MAX_OPPOSITE_GENES <- 30L
WRITE_FULL_TABLES <- TRUE
DPI <- 300L
UP_COLOR <- '#E41A1C'
DOWN_COLOR <- '#377EB8'
NS_COLOR <- '#B8B8B8'
# ---------------------------------------------------------------------------

if (!dir.exists(SNAPSHOT)) stop('Snapshot not found: ', SNAPSHOT)
for (pkg in c('data.table','ggplot2','ggrepel','ashr')) {
  if (!requireNamespace(pkg, quietly=TRUE)) stop('Missing R package: ',pkg)
}
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
for (sub in c('tables','volcano','heatmaps_per_comparison','heatmaps_cross_comparison',
              'heatmaps_summary','heatmaps_opposite_isoforms'))
  dir.create(file.path(OUT,sub), recursive=TRUE, showWarnings=FALSE)
LOG <- file.path(OUT,'06f_log.txt')
log_msg <- function(...) {
  msg <- paste0(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),' | ',paste0(...,collapse=''))
  message(msg); cat(msg,'\n',file=LOG,append=TRUE)
}

labels <- c(
  AD_vs_CONTROL='AD(AT) vs Control',
  LBD_S_vs_CONTROL='LBD(S) vs Control',
  LBD_AS_vs_CONTROL='LBD(AS) vs Control',
  LBD_ATS_vs_CONTROL='LBD(ATS) vs Control',
  LBD_S_vs_AD='LBD(S) vs AD(AT)',
  LBD_AS_vs_AD='LBD(AS) vs AD(AT)',
  LBD_ATS_vs_AD='LBD(ATS) vs AD(AT)',
  LBD_AS_vs_LBD_S='LBD(AS) vs LBD(S)',
  LBD_ATS_vs_LBD_S='LBD(ATS) vs LBD(S)',
  LBD_ATS_vs_LBD_AS='LBD(ATS) vs LBD(AS)'
)
if (INCLUDE_TDP43) labels <- c(labels,TDP43_positive_vs_negative='TDP-43+ vs TDP-43-')
control_names <- c('AD_vs_CONTROL','LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL')

save_plot <- function(p, stem, width=10, height=7.5) {
  ggsave(paste0(stem,'.pdf'),p,width=width,height=height,units='in',limitsize=FALSE)
  ggsave(paste0(stem,'.png'),p,width=width,height=height,units='in',dpi=DPI,limitsize=FALSE)
}

# Only load columns needed from annotation, avoiding a second full DTE table.
read_annotation <- function(nm) {
  paths <- file.path(ANNOTATED,nm,c('DTE_results_structure_annotated.tsv.gz',
                                   'DTE_results_structure_annotated.tsv'))
  paths <- paths[file.exists(paths)]
  if (!length(paths)) {
    log_msg('WARNING: no annotated file for ',nm,'; transcript IDs used as labels')
    return(NULL)
  }
  hdr <- names(fread(paths[1],nrows=0,showProgress=FALSE))
  keep <- intersect(c('transcript_id','gene_name','gencode_gene_id','annotation_status'),hdr)
  if (!'transcript_id' %in% keep) stop('Annotation lacks transcript_id: ',paths[1])
  a <- fread(paths[1],select=keep,showProgress=FALSE)
  if (anyDuplicated(a$transcript_id)) stop('Duplicated transcript IDs in annotation: ',nm)
  a
}

# ASHR works from Wald estimates and their SE. Using all finite transcript
# estimates in a contrast fits a single prior, rather than one prior per chunk.
# Unlike DESeq2::lfcShrink, this does not need to materialize the large DDS.
shrink_one <- function(d,nm) {
  good <- which(is.finite(d$log2FoldChange) & is.finite(d$lfcSE) & d$lfcSE > 0)
  if (length(good)<100L) stop('Too few valid Wald estimates for ashr: ',nm)
  log_msg('  ashr fit: ',length(good),' valid estimates')
  fit <- ashr::ash(betahat=d$log2FoldChange[good],
                   sebetahat=d$lfcSE[good],
                   mixcompdist='normal',method='fdr')
  d[,log2FC_shrunken:=NA_real_]
  d[,lfc_shrink_svalue:=NA_real_]
  d[good,log2FC_shrunken:=as.numeric(ashr::get_pm(fit))]
  # s-value is a false-sign-or-small risk measure, NOT a BH adjusted p-value.
  sv <- tryCatch(ashr::get_svalue(fit),error=function(e) NULL)
  if (!is.null(sv) && length(sv)==length(good))
    d[good,lfc_shrink_svalue:=as.numeric(sv)]
  d[,original_extreme_neg30:=is.finite(log2FoldChange) & log2FoldChange <= -29]
  d[,original_extreme_abs10:=is.finite(log2FoldChange) & abs(log2FoldChange)>=10]
  d
}

# Retain small selections for cross-comparison plots; never retain all 11 tables.
summary_rows <- list()
cross_rows <- list()
opp_rows <- list()

for (nm in names(labels)) {
  log_msg('START ',nm)
  source <- file.path(SNAPSHOT,nm,'DTE_results.tsv.gz')
  if (!file.exists(source)) {
    log_msg('WARNING: missing ',source,'; skipped')
    next
  }
  d <- fread(source,showProgress=FALSE)
  needed <- c('transcript_id','log2FoldChange','lfcSE','padj','pvalue','baseMean')
  if (length(setdiff(needed,names(d))))
    stop('Missing columns in ',nm,': ',paste(setdiff(needed,names(d)),collapse=', '))
  if (anyDuplicated(d$transcript_id)) stop('Duplicated transcript IDs in ',nm)
  a <- read_annotation(nm)
  if (!is.null(a)) d <- merge(d,a,by='transcript_id',all.x=TRUE,sort=FALSE)
  if (!'gene_name' %in% names(d)) d[,gene_name:=NA_character_]
  if (!'gencode_gene_id' %in% names(d)) d[,gencode_gene_id:=NA_character_]
  d[,gene_name:=as.character(gene_name)]
  d[,gencode_gene_id:=as.character(gencode_gene_id)]
  d <- shrink_one(d,nm)
  d[,comparison:=nm]
  d[,direction:=fifelse(is.finite(padj) & padj<FDR &
                          is.finite(log2FC_shrunken) & log2FC_shrunken>0,'Up',
                        fifelse(is.finite(padj) & padj<FDR &
                                  is.finite(log2FC_shrunken) & log2FC_shrunken<0,'Down','NS'))]
  d[,plot_label:=fifelse(!is.na(gene_name)&nzchar(trimws(gene_name)),
                         gene_name,transcript_id)]
  if (WRITE_FULL_TABLES)
    fwrite(d,file.path(OUT,'tables',paste0(nm,'_DTE_ashr_shrunken.tsv.gz')),sep='\t')
  sig <- d[direction!='NS']
  n_up <- sum(d$direction=='Up'); n_down <- sum(d$direction=='Down')
  summary_rows[[nm]] <- data.table(
    comparison=nm,label=unname(labels[nm]),n_tested=nrow(d),
    n_original_FDR05=sum(is.finite(d$padj)&d$padj<FDR),
    n_shrunk_direction_up=n_up,n_shrunk_direction_down=n_down,
    n_exact_minus30=sum(d$log2FoldChange == -30,na.rm=TRUE),
    n_original_below_minus29=sum(d$log2FoldChange < -29,na.rm=TRUE),
    n_valid_shrunk=sum(is.finite(d$log2FC_shrunken)),
    n_direction_flip=sum(is.finite(d$log2FoldChange)&is.finite(d$log2FC_shrunken)&
                           d$log2FoldChange*d$log2FC_shrunken<0),
    median_abs_original_sig=if(nrow(sig))median(abs(sig$log2FoldChange),na.rm=TRUE) else NA_real_,
    median_abs_shrunk_sig=if(nrow(sig))median(abs(sig$log2FC_shrunken),na.rm=TRUE) else NA_real_)

  # Volcano: shrunken x, ORIGINAL BH-FDR y. Clamp only for plotting infinite y.
  plot_d <- d[is.finite(log2FC_shrunken)&is.finite(padj)]
  plot_d[,neglog10FDR:=-log10(pmax(padj,.Machine$double.xmin))]
  picks <- list()
  for (dir in c('Up','Down')) {
    z <- sig[direction==dir & is.finite(log2FC_shrunken)]
    if (!nrow(z)) next
    z[,abs_shrunk:=abs(log2FC_shrunken)]
    setorder(z,padj,-abs_shrunk,transcript_id)
    picks[[paste0(dir,'_fdr')]] <- head(z,TOP_N_LABELS)
    z[,abs_shrunk:=abs(log2FC_shrunken)]
    setorder(z,-abs_shrunk,padj,transcript_id)
    picks[[paste0(dir,'_lfc')]] <- head(z,TOP_N_LABELS)
  }
  selected <- if(length(picks))unique(rbindlist(picks,fill=TRUE),by='transcript_id') else d[0]
  lab <- merge(plot_d,selected[,.(transcript_id)],by='transcript_id',sort=FALSE)
  fwrite(selected[,.(transcript_id,gene_name,gencode_gene_id,log2FoldChange,
                    log2FC_shrunken,lfcSE,padj,direction)],
         file.path(OUT,'tables',paste0(nm,'_volcano_labels.tsv')),sep='\t')
  p <- ggplot(plot_d,aes(x=log2FC_shrunken,y=neglog10FDR,color=direction))+
    geom_point(size=.65,alpha=.5)+
    scale_color_manual(values=c(Down=DOWN_COLOR,NS=NS_COLOR,Up=UP_COLOR),
                       breaks=c('Down','NS','Up'))+
    ggrepel::geom_text_repel(data=lab,aes(label=plot_label),size=3,
      max.overlaps=Inf,box.padding=.35,point.padding=.15,seed=123,
      min.segment.length=0,show.legend=FALSE)+
    labs(title=unname(labels[nm]),
      subtitle=sprintf('Original FDR < %.2f | Up: %s  Down: %s | ashr-shrunken effect sizes',
                       FDR,format(n_up,big.mark=','),format(n_down,big.mark=',')),
      x='Shrunken log2 fold change (ashr)',
      y=expression(-log[10]('original adjusted p-value (FDR)')),
      color='DTE direction',
      caption='Exploratory visualization: original DESeq2 FDR; sensitivity diagnostics pending.')+
    theme_bw(base_size=12)+theme(plot.title=element_text(face='bold'),
      panel.grid.minor=element_blank())
  save_plot(p,file.path(OUT,'volcano',paste0(nm,'_ashr_volcano')))

  # Per-comparison signed log2FC heatmap of top significant transcripts.
  if (nrow(sig)) {
    tops <- list()
    for (dir in c('Up','Down')) {
      z <- copy(sig[direction==dir & is.finite(log2FC_shrunken)])
      z[,abs_shrunk:=abs(log2FC_shrunken)]
    setorder(z,padj,-abs_shrunk,transcript_id)
      tops[[dir]] <- head(z,TOP_N_HEATMAP)
    }
    top <- rbindlist(tops,fill=TRUE)
    if (nrow(top)) {
      top[,row_label:=paste0(plot_label,' [',transcript_id,']')]
      top[,row_label:=factor(row_label,levels=rev(unique(row_label)))]
      h <- ggplot(top,aes(x=unname(labels[nm]),y=row_label,fill=log2FC_shrunken))+
        geom_tile(color='white',linewidth=.3)+
        scale_fill_gradient2(low=DOWN_COLOR,mid='white',high=UP_COLOR,
                             midpoint=0,name='Shrunken\nlog2FC')+
        labs(title=unname(labels[nm]),subtitle='Top significant transcripts per direction, ranked by original FDR',
             x=NULL,y=NULL)+theme_minimal(base_size=11)+
        theme(panel.grid=element_blank(),axis.text.x=element_text(angle=25,hjust=1))
      save_plot(h,file.path(OUT,'heatmaps_per_comparison',paste0(nm,'_top_DTE_ashr')),
                width=8,height=max(5,min(13,2.5+.32*nrow(top))))
    }
    # Union of top FDR hits across comparisons for cross-comparison heatmap.
    for (dir in c('Up','Down')) {
      z <- copy(sig[direction==dir & is.finite(log2FC_shrunken)])
      z[,abs_shrunk:=abs(log2FC_shrunken)]
    setorder(z,padj,-abs_shrunk,transcript_id)
      cross_rows[[paste0(nm,'_',dir)]] <- head(z[,.(transcript_id,plot_label)],TOP_N_CROSS)
    }
  }

  # Collect ONLY significant transcripts for opposite-isoform plotting.
  # Requires matching GENCODE gene identifiers, not IsoMatch gene groups.
  if (nrow(sig)) {
    opposite <- sig[!is.na(gencode_gene_id)&nzchar(gencode_gene_id),
      .(n_up=sum(direction=='Up'),n_down=sum(direction=='Down')),
      by=.(gencode_gene_id)]
    opposite <- opposite[n_up>0 & n_down>0]
    if (nrow(opposite)) {
      o <- sig[gencode_gene_id %in% opposite$gencode_gene_id,
               .(comparison,transcript_id,gencode_gene_id,gene_name,
                 log2FoldChange,log2FC_shrunken,padj,direction)]
      fwrite(o,file.path(OUT,'heatmaps_opposite_isoforms',
                         paste0(nm,'_opposite_significant_transcripts.tsv')),sep='\t')
      opp_rows[[nm]] <- data.table(comparison=nm,
                                  n_opposite_genes=nrow(opposite),
                                  n_opposite_transcripts=nrow(o))
      # Show up to MAX_OPPOSITE_GENES, with top 2 transcripts / direction / gene.
      setorder(opposite,-n_up,-n_down,gencode_gene_id)
      chosen <- head(opposite$gencode_gene_id,MAX_OPPOSITE_GENES)
      o <- o[gencode_gene_id %in% chosen]
      o[,abs_shrunk:=abs(log2FC_shrunken)]
      setorder(o,gencode_gene_id,direction,padj,-abs_shrunk)
      o <- o[,head(.SD,2L),by=.(gencode_gene_id,direction)]
      o[,row_label:=paste0(fifelse(is.na(gene_name)|!nzchar(gene_name),
                                     gencode_gene_id,gene_name),
                             ' | ',transcript_id)]
      o[,row_label:=factor(row_label,levels=rev(unique(row_label)))]
      ph <- ggplot(o,aes(x=unname(labels[nm]),y=row_label,fill=log2FC_shrunken))+
        geom_tile(color='white',linewidth=.3)+
        scale_fill_gradient2(low=DOWN_COLOR,mid='white',high=UP_COLOR,
                             midpoint=0,name='Shrunken\nlog2FC')+
        labs(title=paste0(unname(labels[nm]),' — opposite-direction isoforms'),
             subtitle='Genes with significant up- and downregulated transcripts (original FDR)',
             x=NULL,y=NULL)+theme_minimal(base_size=10)+
        theme(panel.grid=element_blank())
      save_plot(ph,file.path(OUT,'heatmaps_opposite_isoforms',
                             paste0(nm,'_opposite_isoforms_ashr')),
                width=10,height=max(5,min(26,2+.24*nrow(o))))
    }
  }

  # Small compact per-comparison table for cross-comparison matrix; re-read
  # shrunken files later only for selected transcripts, avoiding huge joins.
  log_msg('END ',nm,' | significant Up=',n_up,' Down=',n_down,
          ' | exactly -30=',summary_rows[[nm]]$n_exact_minus30)
  rm(d,a,plot_d,lab,p,selected,sig); invisible(gc())
}

if (!length(summary_rows)) stop('No comparisons processed. Check SNAPSHOT path.')
summary_dt <- rbindlist(summary_rows,fill=TRUE)
fwrite(summary_dt,file.path(OUT,'06f_all_comparisons_summary.tsv'),sep='\t')
if (length(opp_rows))
  fwrite(rbindlist(opp_rows,fill=TRUE),
         file.path(OUT,'heatmaps_opposite_isoforms','opposite_isoform_summary.tsv'),sep='\t')

# Summary counts: original FDR with shrunken effect-size direction.
summary_long <- melt(summary_dt,
  id.vars=c('comparison','label'),
  measure.vars=c('n_shrunk_direction_down','n_shrunk_direction_up'),
  variable.name='direction',value.name='n_transcripts')
summary_long[,direction:=fifelse(direction=='n_shrunk_direction_up','Up','Down')]
summary_long[,label:=factor(label,levels=rev(unname(labels[labels %in% summary_dt$comparison])))]
ps <- ggplot(summary_long,aes(x=direction,y=label,fill=n_transcripts))+
  geom_tile(color='white',linewidth=.6)+geom_text(aes(label=n_transcripts),size=3.4)+
  scale_fill_gradient(low='white',high='#377EB8',name='DTEs')+
  labs(title='Significant DTEs by comparison',
       subtitle='Original FDR < 0.05; direction from shrunken log2FC',x=NULL,y=NULL)+
  theme_minimal(base_size=12)+theme(panel.grid=element_blank())
save_plot(ps,file.path(OUT,'heatmaps_summary','all_comparisons_up_down'),width=8,height=7.5)
ctrl <- summary_long[comparison %in% control_names]
if (nrow(ctrl)) {
  ctrl[,label:=factor(as.character(label),levels=rev(unname(labels[control_names])))]
  pc <- ggplot(ctrl,aes(x=direction,y=label,fill=n_transcripts))+
    geom_tile(color='white',linewidth=.6)+geom_text(aes(label=n_transcripts),size=4)+
    scale_fill_gradient(low='white',high='#377EB8',name='DTEs')+
    labs(title='Disease groups versus Control',
         subtitle='Original FDR < 0.05; direction from shrunken log2FC',x=NULL,y=NULL)+
    theme_minimal(base_size=12)+theme(panel.grid=element_blank())
  save_plot(pc,file.path(OUT,'heatmaps_summary','disease_vs_control_up_down'),width=8,height=5.5)
}

# Cross-comparison signed LFC heatmap: selected union of significant transcripts.
# NA means no available shrunken estimate, NOT zero. All values are plotted
# even when a transcript is not significant in a particular comparison.
if (length(cross_rows) && WRITE_FULL_TABLES) {
  picks <- unique(rbindlist(cross_rows,fill=TRUE),by='transcript_id')
  ids <- picks$transcript_id
  mat_rows <- list()
  for (nm in summary_dt$comparison) {
    f <- file.path(OUT,'tables',paste0(nm,'_DTE_ashr_shrunken.tsv.gz'))
    if (!file.exists(f)) next
    dt <- fread(f,select=c('transcript_id','log2FC_shrunken'),showProgress=FALSE)
    dt <- dt[transcript_id %in% ids]
    dt[,comparison:=nm]
    mat_rows[[nm]] <- dt
    rm(dt);invisible(gc())
  }
  cross <- rbindlist(mat_rows,fill=TRUE)
  cross <- merge(cross,picks,by='transcript_id',all.x=TRUE,sort=FALSE)
  cross[,row_label:=paste0(plot_label,' [',transcript_id,']')]
  cross[,row_label:=factor(row_label,levels=rev(unique(paste0(picks$plot_label,
                                                              ' [',picks$transcript_id,']'))))]
  cross[,comparison:=factor(comparison,levels=summary_dt$comparison,
                            labels=summary_dt$label)]
  fwrite(cross,file.path(OUT,'heatmaps_cross_comparison',
                         'selected_transcripts_all_comparisons.tsv'),sep='\t')
  p_cross <- ggplot(cross,aes(x=comparison,y=row_label,fill=log2FC_shrunken))+
    geom_tile(color='white',linewidth=.1)+
    scale_fill_gradient2(low=DOWN_COLOR,mid='white',high=UP_COLOR,
                         midpoint=0,na.value='grey85',name='Shrunken\nlog2FC')+
    labs(title='Top significant DTEs across comparisons',
         subtitle='Transcript selection by original FDR; cells show shrunken log2FC in every contrast',
         x=NULL,y=NULL)+theme_minimal(base_size=10)+
    theme(panel.grid=element_blank(),axis.text.x=element_text(angle=50,hjust=1))
  save_plot(p_cross,file.path(OUT,'heatmaps_cross_comparison',
                              'all_comparisons_top_transcripts_ashr'),
            width=15,height=max(8,min(42,3+.19*nrow(picks))))
  control_cross <- cross[as.character(comparison) %in% unname(labels[control_names])]
  if (nrow(control_cross)) {
    p_control <- ggplot(control_cross,aes(x=comparison,y=row_label,fill=log2FC_shrunken))+
      geom_tile(color='white',linewidth=.1)+
      scale_fill_gradient2(low=DOWN_COLOR,mid='white',high=UP_COLOR,
                           midpoint=0,na.value='grey85',name='Shrunken\nlog2FC')+
      labs(title='Disease groups versus Control — shrunken DTE effects',
           subtitle='Selected transcripts across all contrasts; original FDR used for selection',
           x=NULL,y=NULL)+theme_minimal(base_size=10)+
      theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1))
    save_plot(p_control,file.path(OUT,'heatmaps_cross_comparison',
                                 'disease_vs_control_top_transcripts_ashr'),
              width=11,height=max(8,min(42,3+.19*nrow(picks))))
  }
}

writeLines(c(
  '06f: ASHR SHRUNKEN DTE EFFECT-SIZE FIGURES',
  paste('Original snapshot:',SNAPSHOT),
  paste('Output:',OUT),
  'No DESeq2 refitting; no original results overwritten.',
  'ashr::ash fitted to full set of finite original DESeq2 Wald log2FC/lfcSE per contrast.',
  'Original DESeq2 p-values and BH-adjusted FDR retained unchanged.',
  'Up/down classifications use original FDR and sign of shrunken log2FC.',
  'The ashr s-value is NOT a BH-adjusted p-value.',
  'Plots are preliminary pending 06e Cook/independent-filtering sensitivity analysis.',
  'Normalized-expression row-Z-score heatmaps are NOT recreated: shrinkage applies',
  'to differential effect estimates, not to normalized per-sample expression.',
  'Cross-comparison plots use top original-FDR hits, displaying shrunken effects',
  'in all comparisons regardless of significance in those other comparisons.'
),file.path(OUT,'README_06f.txt'))
log_msg('DONE. Figures and tables: ',OUT)
