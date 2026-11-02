# 08 | ITPKB and HSPA5: direct LBD-vs-AD tests, fold-change correlations,
#      shrunken-LFC heatmap, and normalized-count heatmaps.
# Run interactively in Posit Workbench. No DESeq2 refitting.
# Requires: data.table, ggplot2, DESeq2, SummarizedExperiment, scales.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(DESeq2)
  library(SummarizedExperiment)
  library(grid)
})

# ----------------------------- EDIT PATHS -----------------------------------
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
SNAPSHOT <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_194009')
ASHR_TABLES <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/DTE_Figures',
                         '06f_ashr_shrunken_20261012_194009','tables')
ANNOTATION <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/DTE_with_gene_names',
                        'AD_vs_CONTROL','DTE_results_structure_annotated.tsv.gz')
# Use the previous opposite-direction table to select the EXACT transcript IDs.
OPPOSITE_TSV <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/DTE_Figures',
                          '07_poster_DTE_heatmap_UpSet_shrunken',
                          'UpSet_opposite_direction_transcript_membership.tsv')
OUT <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/DTE_Figures',
                 '08_ITPKB_HSPA5_direct_AD_comparison')
WIDTH <- 8.5; HEIGHT <- 5.5; BASE_SIZE <- 20; DPI <- 300
FDR <- 0.05
MAX_BACKGROUND_POINTS <- 25000L  # sampled for visualization ONLY; correlation uses all transcripts
set.seed(20261013)
# ---------------------------------------------------------------------------

dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,'08_log.txt')
logit <- function(...) {
  s <- paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),paste0(...,collapse=''),'|')
  message(s); cat(s,'\n',file=LOG,append=TRUE)
}
savefig <- function(p,name) {
  ggplot2::ggsave(file.path(OUT,paste0(name,'.pdf')),p,width=WIDTH,height=HEIGHT,units='in',bg='white')
  ggplot2::ggsave(file.path(OUT,paste0(name,'.png')),p,width=WIDTH,height=HEIGHT,units='in',dpi=DPI,bg='white')
}
comparisons <- c('AD_vs_CONTROL','LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL',
                 'LBD_ATS_vs_CONTROL','LBD_S_vs_AD','LBD_AS_vs_AD','LBD_ATS_vs_AD')
group_labels <- c(CONTROL='Control',AD='AD(AT)',LBD_S='LBD(S)',
                  LBD_AS='LBD(AS)',LBD_ATS='LBD(ATS)')
comparison_labels <- c(AD_vs_CONTROL='AD(AT) vs Control',
                       LBD_S_vs_CONTROL='LBD(S) vs Control',
                       LBD_AS_vs_CONTROL='LBD(AS) vs Control',
                       LBD_ATS_vs_CONTROL='LBD(ATS) vs Control',
                       LBD_S_vs_AD='LBD(S) vs AD(AT)',
                       LBD_AS_vs_AD='LBD(AS) vs AD(AT)',
                       LBD_ATS_vs_AD='LBD(ATS) vs AD(AT)')

# Prefer the exact IDs already established in the previous annotated UpSet analysis.
# Fallback is the known IDs from that analysis; confirm against annotation below.
selected <- data.table(transcript_id=c('ISOMT_701261','ISOMT_7517805'),
                       gene_name=c('ITPKB','HSPA5'))
if (file.exists(OPPOSITE_TSV)) {
  o <- fread(OPPOSITE_TSV)
  if (all(c('transcript_id','gencode_gene_name') %in% names(o))) {
    x <- unique(o[gencode_gene_name %in% c('ITPKB','HSPA5'),
                  .(transcript_id,gene_name=gencode_gene_name)])
    if (nrow(x)) selected <- x
  }
}
if (file.exists(ANNOTATION)) {
  a <- fread(ANNOTATION,select=c('transcript_id','gene_name','gencode_gene_id'))
  a <- unique(a)
  if (anyDuplicated(a$transcript_id)) stop('Duplicate transcript IDs in annotation')
  selected <- merge(selected,a[,.(transcript_id,annotated_name=gene_name,gencode_gene_id)],
                    by='transcript_id',all.x=TRUE)
  if (any(!is.na(selected$annotated_name) & selected$gene_name != selected$annotated_name))
    stop('Gene-symbol mismatch in GENCODE annotation; inspect selected IDs')
}
if (!nrow(selected)) stop('No ITPKB/HSPA5 transcripts selected')
logit('Selected transcripts: ',paste(selected$transcript_id,collapse=', '))
fwrite(selected,file.path(OUT,'selected_transcript_ids.tsv'),sep='\t')

# Load 06f data once per contrast. Use all finite transcripts for correlation;
# only retain the selected transcript rows for the detailed comparisons.
all_target <- list(); control_lfc <- list()
for (nm in comparisons) {
  f <- file.path(ASHR_TABLES,paste0(nm,'_DTE_ashr_shrunken.tsv.gz'))
  if (!file.exists(f)) stop('Missing ashr table: ',f)
  header <- names(fread(f,nrows=0))
  required <- c('transcript_id','padj','log2FC_shrunken')
  if (!all(required %in% header)) stop('Missing columns in ',f)
  optional <- intersect(c('log2FoldChange','baseMean','pvalue','lfcSE'),header)
  d <- fread(f,select=c(required,optional),showProgress=FALSE)
  if (anyDuplicated(d$transcript_id)) stop('Duplicated transcript IDs in ',nm)
  z <- d[transcript_id %in% selected$transcript_id]
  z[,comparison:=nm]
  all_target[[nm]] <- z
  if (nm %in% comparisons[1:4]) {
    control_lfc[[nm]] <- d[,.(transcript_id,log2FC_shrunken)]
    setnames(control_lfc[[nm]],'log2FC_shrunken',nm)
  }
  logit('Read ',nm,'; target rows=',nrow(z))
  rm(d); gc(verbose=FALSE)
}
target <- rbindlist(all_target,fill=TRUE)
target <- merge(target,selected,by='transcript_id',all.x=TRUE)
target[, comparison_label := unname(comparison_labels[comparison])]
target[, significance := fifelse(is.finite(padj)&padj<FDR,'FDR < 0.05','Not significant')]
target[, direction := fifelse(is.finite(padj)&padj<FDR & log2FC_shrunken>0,'Up',
                              fifelse(is.finite(padj)&padj<FDR & log2FC_shrunken<0,'Down','NS'))]
setorder(target,gene_name,transcript_id,comparison)
fwrite(target,file.path(OUT,'ITPKB_HSPA5_all_contrasts.tsv'),sep='\t')
fwrite(target[comparison %in% c('LBD_S_vs_AD','LBD_AS_vs_AD','LBD_ATS_vs_AD')],
       file.path(OUT,'ITPKB_HSPA5_LBD_vs_AD_significance.tsv'),sep='\t')

# Heatmap 1: seven contrasts, faceted into disease vs Control and LBD vs AD.
# Short row labels prevent clipping on a 5 x 5.5 inch poster figure.
lfc_plot <- copy(target)
lfc_plot[, gene_name := factor(gene_name, levels=c('ITPKB','HSPA5'))]
lfc_plot[, panel := fifelse(comparison %in% comparisons[1:4],
                            'Disease vs Control', 'LBD vs AD')]
lfc_plot[, panel := factor(panel, levels=c('Disease vs Control','LBD vs AD'))]
short_labels <- c(AD_vs_CONTROL='AD(AT)', LBD_S_vs_CONTROL='LBD(S)',
                  LBD_AS_vs_CONTROL='LBD(AS)', LBD_ATS_vs_CONTROL='LBD(ATS)',
                  LBD_S_vs_AD='LBD(S)', LBD_AS_vs_AD='LBD(AS)',
                  LBD_ATS_vs_AD='LBD(ATS)')
# Unique y positions distinguish repeated LBD labels across facet panels.
lfc_plot[, comparison_short := factor(comparison,
                                     levels=rev(comparisons),
                                     labels=unname(short_labels[rev(comparisons)]))]
# Faceting with free y scales and space gives each comparison its own row.
# Factor labels are duplicated across facets but the underlying levels stay distinct.
lfc_plot[, comparison_short := factor(comparison, levels=rev(comparisons))]
if (anyDuplicated(lfc_plot[,.(gene_name,comparison)]))
  stop('More than one transcript per gene/comparison; check target transcript selection.')
p_lfc <- ggplot(lfc_plot, aes(x=gene_name,y=comparison_short,fill=log2FC_shrunken)) +
  geom_tile(color='white',linewidth=0.7) +
  geom_text(aes(
    label=ifelse(is.finite(log2FC_shrunken),
                 sprintf('%.1f%s',log2FC_shrunken,
                         ifelse(significance=='FDR < 0.05','*','')),'NA'),
    color=ifelse(is.finite(log2FC_shrunken) & log2FC_shrunken > 20,
                 'white','black')
  ), size=4.1,fontface='plain',show.legend=FALSE) +
  scale_color_identity(guide='none') +
  facet_grid(rows=vars(panel),scales='free_y',space='free_y',switch='y') +
  scale_y_discrete(labels=function(x) unname(short_labels[as.character(x)]),
                   expand=expansion(mult=0)) +
  scale_x_discrete(expand=expansion(mult=0)) +
  scale_fill_gradient2(low='#377EB8',mid='white',high='#E41A1C',midpoint=0,
                       name='Shrunken log2FC',guide=guide_colorbar(barwidth=unit(2.1,'cm'),
                                                                    barheight=unit(0.35,'cm'),
                                                                    title.position='top')) +
  labs(title='ITPKB and HSPA5',x=NULL,y=NULL,
       caption='* DESeq2 FDR < 0.05') +
  theme_minimal(base_size=20) +
  theme(axis.text.x=element_text(size=20,margin=margin(t=3)),
        axis.text.y=element_text(size=16,margin=margin(r=4)),
        plot.title=element_text(face='bold',size=20,hjust=0.5,margin=margin(b=5)),
        plot.caption=element_text(size=11,hjust=0),
        strip.text.y.left=element_text(size=11,face='bold',angle=90),
        strip.placement='outside',strip.background=element_rect(fill='grey94',color=NA),
        panel.spacing.y=unit(0.1,'cm'),panel.grid=element_blank(),
        legend.position='none',legend.direction='horizontal',
        legend.title=element_text(size=11),legend.text=element_text(size=10),
        plot.margin=margin(8,10,8,8))
# Only this contrast heatmap is 5 x 5.5 inches; other figures retain their settings.
ggsave(file.path(OUT,'01_ITPKB_HSPA5_shrunken_LFC_heatmap.pdf'),p_lfc,
       width=5,height=5.5,units='in',bg='white')
ggsave(file.path(OUT,'01_ITPKB_HSPA5_shrunken_LFC_heatmap.png'),p_lfc,
       width=5,height=5.5,units='in',dpi=DPI,bg='white')

# Export the identical shrunken-log2FC color scale as a separate PDF.
# Extract the guide from the plot rather than recreating a potentially different scale.
p_lfc_with_legend <- p_lfc +
  theme(legend.position='bottom', legend.direction='horizontal',
        legend.title=element_text(size=20),legend.text=element_text(size=20))
legend_gtable <- ggplotGrob(p_lfc_with_legend)
legend_idx <- grep('^guide-box', legend_gtable$layout$name)
legend_idx <- legend_idx[vapply(legend_gtable$grobs[legend_idx], function(g)
  !inherits(g, 'zeroGrob'), logical(1))]
if (length(legend_idx) != 1L) stop('Expected exactly one nonempty legend in the heatmap')
legend_grob <- legend_gtable$grobs[[legend_idx]]
grDevices::pdf(file.path(OUT,'01_ITPKB_HSPA5_shrunken_LFC_legend.pdf'),
               width=5,height=1.6,onefile=TRUE)
grid::grid.newpage()
grid::grid.draw(legend_grob)
grDevices::dev.off()
logit('Saved heatmap (5 x 5.5 in) and separate legend PDF')

# Scatter correlations: transcript-wide AD-vs-Control log2FC vs each LBD-vs-Control.
# The correlation is over ALL finite transcripts, NOT just two highlighted IDs.
# For display only, subsample background while always keeping target transcripts.
ad <- control_lfc[['AD_vs_CONTROL']]
cor_rows <- list()
for (nm in c('LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL')) {
  b <- merge(ad,control_lfc[[nm]],by='transcript_id',all=FALSE,sort=FALSE)
  setnames(b,c('AD_vs_CONTROL',nm),c('x','y'))
  b <- b[is.finite(x)&is.finite(y)]
  pear <- if(nrow(b)>2L) cor(b$x,b$y,method='pearson') else NA_real_
  spear <- if(nrow(b)>2L) cor(b$x,b$y,method='spearman') else NA_real_
  cor_rows[[nm]] <- data.table(comparison=nm,n_transcripts=nrow(b),
                               pearson_r=pear,spearman_rho=spear)
  highlighted <- merge(b,selected,by='transcript_id')
  bg <- b[!transcript_id %in% selected$transcript_id]
  if (nrow(bg)>MAX_BACKGROUND_POINTS) bg <- bg[sample.int(nrow(bg),MAX_BACKGROUND_POINTS)]
  bound <- max(abs(c(bg$x,bg$y,highlighted$x,highlighted$y)),na.rm=TRUE)
  if (!is.finite(bound) || bound<=0) bound <- 1
  p <- ggplot(bg,aes(x,y))+
    geom_point(alpha=0.15,size=0.5,color='grey45')+
    geom_abline(slope=1,intercept=0,linetype='dashed',color='grey30')+
    geom_hline(yintercept=0,linewidth=0.25)+geom_vline(xintercept=0,linewidth=0.25)+
    geom_point(data=highlighted,aes(x=x,y=y,color=gene_name),size=4,inherit.aes=FALSE)+
    geom_text(data=highlighted,aes(x=x,y=y,label=gene_name,color=gene_name),
              inherit.aes=FALSE,size=5,vjust=-0.8,check_overlap=TRUE,show.legend=FALSE)+
    scale_color_manual(values=c(ITPKB='#7B3294',HSPA5='#E66101'),drop=FALSE)+
    coord_cartesian(xlim=c(-bound,bound),ylim=c(-bound,bound),clip='off')+
    labs(title=paste('AD(AT) versus',unname(group_labels[sub('_vs_CONTROL','',nm)])),
         subtitle=sprintf('Transcript-wide Pearson r = %.3f | Spearman rho = %.3f | n = %s',
                          pear,spear,format(nrow(b),big.mark=',')),
         x='AD(AT) vs Control: shrunken log2FC',
         y=paste0(unname(group_labels[sub('_vs_CONTROL','',nm)]),' vs Control: shrunken log2FC'))+
    theme_minimal(base_size=BASE_SIZE)+
    theme(plot.title=element_text(size=18,face='bold'),plot.subtitle=element_text(size=12),
          axis.title=element_text(size=13),axis.text=element_text(size=11),
          legend.position='none',plot.margin=margin(12,12,12,12))
  savefig(p,paste0('02_LFC_correlation_',nm))
  rm(b,bg); gc(verbose=FALSE)
}
fwrite(rbindlist(cor_rows),file.path(OUT,'transcriptome_LFC_correlations.tsv'),sep='\t')
rm(control_lfc,ad); gc(verbose=FALSE)

# Heatmap 2: sample-normalized transcript counts, aggregated by neuropathology group.
# This uses DESeq2::counts(dds,normalized=TRUE) on ONLY selected rows;
# no model refitting and no loading all counts into a separate dense matrix.
dds_file <- file.path(SNAPSHOT,'fitted_disease_dds.rds')
if (!file.exists(dds_file)) stop('Missing fitted DDS: ',dds_file)
logit('Loading fitted DDS for normalized transcript counts: ',dds_file)
dds <- readRDS(dds_file)
if (!'group' %in% names(colData(dds))) stop('colData(dds) lacks group; inspect colData names')
if (is.null(rownames(dds))) stop('DDS lacks transcript rownames')
found <- intersect(selected$transcript_id,rownames(dds))
if (!length(found)) stop('None of the target IsoMatch transcripts are in the fitted DDS')
missing <- setdiff(selected$transcript_id,found)
if (length(missing)) logit('WARNING missing DDS transcript IDs: ',paste(missing,collapse=','))
if (is.null(sizeFactors(dds)) && is.null(normalizationFactors(dds)))
  stop('DDS has neither size factors nor normalization factors')
mat <- DESeq2::counts(dds[found,],normalized=TRUE)
meta <- data.table(sample_id=colnames(dds),group=as.character(colData(dds)$group))
if (!all(meta$group %in% names(group_labels)))
  stop('Unexpected DDS group values: ',paste(setdiff(unique(meta$group),names(group_labels)),collapse=','))
long <- as.data.table(as.table(mat))
setnames(long,c('V1','V2','N'),c('transcript_id','sample_id','normalized_count'))
long <- merge(long,meta,by='sample_id',all.x=TRUE)
long <- merge(long,selected[,.(transcript_id,gene_name)],by='transcript_id',all.x=TRUE)
long[,group_label:=factor(unname(group_labels[group]),levels=unname(group_labels))]
long[,row_label:=paste0(gene_name,' | ',transcript_id)]
fwrite(long,file.path(OUT,'ITPKB_HSPA5_normalized_counts_by_sample.tsv.gz'),sep='\t')
summary <- long[,.(n_samples=.N,median_normalized_count=median(normalized_count),
                    mean_normalized_count=mean(normalized_count),
                    proportion_zero=mean(normalized_count==0),
                    median_log2_norm_count=median(log2(normalized_count+1))),
                by=.(transcript_id,gene_name,group,group_label,row_label)]
fwrite(summary,file.path(OUT,'ITPKB_HSPA5_normalized_counts_by_group.tsv'),sep='\t')

# Group-level heatmap: log2(median normalized counts + 1), across all five groups.
summary[,log2_median_plus1:=log2(median_normalized_count+1)]
p_counts <- ggplot(summary,aes(group_label,row_label,fill=log2_median_plus1))+
  geom_tile(color='white',linewidth=1)+
  geom_text(aes(label=scales::comma(round(median_normalized_count,1))),size=4.5,color='black')+
  scale_fill_gradient(low='white',high='#377EB8',name='log2(median\ncount + 1)')+
  labs(title='ITPKB and HSPA5 normalized expression',
       subtitle='Tile = log2(median normalized count + 1); label = median count',x=NULL,y=NULL)+
  theme_minimal(base_size=BASE_SIZE)+
  theme(axis.text.x=element_text(angle=30,hjust=1,size=13),
        axis.text.y=element_text(size=12),plot.title=element_text(size=18,face='bold'),
        plot.subtitle=element_text(size=11),panel.grid=element_blank(),
        legend.title=element_text(size=11),legend.text=element_text(size=11))
savefig(p_counts,'03_ITPKB_HSPA5_group_median_normalized_counts_heatmap')

# Individual-sample heatmap: each column is a donor/sample, ordered by group.
# Column annotations are conveyed by group blocks; no individual sample labels.
ord <- meta[order(factor(group,levels=names(group_labels)),sample_id),sample_id]
long[,sample_id:=factor(sample_id,levels=ord)]
p_samples <- ggplot(long,aes(sample_id,row_label,fill=log2(normalized_count+1)))+
  geom_tile()+facet_grid(~group_label,scales='free_x',space='free_x')+
  scale_fill_gradient(low='white',high='#377EB8',name='log2(norm.\ncount + 1)')+
  labs(title='ITPKB and HSPA5 across individual samples',
       subtitle='Normalized transcript counts | grouped by neuropathology',x='Samples',y=NULL)+
  theme_minimal(base_size=BASE_SIZE)+
  theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
        axis.text.y=element_text(size=11),strip.text=element_text(size=11),
        panel.grid=element_blank(),panel.spacing.x=grid::unit(1,'mm'),
        plot.title=element_text(size=18,face='bold'),plot.subtitle=element_text(size=12),
        legend.title=element_text(size=11),legend.text=element_text(size=11))
savefig(p_samples,'04_ITPKB_HSPA5_individual_normalized_counts_heatmap')

logit('DONE | outputs: ',OUT)
logit('IMPORTANT: significant disease-vs-control directions alone do NOT imply a significant direct LBD-vs-AD contrast.')
