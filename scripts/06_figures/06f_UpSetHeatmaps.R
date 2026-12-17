# 06f | Target genes (default ITPKB and HSPA5): direct LBD-vs-AD tests,
#       fold-change correlations, shrunken-LFC heatmap, normalized-count heatmaps.
# Run interactively in Posit Workbench. No DESeq2 refitting.
# Requires: data.table, ggplot2, DESeq2, SummarizedExperiment, scales.
# Inputs (all inside one DTE snapshot): 06d ashr tables, 06e opposite-direction
# membership, 05b annotation, fitted disease DDS.
# Output: <DTE snapshot>/DTE_Figures/<genes>_direct_AD_comparison/.
# Paths/style: cwow_plot_functions.R.

source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
suppressPackageStartupMessages({
  library(DESeq2)
  library(SummarizedExperiment)
  library(grid)
})

# ----------------------------- SETTINGS -------------------------------------
SNAPSHOT_NAME <- NULL   # NULL = newest finished 04a snapshot; or 'snapshot_<time>'
SNAPSHOT <- dte_snapshot(SNAPSHOT_NAME, c(DTE_COMPLETE_FILES,'fitted_disease_dds.rds'))
TARGET_GENES <- c('ITPKB','HSPA5')   # GENCODE gene symbols
# Optional exact IsoMatch transcript IDs for THIS snapshot (named by gene), e.g.
# c(ITPKB='ISOMT_123', HSPA5='ISOMT_456'). NULL = take the target genes'
# transcripts from the 06e opposite-direction membership table.
# ISOMT IDs change with every merge: never reuse IDs from an older merge.
TARGET_TRANSCRIPTS <- NULL
ASHR_TABLES <- file.path(SNAPSHOT,'DTE_Figures','ashr_shrunken','tables')   # 06d
ANNOTATION <- file.path(SNAPSHOT,'DTE_with_gene_names',
                        'AD_vs_CONTROL','DTE_results_structure_annotated.tsv.gz')   # 05b
OPPOSITE_TSV <- file.path(SNAPSHOT,'DTE_Figures','DTE_heatmap_UpSet_shrunken',
                          'UpSet_opposite_direction_transcript_membership.tsv.gz')  # 06e
OUT <- file.path(SNAPSHOT,'DTE_Figures',
                 paste0(paste(TARGET_GENES,collapse='_'),'_direct_AD_comparison'))
WIDTH <- 3.2; HEIGHT <- 3; BASE_SIZE <- font_size
FDR <- 0.05
MAX_BACKGROUND_POINTS <- 25000L  # sampled for visualization ONLY; correlation uses all transcripts
set.seed(20261013)
# ---------------------------------------------------------------------------

for (p in c(ASHR_TABLES,ANNOTATION)) if (!file.exists(p))
  stop('Missing input: ',p,'\nRun 05b and 06d for this snapshot first.')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,'target_genes_log.txt')
logit <- function(...) {
  s <- paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),paste0(...,collapse=''),'|')
  message(s); cat(s,'\n',file=LOG,append=TRUE)
}
savefig <- function(p,name,width=WIDTH,height=HEIGHT) save_plot(p,name,width=width,height=height)
comparisons <- c(DISEASE_VS_CONTROL,'LBD_S_vs_AD','LBD_AS_vs_AD','LBD_ATS_vs_AD')
comparison_labels <- setNames(comparison_label(comparisons),comparisons)
gene_colors <- setNames(rep_len(c('#7B3294','#E66101','#1B9E77','#E7298A'),length(TARGET_GENES)),
                        TARGET_GENES)

# Transcript selection for THIS snapshot (no IDs from older merges).
a <- unique(fread(ANNOTATION,select=c('transcript_id','gene_name','gencode_gene_id')))
if (anyDuplicated(a$transcript_id)) stop('Duplicate transcript IDs in annotation')
if (!is.null(TARGET_TRANSCRIPTS)) {
  selected <- data.table(transcript_id=unname(TARGET_TRANSCRIPTS),gene_name=names(TARGET_TRANSCRIPTS))
} else {
  if (!file.exists(OPPOSITE_TSV))
    stop('Missing ',OPPOSITE_TSV,'; run 06e_DTE_Poster_Heatmap_UpSet_Shrunken.R or set TARGET_TRANSCRIPTS')
  o <- fread(OPPOSITE_TSV)
  if (!all(c('transcript_id','gencode_gene_name') %in% names(o)))
    stop('Unexpected columns in ',OPPOSITE_TSV)
  selected <- unique(o[gencode_gene_name %in% TARGET_GENES,
                       .(transcript_id,gene_name=gencode_gene_name)])
}
selected <- merge(selected,a[,.(transcript_id,annotated_name=gene_name,gencode_gene_id)],
                  by='transcript_id',all.x=TRUE)
if (any(is.na(selected$annotated_name) | selected$gene_name != selected$annotated_name))
  stop('Selected transcript IDs do not match the 05b gene symbols of this snapshot: ',
       paste(selected$transcript_id,collapse=', '))
if (!nrow(selected)) stop('No opposite-direction transcripts for ',paste(TARGET_GENES,collapse=', '),
                          ' in this snapshot; set TARGET_TRANSCRIPTS to choose transcripts')
# Column label: gene symbol, plus transcript ID when a gene has several transcripts
selected[,tx_label:=if (.N>1L) paste0(gene_name,' | ',transcript_id) else gene_name,by=gene_name]
logit('Selected transcripts: ',paste(selected$transcript_id,collapse=', '))
fwrite(selected,file.path(OUT,'selected_transcript_ids.tsv'),sep='\t')

# Load 06d data once per contrast. Use all finite transcripts for correlation;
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
fwrite(target,file.path(OUT,'target_genes_all_contrasts.tsv'),sep='\t')
fwrite(target[comparison %in% c('LBD_S_vs_AD','LBD_AS_vs_AD','LBD_ATS_vs_AD')],
       file.path(OUT,'target_genes_LBD_vs_AD_significance.tsv'),sep='\t')

# Heatmap 1: seven contrasts, faceted into disease vs Control and LBD vs AD.
lfc_plot <- copy(target)
lfc_plot[, tx_label := factor(tx_label, levels=unique(selected[order(match(gene_name,TARGET_GENES)),tx_label]))]
lfc_plot[, panel := fifelse(comparison %in% comparisons[1:4],
                            'Disease vs Control', 'LBD vs AD')]
lfc_plot[, panel := factor(panel, levels=c('Disease vs Control','LBD vs AD'))]
# Short label = numerator group of the comparison
short_labels <- setNames(unname(group_labels[vapply(DISEASE_COMPARISONS[comparisons],`[`,'',1)]),
                         comparisons)
# Unique y positions distinguish repeated LBD labels across facet panels.
lfc_plot[, comparison_short := factor(comparison,
                                     levels=rev(comparisons),
                                     labels=unname(short_labels[rev(comparisons)]))]
# Faceting with free y scales and space gives each comparison its own row.
# Factor labels are duplicated across facets but the underlying levels stay distinct.
lfc_plot[, comparison_short := factor(comparison, levels=rev(comparisons))]
if (anyDuplicated(lfc_plot[,.(tx_label,comparison)]))
  stop('Duplicate transcript/comparison rows; check target transcript selection.')
p_lfc <- ggplot(lfc_plot, aes(x=tx_label,y=comparison_short,fill=log2FC_shrunken)) +
  geom_tile(color='white',linewidth=0.5) +
  geom_text(aes(
    label=ifelse(is.finite(log2FC_shrunken),
                 sprintf('%.1f%s',log2FC_shrunken,
                         ifelse(significance=='FDR < 0.05','*','')),'NA'),
    color=ifelse(is.finite(log2FC_shrunken) & log2FC_shrunken > 20,
                 'white','black')
  ), size=BASE_SIZE/.pt,fontface='plain',show.legend=FALSE) +
  scale_color_identity(guide='none') +
  facet_grid(rows=vars(panel),scales='free_y',space='free_y',switch='y') +
  scale_y_discrete(labels=function(x) unname(short_labels[as.character(x)]),
                   expand=expansion(mult=0)) +
  scale_x_discrete(expand=expansion(mult=0)) +
  scale_fill_gradient2(low=down_color,mid='white',high=up_color,midpoint=0,
                       name='Shrunken log2FC',guide=guide_colorbar(barwidth=unit(2.1,'cm'),
                                                                    barheight=unit(0.25,'cm'),
                                                                    title.position='top')) +
  # * = DESeq2 FDR < 0.05 (state in the figure legend)
  labs(title=paste(TARGET_GENES,collapse=' and '),x=NULL,y=NULL) +
  theme_cwow() +
  theme(strip.text.y.left=element_text(angle=90),
        strip.placement='outside',
        panel.spacing.y=unit(0.1,'cm'),panel.grid=element_blank(),
        legend.position='none')
savefig(p_lfc,'01_target_genes_shrunken_LFC_heatmap',
        width=0.7*uniqueN(lfc_plot$tx_label)+1.2,height=2.6)

# Export the identical shrunken-log2FC color scale as a separate PDF.
# Extract the guide from the plot rather than recreating a potentially different scale.
p_lfc_with_legend <- p_lfc +
  theme(legend.position='bottom', legend.direction='horizontal')
legend_gtable <- ggplotGrob(p_lfc_with_legend)
legend_idx <- grep('^guide-box', legend_gtable$layout$name)
legend_idx <- legend_idx[vapply(legend_gtable$grobs[legend_idx], function(g)
  !inherits(g, 'zeroGrob'), logical(1))]
if (length(legend_idx) != 1L) stop('Expected exactly one nonempty legend in the heatmap')
legend_grob <- legend_gtable$grobs[[legend_idx]]
grDevices::pdf(file.path(OUT,'01_target_genes_shrunken_LFC_legend.pdf'),
               width=1.6,height=0.6,onefile=TRUE)
grid::grid.newpage()
grid::grid.draw(legend_grob)
grDevices::dev.off()
logit('Saved heatmap and separate legend PDF')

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
    geom_point(alpha=0.15,size=0.3,stroke=0,color='grey45')+
    geom_abline(slope=1,intercept=0,linetype='dashed',color='grey30',linewidth=line_width)+
    geom_hline(yintercept=0,linewidth=0.25)+geom_vline(xintercept=0,linewidth=0.25)+
    geom_point(data=highlighted,aes(x=x,y=y,color=gene_name),size=1.8,inherit.aes=FALSE)+
    geom_text(data=highlighted,aes(x=x,y=y,label=gene_name,color=gene_name),
              inherit.aes=FALSE,size=BASE_SIZE/.pt,vjust=-0.8,check_overlap=TRUE,show.legend=FALSE)+
    annotate('text',x=-Inf,y=Inf,hjust=-0.05,vjust=1.3,size=(BASE_SIZE-1)/.pt,
             label=sprintf('r = %.2f, rho = %.2f\nn = %s',pear,spear,format(nrow(b),big.mark=',')))+
    scale_color_manual(values=gene_colors,drop=FALSE)+
    coord_cartesian(xlim=c(-bound,bound),ylim=c(-bound,bound),clip='off')+
    labs(title=paste('AD(AT) vs',unname(group_labels[sub('_vs_CONTROL','',nm)])),
         x='AD(AT) vs Control shrunken log2FC',
         y=paste0(unname(group_labels[sub('_vs_CONTROL','',nm)]),' vs Control shrunken log2FC'))+
    theme_cwow()+theme(legend.position='none')
  savefig(p,paste0('02_LFC_correlation_',nm),width=2.8,height=2.8)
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
fwrite(long,file.path(OUT,'target_genes_normalized_counts_by_sample.tsv.gz'),sep='\t')
summary <- long[,.(n_samples=.N,median_normalized_count=median(normalized_count),
                    mean_normalized_count=mean(normalized_count),
                    proportion_zero=mean(normalized_count==0),
                    median_log2_norm_count=median(log2(normalized_count+1))),
                by=.(transcript_id,gene_name,group,group_label,row_label)]
fwrite(summary,file.path(OUT,'target_genes_normalized_counts_by_group.tsv'),sep='\t')

# Group-level heatmap: log2(median normalized counts + 1), across all five groups.
summary[,log2_median_plus1:=log2(median_normalized_count+1)]
p_counts <- ggplot(summary,aes(group_label,row_label,fill=log2_median_plus1))+
  geom_tile(color='white',linewidth=0.5)+
  geom_text(aes(label=scales::comma(round(median_normalized_count,1))),size=(BASE_SIZE-1)/.pt,color='black')+
  scale_fill_gradient(low='white',high=down_color,name='log2(median\ncount + 1)')+
  # Tile = log2(median normalized count + 1); label = median count
  labs(title='Normalized expression by group',x=NULL,y=NULL)+
  theme_cwow(legend_position='right')+theme_rotate_x()+theme(panel.grid=element_blank())
savefig(p_counts,'03_target_genes_group_median_normalized_counts_heatmap',
        width=4.2,height=0.25*uniqueN(summary$row_label)+1.2)

# Individual-sample heatmap: each column is a donor/sample, ordered by group.
# Column annotations are conveyed by group blocks; no individual sample labels.
ord <- meta[order(factor(group,levels=group_levels),sample_id),sample_id]
long[,sample_id:=factor(sample_id,levels=ord)]
p_samples <- ggplot(long,aes(sample_id,row_label,fill=log2(normalized_count+1)))+
  geom_tile()+facet_grid(~group_label,scales='free_x',space='free_x')+
  scale_fill_gradient(low='white',high=down_color,name='log2(norm.\ncount + 1)')+
  labs(title='Normalized expression by sample',x='Samples',y=NULL)+
  theme_cwow(legend_position='right')+theme_blank_x()+
  theme(panel.grid=element_blank(),panel.spacing.x=grid::unit(1,'mm'))
savefig(p_samples,'04_target_genes_individual_normalized_counts_heatmap',
        width=6.5,height=0.25*uniqueN(long$row_label)+1.2)

logit('DONE | outputs: ',OUT)
logit('IMPORTANT: significant disease-vs-control directions alone do NOT imply a significant direct LBD-vs-AD contrast.')
