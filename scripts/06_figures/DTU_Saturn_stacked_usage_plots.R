# APOL2, RFTN1, ANAPC13, ADHFE1: satuRn isoform usage + transcript structures
# Run interactively in Posit Workbench after 04b and 05c; does NOT rerun satuRn.
# Inputs: DTU_DIR (04b filtered counts, 05c GENCODE annotation), the model
# metadata of the DTE snapshot 04b used, and the with_sr moderate IsoMatch GTF.
# Output: DTU_DIR/DTU_Figures_GENCODE/<genes>_isoform_usage_structures/.
# Paths/style: cwow_plot_functions.R.

source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')

# ---------------------------- EDITABLE SETTINGS ----------------------------
DTE_SNAPSHOT <- dtu_dte_snapshot()   # snapshot recorded by 04b
METADATA_FILE <- file.path(DTE_SNAPSHOT,'disease_model_metadata.tsv')
COUNT_FILE <- file.path(DTU_DIR,'DTU_filtered_counts_prop01_gene5_samples10.rds')   # 04b
GENCODE_DIR <- file.path(DTU_DIR,'GENCODE_annotated')   # 05c
ISOMATCH_GTF <- confidence_filter_file('confidence_filtered.gtf.gz')
GENES <- c('APOL2','RFTN1','ANAPC13','ADHFE1')
OUT_DIR <- file.path(DTU_DIR,'DTU_Figures_GENCODE',paste0(paste(GENES,collapse='_'),'_isoform_usage_structures'))
FDR <- 0.05
GROUP_ORDER <- group_levels
GROUP_LABELS <- group_labels
# Disease group -> its vs-Control comparison
DISEASE_CONTRASTS <- setNames(DISEASE_VS_CONTROL,
                              vapply(DISEASE_COMPARISONS[DISEASE_VS_CONTROL],`[`,'',1))
BASE_SIZE <- font_size
# Limit displayed isoforms to this many, combining the remainder into 'Other isoforms'.
# Set Inf to show every isoform. All isoforms are retained in exported tables.
MAX_DISPLAY_ISOFORMS <- 12L
# Significance calls remain in exported TSVs; no asterisks are drawn.
# ---------------------------------------------------------------------------

dir.create(OUT_DIR,recursive=TRUE,showWarnings=FALSE)
log_msg <- function(...) message(paste0(...,collapse=''))
save_fig <- function(p,stem,w,h) save_plot(p,stem,width=w,height=h,out_dir=OUT_DIR)

# Read just the annotation needed to identify the IsoMatch gene group(s).
ann_file <- file.path(GENCODE_DIR,'DTU_transcript_GENCODE_mapping.tsv.gz')
if (!file.exists(ann_file)) stop('Missing GENCODE mapping: ',ann_file)
ann <- fread(ann_file)
if (!'feature_id' %in% names(ann)) stop('Mapping needs feature_id. Columns: ',paste(names(ann),collapse=', '))
if (!'gene_name' %in% names(ann)) stop('Mapping needs gene_name. Columns: ',paste(names(ann),collapse=', '))
if (!'gene_id' %in% names(ann)) {
  # Recover IsoMatch gene_id from annotated DTU results, without guessing from ENSG IDs.
  af <- file.path(GENCODE_DIR,'AD_vs_CONTROL','DTU_transcript_results_GENCODE.tsv.gz')
  if (!file.exists(af)) stop('Mapping lacks gene_id and annotated DTU result missing: ',af)
  amap <- unique(fread(af,select=c('feature_id','gene_id')))
  ann <- merge(ann,amap,by='feature_id',all.x=TRUE,sort=FALSE)
}
ann <- unique(ann[,.(feature_id=as.character(feature_id),
                      gene_id=as.character(gene_id),gene_name=as.character(gene_name))])
if (anyDuplicated(ann$feature_id)) {
  bad <- ann[,.(n=.N),by=feature_id][n>1]
  stop('Conflicting gene assignments for ',nrow(bad),' transcripts in mapping. Resolve first.')
}
selected <- ann[gene_name %in% GENES & !is.na(gene_id) & nzchar(gene_id)]
for (g in GENES) {
  x <- selected[gene_name==g]
  if (!nrow(x)) stop('No annotated IsoMatch transcripts for ',g,'. Check GENCODE mapping.')
  log_msg(g,': ',uniqueN(x$gene_id),' IsoMatch gene group(s), ',nrow(x),' mapped transcripts')
}

# Metadata are exactly those used for the disease satuRn model.
if (!file.exists(METADATA_FILE)) stop('Missing model metadata: ',METADATA_FILE)
md <- fread(METADATA_FILE)
if (!all(c('sample_id','group') %in% names(md))) stop('Metadata needs sample_id and group')
md[,`:=`(sample_id=as.character(sample_id),group=gsub('-','_',toupper(as.character(group))))]
md <- md[group %in% GROUP_ORDER]
if (anyDuplicated(md$sample_id)) stop('Duplicate sample IDs in metadata')

# The 04b filtered count checkpoint, list(source_key, wide), is read once;
# only the target genes are retained.
if (!file.exists(COUNT_FILE)) stop('Filtered satuRn count checkpoint missing: ',COUNT_FILE,'; run 04b first')
log_msg('Reading existing count checkpoint: ',COUNT_FILE)
cp <- readRDS(COUNT_FILE)
if (!is.list(cp) || is.null(cp$wide) || is.null(cp$source_key))
  stop('Unexpected checkpoint format (expected list(source_key, wide)); rerun 04b')
if (!startsWith(cp$source_key, paste0(normalizePath(DTE_SNAPSHOT),'|')))
  stop('Count checkpoint was built from another DTE snapshot than DTE_snapshot_used.txt; rerun 04b')
wide <- as.data.table(cp$wide); rm(cp)
if (!all(c('gene_id','feature_id') %in% names(wide))) stop('Count checkpoint missing gene_id / feature_id')
wide[,`:=`(gene_id=as.character(gene_id),feature_id=as.character(feature_id))]
# Include ALL retained isoforms of every IsoMatch gene group assigned to each target,
# not just transcripts that passed a significance test or have an annotated symbol.
selected_gene_ids <- unique(selected$gene_id)
wide <- wide[gene_id %in% selected_gene_ids]
if (!nrow(wide)) stop('Neither target gene found in filtered count checkpoint')
if (anyDuplicated(wide$feature_id)) stop('Duplicate feature_id in checkpoint')
samples <- intersect(md$sample_id,names(wide))
if (!length(samples)) stop('No overlapping sample IDs between checkpoint and model metadata')
md <- md[match(samples,sample_id)]
if (anyNA(md$sample_id)) stop('Sample metadata matching failed')
if (any(!is.finite(as.matrix(wide[,..samples])))) stop('Non-finite count values')
# Map each IsoMatch gene group to exactly one requested symbol.
gene_to_symbol <- unique(selected[,.(gene_id,gene_name)])
if (anyDuplicated(gene_to_symbol$gene_id)) stop('One IsoMatch gene group maps to multiple requested symbols')
wide <- merge(wide,gene_to_symbol,by='gene_id',all.x=TRUE,sort=FALSE)

# Compute usage across all retained isoforms assigned to the gene PER DONOR, then group means.
# This is not the same as pooling counts across donors.
counts_long <- melt(wide,id.vars=c('gene_id','feature_id','gene_name'),
                    measure.vars=samples,variable.name='sample_id',value.name='FLNC_count',
                    variable.factor=FALSE)
counts_long[,FLNC_count:=as.numeric(FLNC_count)]
counts_long <- merge(counts_long,md[,.(sample_id,group)],by='sample_id',sort=FALSE)
counts_long[,gene_sample_total:=sum(FLNC_count),by=.(gene_name,sample_id)]
counts_long[,usage:=fifelse(gene_sample_total>0,FLNC_count/gene_sample_total,NA_real_)]
# Do not treat samples with zero gene counts as 0% isoform usage.
means <- counts_long[!is.na(usage),.(mean_usage=mean(usage),n_samples=.N),
                     by=.(gene_name,gene_id,feature_id,group)]
means[,usage_pct:=100*mean_usage]
fwrite(means,file.path(OUT_DIR,'target_genes_per_isoform_group_usage.tsv'),sep='\t')
fwrite(counts_long[,.(gene_name,gene_id,feature_id,sample_id,group,FLNC_count,
                      gene_sample_total,usage)],
       file.path(OUT_DIR,'target_genes_per_sample_usage.tsv.gz'),sep='\t')

# BH-significant satuRn DTU calls for each of the four disease-versus-Control contrasts.
call_list <- list()
for (grp in names(DISEASE_CONTRASTS)) {
  cmp <- unname(DISEASE_CONTRASTS[grp])
  f <- file.path(GENCODE_DIR,cmp,'DTU_transcript_results_GENCODE.tsv.gz')
  if (!file.exists(f)) stop('Missing DTU contrast: ',f)
  z <- fread(f)
  if (!all(c('feature_id','padj_BH') %in% names(z))) stop('Missing feature_id/padj_BH in ',f)
  effect_col <- intersect(c('estimates','estimate','logOR','log_odds_ratio'),names(z))[1]
  if (is.na(effect_col)) stop('No satuRn effect column in ',f)
  z <- z[feature_id %in% wide$feature_id]
  z[,`:=`(group=grp,comparison=cmp,
          significant=is.finite(as.numeric(padj_BH)) & as.numeric(padj_BH)<FDR,
          effect=as.numeric(get(effect_col)))]
  call_list[[grp]] <- z[,.(feature_id,group,comparison,padj_BH,effect,significant)]
}
calls <- rbindlist(call_list)
if (anyDuplicated(calls[,.(feature_id,group)])) stop('Duplicate DTU test rows; inspect annotated results')
calls <- merge(calls,unique(wide[,.(feature_id,gene_name,gene_id)]),by='feature_id',all.x=TRUE,sort=FALSE)
fwrite(calls,file.path(OUT_DIR,'target_genes_DTU_significance_by_disease.tsv'),sep='\t')

# Palette: distinct isoform colors shared between usage and structure figures.
# Isoforms are ordered by mean usage, and top isoforms displayed individually.
for (gene in GENES) {
  log_msg('Plotting: ',gene)
  gene_means <- copy(means[gene_name==gene])
  if (!nrow(gene_means)) stop('No nonzero gene expression for ',gene)
  ranks <- gene_means[,.(avg=mean(mean_usage)),by=feature_id][order(-avg,feature_id)]
  ids <- ranks$feature_id
  sig_ids <- unique(calls[gene_name==gene & significant==TRUE,feature_id])
  sig_ids <- intersect(ids,sig_ids)
  display_order <- c(sig_ids, setdiff(ids,sig_ids))
  n_display <- if(is.finite(MAX_DISPLAY_ISOFORMS)) as.integer(MAX_DISPLAY_ISOFORMS) else length(ids)
  if(length(sig_ids)>n_display) {
    warning(gene,': ',length(sig_ids),' significant isoforms exceed MAX_DISPLAY_ISOFORMS=',n_display,
            '. Showing ALL significant isoforms to preserve star annotations.')
    n_display <- length(sig_ids)
  }
  keep_ids <- head(display_order,n_display)
  log_msg(gene,': ',length(sig_ids),' unique significant DTU isoforms; ',length(keep_ids),' displayed separately')
  # Palette uses stable colors within each gene; change here if desired.
  palette <- grDevices::hcl.colors(length(keep_ids),palette='Dynamic')
  names(palette) <- keep_ids
  if (length(ids)>length(keep_ids)) palette <- c(palette,'Other isoforms'='#BDBDBD')
  gene_means[,isoform_display:=fifelse(feature_id %in% keep_ids,feature_id,'Other isoforms')]
  pdat <- gene_means[,.(usage_pct=sum(usage_pct)),by=.(group,isoform_display)]
  # Validate that every displayed bar is a complete within-gene distribution.
  totals <- pdat[,.(total_pct=sum(usage_pct)),by=group]
  if (any(abs(totals$total_pct-100)>0.01)) {
    warning(gene,': isoform usage does not sum to 100% for some groups. Inspect ',
            paste(totals[abs(total_pct-100)>0.01,group],collapse=', '))
  }
  fwrite(totals,file.path(OUT_DIR,paste0(gene,'_bar_total_QC.tsv')),sep='\t')
  pdat[,group:=factor(group,levels=GROUP_ORDER,labels=unname(GROUP_LABELS[GROUP_ORDER]))]
  pdat[,isoform_display:=factor(isoform_display,levels=names(palette))]
  setorder(pdat,group,isoform_display)
  pdat[,`:=`(ymin=cumsum(usage_pct)-usage_pct,ymax=cumsum(usage_pct)),by=group]
  pdat[,ymid:=(ymin+ymax)/2]
  # Significance is per disease-vs-Control comparison, not pooled across groups.
  sig <- copy(calls[gene_name==gene & significant==TRUE])
  fwrite(sig,file.path(OUT_DIR,paste0(gene,'_significant_DTU_calls.tsv')),sep='\t')
  p <- ggplot(pdat,aes(x=group,y=usage_pct,fill=isoform_display))+
    geom_col(width=0.75,color='white',linewidth=0.2)+
    scale_fill_manual(values=palette,drop=FALSE)+
    # coord_cartesian zooms without dropping near-100% floating-point segments.
    scale_y_continuous(breaks=seq(0,100,20),expand=expansion(mult=c(0,0)))+
    coord_cartesian(ylim=c(0,100),clip='off')+
    labs(title=paste0(gene,' isoform usage'),
         x=NULL,y='Isoform usage (%)',fill='IsoMatch transcript')+
    theme_cwow(legend_position='right')+theme_rotate_x()
  save_fig(p,paste0(gene,'_stacked_isoform_usage'),w=3.8,h=2.6)
  fwrite(pdat,file.path(OUT_DIR,paste0(gene,'_stacked_plot_data.tsv')),sep='\t')
  fwrite(data.table(feature_id=names(palette),color=unname(palette)),
         file.path(OUT_DIR,paste0(gene,'_isoform_colors.tsv')),sep='\t')
}

# -------- Isoform structure plots: stream GTF rather than importing a huge GTF --------
# Extract exon coordinates for only the target transcripts. This avoids loading
# the ~million-transcript merged GTF into memory.
if (!file.exists(ISOMATCH_GTF)) stop('Missing IsoMatch GTF: ',ISOMATCH_GTF)
target_ids <- unique(wide$feature_id)
log_msg('Streaming IsoMatch GTF for ',length(target_ids),' target transcripts...')
con <- if(grepl('\\.gz$',ISOMATCH_GTF)) gzfile(ISOMATCH_GTF,'rt') else file(ISOMATCH_GTF,'rt')
# gzfile(..., 'rt') is already open: do not call open(con) again.
exon_chunks <- list(); nchunk <- 0L; nmatch <- 0L
repeat {
  lines <- readLines(con,n=50000L,warn=FALSE)
  if (!length(lines)) break
  lines <- lines[!startsWith(lines,'#')]
  lines <- lines[grepl('\texon\t',lines,fixed=TRUE)]
  if (!length(lines)) next
  # Identify transcript_id in GTF attributes before parsing the matching rows.
  tx <- sub('.*transcript_id[[:space:]]+"([^"]+)".*','\\1',lines,perl=TRUE)
  keep <- tx %in% target_ids
  if (!any(keep)) next
  fields <- strsplit(lines[keep],'\t',fixed=TRUE)
  fields <- fields[lengths(fields)>=9L]
  if (!length(fields)) next
  nchunk <- nchunk+1L
  exon_chunks[[nchunk]] <- rbindlist(lapply(fields,function(x) {
    txid <- sub('.*transcript_id[[:space:]]+"([^"]+)".*','\\1',x[9],perl=TRUE)
    data.table(feature_id=txid,seqname=x[1],start=as.numeric(x[4]),
               end=as.numeric(x[5]),strand=x[7])
  }))
  nmatch <- nmatch+length(fields)
}
close(con)
if (!length(exon_chunks)) stop('No matching exon records in GTF. Check IsoMatch GTF and feature IDs.')
exons <- unique(rbindlist(exon_chunks))
exons <- exons[is.finite(start)&is.finite(end)&start<=end]
exons <- merge(exons,unique(wide[,.(feature_id,gene_name)]),by='feature_id',all.x=TRUE,sort=FALSE)
fwrite(exons,file.path(OUT_DIR,'target_genes_IsoMatch_exon_coordinates.tsv.gz'),sep='\t')
log_msg('Found ',nrow(exons),' distinct exons for ',uniqueN(exons$feature_id),' transcripts')

for (gene in GENES) {
  ex <- copy(exons[gene_name==gene])
  if (!nrow(ex)) {warning('No exon structures found for ',gene);next}
  if (uniqueN(ex$seqname)>1 || uniqueN(ex$strand)>1)
    warning(gene,' contains transcript models on multiple sequences/strands; inspect structure plot')
  usage_rank <- means[gene_name==gene,.(avg=mean(mean_usage)),by=feature_id][order(-avg,feature_id)]
  # Show all models by default in structure plot; same palette for those in usage plot.
  ids <- intersect(usage_rank$feature_id,unique(ex$feature_id))
  ex <- ex[feature_id %in% ids]
  ex[,feature_id:=factor(feature_id,levels=rev(ids))]
  ex[,y_position:=as.numeric(feature_id)]
  strand_label <- paste(unique(ex$strand),collapse=',')
  colorfile <- file.path(OUT_DIR,paste0(gene,'_isoform_colors.tsv'))
  pal_dt <- fread(colorfile)
  pal <- setNames(pal_dt$color,pal_dt$feature_id)
  missing_ids <- setdiff(ids,names(pal))
  if (length(missing_ids)) pal <- c(pal,setNames(rep('#BDBDBD',length(missing_ids)),missing_ids))
  # Use numeric y coordinates throughout; labels are applied only at the axis.
  # Each transcript gets a thin backbone spanning its outermost exon.
  backbones <- ex[,.(xmin=min(start),xmax=max(end),y_position=first(y_position)),by=feature_id]
  p <- ggplot() +
    geom_segment(data=backbones,aes(x=xmin,xend=xmax,y=y_position,yend=y_position),
                 linewidth=0.3,color='grey45')+
    geom_rect(data=ex,aes(xmin=start,xmax=end,
                          ymin=y_position-0.30,
                          ymax=y_position+0.30,
                          fill=feature_id),color=NA)+
    scale_fill_manual(values=pal,guide='none')+
    scale_y_continuous(breaks=seq_along(levels(ex$feature_id)),labels=levels(ex$feature_id),
                       expand=expansion(add=0.65))+
    scale_x_continuous(labels=scales::comma)+
    labs(title=paste0(gene,' isoform structures (',strand_label,' strand)'),
         x='Genomic coordinate (GRCh38)',y=NULL)+
    theme_cwow()+
    theme(axis.text.y=element_text(size=BASE_SIZE-1,color='black'),
          panel.grid.major.y=element_blank())
  save_fig(p,paste0(gene,'_isoform_structures'),w=5,h=0.14*length(ids)+0.9)
}
log_msg('DONE. Outputs: ',OUT_DIR)
