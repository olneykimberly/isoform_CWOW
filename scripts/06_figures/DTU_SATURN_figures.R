# 06: satuRn DTU heatmaps, volcano plots and UpSet plots.
# Run interactively in Posit Workbench AFTER 05_annotation/05c_DTU_satuRn_GENCODE_annotation.R.
# No model fitting. DTU effect sizes are log-odds ratios (NOT DTE log2FC).
# Input/output: DTU_DIR (results/DTU_satuRn_pairwise_prop01_gene5_samples10_with_sr_n276)
# GENCODE_annotated/ -> DTU_Figures_GENCODE/. Paths/style: cwow_plot_functions.R.
source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
ANNOTATED <- file.path(DTU_DIR,'GENCODE_annotated')
OUT <- file.path(DTU_DIR,'DTU_Figures_GENCODE')
FDR <- 0.05
TOP_LABELS <- 12L
VOLCANO_X_LIMIT <- 10  # fixed volcano display range: -10 to +10
PLOT_ALL_CONTRASTS <- TRUE
for (p in c('data.table','ggplot2','ComplexHeatmap','circlize','grid','ggrepel'))
  if (!requireNamespace(p,quietly=TRUE)) stop('Install missing R package: ',p)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
for (sub in c('heatmaps','volcano','upset','tables')) dir.create(file.path(OUT,sub),showWarnings=FALSE)
logfile <- file.path(OUT,'plotting.log')
logmsg <- function(...) {s<-paste(...,collapse='');message(s);cat(s,'\n',file=logfile,append=TRUE)}
# TDP-43 only when 04b fitted it
COMPS <- c(names(DISEASE_COMPARISONS),
           if (dir.exists(file.path(ANNOTATED,TDP43_COMPARISON))) TDP43_COMPARISON)
CONTROL <- DISEASE_VS_CONTROL
# Disease group of each vs-Control comparison, e.g. 'AD(AT)'
NAMES <- setNames(unname(group_labels[vapply(DISEASE_COMPARISONS[CONTROL],`[`,'',1)]),CONTROL)
COLORS <- group_label_colors
# Same PDF device (and font) as save_plot()
pdf_device <- if (capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf
load_result <- function(nm) {
  f <- file.path(ANNOTATED,nm,'DTU_transcript_results_GENCODE.tsv.gz')
  if (!file.exists(f)) stop('Missing annotated result: ',f,'; run 05c_DTU_satuRn_GENCODE_annotation.R first')
  z <- fread(f)
  req <- c('feature_id','gene_id','gene_name','padj_BH','pval')
  if (!all(req %in% names(z))) stop('Missing required columns: ',paste(setdiff(req,names(z)),collapse=', '))
  # satuRn output has estimate, logOR, or logFC depending on version; inspect available columns.
  effect <- intersect(c('estimates','estimate','logOR','log_odds_ratio','logFC','coef','beta'),names(z))[1]
  if (is.na(effect)) {
    logmsg('Columns available in ',nm,': ',paste(names(z),collapse=', '))
    stop('Cannot identify satuRn effect column in ',nm,'. Inspect log and set effect-column candidate.')
  }
  z[,`:=`(effect=as.numeric(get(effect)),pvalue=as.numeric(pval),
          fdr=as.numeric(padj_BH),comparison=nm)]
  z[,sig:=!is.na(fdr)&fdr<FDR]
  z[,direction:=fifelse(sig&effect>0,'Increased usage',
                       fifelse(sig&effect<0,'Decreased usage','Not significant'))]
  z[,label:=paste0(gene_name,'\n',feature_id)]
  z
}
res <- setNames(lapply(if(PLOT_ALL_CONTRASTS) COMPS else CONTROL,load_result),
                if(PLOT_ALL_CONTRASTS) COMPS else CONTROL)
# Check results_complete when available. Plotting still works but reports limitations.
summary_file <- file.path(DTU_DIR,'DTU_all_comparisons_summary.tsv')
if (file.exists(summary_file)) {
  sm <- fread(summary_file)
  if ('results_complete' %in% names(sm) && any(toupper(as.character(sm$results_complete))=='FALSE'))
    logmsg('WARNING: some comparisons have results_complete=FALSE. Unavailable tests are NOT nonsignificant.')
}
# ------------------ Heatmaps: transcript counts ---------------------------
count_dir <- function(z) c(up=sum(z$direction=='Increased usage'),
                           down=sum(z$direction=='Decreased usage'))
mat <- sapply(res[CONTROL],count_dir)
colnames(mat) <- unname(NAMES[CONTROL]);rownames(mat) <- c('Increased usage','Decreased usage')
fwrite(data.table(direction=rownames(mat),as.data.table(mat)),
       file.path(OUT,'tables','DTU_disease_vs_control_direction_counts.tsv'),sep='\t')
# Additional heatmap: ALL comparisons, not only control comparisons.
mat_all <- sapply(res,count_dir)
colnames(mat_all) <- comparison_label(names(res))
fwrite(data.table(direction=rownames(mat_all),as.data.table(mat_all)),
       file.path(OUT,'tables','DTU_all_comparisons_direction_counts.tsv'),sep='\t')
plot_heat <- function(mat,prefix,title) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- 'numeric'
  mx <- max(mat,na.rm=TRUE)
  if (!is.finite(mx)||mx<1) mx <- 1
  ht <- ComplexHeatmap::Heatmap(mat,name='DTU transcripts',
    col=circlize::colorRamp2(c(0,mx),c('#FFFFFF',down_color)),
    cluster_rows=FALSE,cluster_columns=FALSE,
    show_row_dend=FALSE,show_column_dend=FALSE,
    column_names_rot=45,column_names_gp=grid::gpar(fontsize=font_size),
    row_names_gp=grid::gpar(fontsize=font_size),
    cell_fun=function(j,i,x,y,width,height,fill) {
      grid::grid.text(as.character(mat[i,j]),x,y,gp=grid::gpar(fontsize=font_size-1))
    },
    heatmap_legend_param=list(title_gp=grid::gpar(fontsize=font_size),
                              labels_gp=grid::gpar(fontsize=font_size-1)),
    column_title=title,column_title_gp=grid::gpar(fontsize=font_size))
  # Small vector PDF, same size conventions as save_plot()
  pdf_device(paste0(prefix,'.pdf'),width=0.45*ncol(mat)+2,height=2.4)
  ComplexHeatmap::draw(ht); grDevices::dev.off()
}
plot_heat(mat,file.path(OUT,'heatmaps','DTU_Disease_vs_Control_Heatmap'),
          'DTU vs Control')
plot_heat(mat_all,file.path(OUT,'heatmaps','DTU_All_Comparisons_Heatmap'),
          'DTU by comparison')
# ------------------ Volcano plots ----------------------------------------
plot_volcano <- function(z,nm) {
  d <- copy(z)
  d[,neglog10p:=-log10(pmax(pvalue,.Machine$double.xmin))]
  d[!is.finite(neglog10p),neglog10p:=NA_real_]
  # Fixed plotting range; retain uncapped estimates in output tables.
  cap <- VOLCANO_X_LIMIT
  d[,effect_display:=pmax(-cap,pmin(cap,effect))]
  n_capped <- sum(is.finite(d$effect) & abs(d$effect)>cap)
  top <- d[sig==TRUE & is.finite(neglog10p) & is.finite(effect_display)][order(fdr,-abs(effect))]
  top <- head(top,TOP_LABELS)
  nup <- sum(d$direction=='Increased usage');ndown<-sum(d$direction=='Decreased usage')
  p <- ggplot(d[is.finite(effect_display)&is.finite(neglog10p)],
              aes(effect_display,neglog10p,color=direction))+
    geom_point(alpha=.48,size=point_size*0.6,stroke=0)+
    scale_color_manual(values=c('Increased usage'=up_color,'Decreased usage'=down_color,
                                'Not significant'=ns_color),drop=FALSE)+
    guides(color=guide_legend(override.aes=list(size=1.5,alpha=1)))+
    ggrepel::geom_text_repel(data=top,aes(label=label),size=(font_size-2)/.pt,
                             max.overlaps=Inf,box.padding=.2,point.padding=.1,segment.size=.2,
                             min.segment.length=0,show.legend=FALSE,lineheight=.85,
                             ylim=c(NA,max(d$neglog10p,na.rm=TRUE)))+
    annotate('text',x=-Inf,y=Inf,hjust=-0.1,vjust=1.5,size=(font_size-1)/.pt,
             color=down_color,label=paste0('Decreased: ',ndown))+
    annotate('text',x=Inf,y=Inf,hjust=1.1,vjust=1.5,size=(font_size-1)/.pt,
             color=up_color,label=paste0('Increased: ',nup))+
    # BH FDR < FDR; effects beyond +/-cap are drawn at the boundary (n_capped in log)
    labs(title=comparison_label(nm),
         x='satuRn effect (log-odds ratio)',
         y=expression(-log[10](italic(p))),color=NULL)+
    scale_x_continuous(limits=c(-cap,cap),breaks=seq(-cap,cap,by=5),expand=expansion(mult=.02))+
    scale_y_continuous(expand=expansion(mult=c(0.02,0.14)))+
    theme_cwow()
  logmsg('  ',nm,': ',n_capped,' effects beyond +/-',cap,' drawn at boundary')
  base <- file.path(OUT,'volcano',paste0('DTU_volcano_',nm))
  save_plot(p,basename(base),width=3.2,height=3,out_dir=dirname(base))
  fwrite(d[,.(gene_id,gene_name,feature_id,effect,effect_display,pvalue,fdr,direction)],paste0(base,'_data.tsv.gz'),sep='\t')
}
for (nm in names(res)) {logmsg('Volcano: ',nm);plot_volcano(res[[nm]],nm)}
# ------------------ UpSet: significant transcript sets --------------------
# Uses ComplexHeatmap instead of UpSetR to avoid blank device output and deprecation warnings.
# IMPORTANT: transcript-level overlap and gene-level overlap are separate plots.
sets_tx <- lapply(res[CONTROL],function(z) unique(z[sig==TRUE & !is.na(sig),feature_id]))
names(sets_tx) <- unname(NAMES[CONTROL])
sets_gene <- lapply(res[CONTROL],function(z) unique(z[sig==TRUE & !is.na(sig),gene_id]))
names(sets_gene) <- unname(NAMES[CONTROL])
make_upset <- function(sets,basename,title) {
  # ComplexHeatmap draws reliably to both PDF and PNG, without UpSetR warnings.
  sets <- lapply(sets, function(x) unique(as.character(x[!is.na(x) & nzchar(as.character(x))])))
  all_ids <- unique(unlist(sets,use.names=FALSE))
  counts <- data.table(comparison=names(sets), n_significant=vapply(sets,length,integer(1)))
  fwrite(counts,paste0(basename,'_set_sizes.tsv'),sep='\t')
  logmsg('UpSet ',basename,': ',paste(paste0(counts$comparison,'=',counts$n_significant),collapse='; '))
  members <- rbindlist(lapply(names(sets),function(nm)
    data.table(comparison=nm,feature=sets[[nm]])),fill=TRUE)
  fwrite(members,paste0(basename,'_members.tsv.gz'),sep='\t')
  if (!length(all_ids)) {
    logmsg('No BH-significant features: ',basename)
    p <- ggplot() + annotate('text',x=0,y=0,
      label='No BH-significant DTU features vs Control',size=font_size/.pt) +
      xlim(-1,1) + ylim(-1,1) + theme_void() + ggtitle(title)
    save_plot(p,base::basename(basename),width=3.2,height=1.5,out_dir=dirname(basename))
    return(invisible(NULL))
  }
  cm <- ComplexHeatmap::make_comb_mat(sets, mode='distinct')
  ht <- ComplexHeatmap::UpSet(cm, set_order=seq_along(sets),
                              comb_order=order(ComplexHeatmap::comb_size(cm),decreasing=TRUE),
                              pt_size=grid::unit(1.6,'mm'),lwd=1,
                              row_names_gp=grid::gpar(fontsize=font_size),
                              top_annotation=ComplexHeatmap::upset_top_annotation(cm,
                                annotation_name_gp=grid::gpar(fontsize=font_size),
                                axis_param=list(gp=grid::gpar(fontsize=font_size-1)),
                                height=grid::unit(2.2,'cm')),
                              right_annotation=ComplexHeatmap::upset_right_annotation(cm,
                                annotation_name_gp=grid::gpar(fontsize=font_size),
                                axis_param=list(gp=grid::gpar(fontsize=font_size-1)),
                                width=grid::unit(1.5,'cm')),
                              column_title=title,column_title_gp=grid::gpar(fontsize=font_size))
  pdf_device(paste0(basename,'.pdf'),width=4,height=2.6)
  on.exit(grDevices::dev.off(),add=TRUE)
  ComplexHeatmap::draw(ht)
}
make_upset(sets_tx,file.path(OUT,'upset','DTU_UpSet_Disease_vs_Control_Transcripts'),
           'Shared DTU transcripts vs Control')
make_upset(sets_gene,file.path(OUT,'upset','DTU_UpSet_Disease_vs_Control_Genes'),
           'Genes with DTU transcripts vs Control')
# Summarize intersections, including features unique to a single comparison.
for (type in c('transcript','gene')) {
  sets <- if(type=='transcript') sets_tx else sets_gene
  all_ids <- unique(unlist(sets,use.names=FALSE))
  if (length(all_ids)) {
    membership <- data.table(feature=all_ids)
    for(nm in names(sets)) membership[,(nm):=feature %in% sets[[nm]]]
    fwrite(membership,file.path(OUT,'tables',paste0('DTU_UpSet_',type,'_membership.tsv.gz')),sep='\t')
  }
}
logmsg('DONE. All figures and tables: ',OUT)
