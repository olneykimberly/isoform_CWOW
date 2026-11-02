# 06: Publication-style satuRn DTU heatmaps, volcano plots and UpSet plots.
# Run interactively in Posit Workbench AFTER 05_DTU_satuRn_Add_GENCODE_Gene_Names.R.
# No model fitting. DTU effect sizes are log-odds ratios (NOT DTE log2FC).
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
DTU_DIR <- file.path(ROOT,'results/DTU_satuRn_pairwise_prop01_gene5_samples10')
ANNOTATED <- file.path(DTU_DIR,'GENCODE_annotated')
OUT <- file.path(DTU_DIR,'DTU_Figures_GENCODE')
FDR <- 0.05
TOP_LABELS <- 12L
VOLCANO_X_LIMIT <- 10  # fixed volcano display range: -10 to +10
PLOT_ALL_CONTRASTS <- TRUE
for (p in c('data.table','ggplot2','ComplexHeatmap','circlize','grid','ggrepel'))
  if (!requireNamespace(p,quietly=TRUE)) stop('Install missing R package: ',p)
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
for (sub in c('heatmaps','volcano','upset','tables')) dir.create(file.path(OUT,sub),showWarnings=FALSE)
logfile <- file.path(OUT,'plotting.log')
logmsg <- function(...) {s<-paste(...,collapse='');message(s);cat(s,'\n',file=logfile,append=TRUE)}
COMPS <- c('AD_vs_CONTROL','LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL',
           'LBD_S_vs_AD','LBD_AS_vs_AD','LBD_ATS_vs_AD',
           'LBD_AS_vs_LBD_S','LBD_ATS_vs_LBD_S','LBD_ATS_vs_LBD_AS','TDP43_positive_vs_negative')
CONTROL <- COMPS[1:4]
NAMES <- c(AD_vs_CONTROL='AD(AT)',LBD_S_vs_CONTROL='LBD(S)',
           LBD_AS_vs_CONTROL='LBD(AS)',LBD_ATS_vs_CONTROL='LBD(ATS)')
COLORS <- c('AD(AT)'='#E41A1C','LBD(S)'='#6A3D9A','LBD(AS)'='#9E9AC8','LBD(ATS)'='#636363')
load_result <- function(nm) {
  f <- file.path(ANNOTATED,nm,'DTU_transcript_results_GENCODE.tsv.gz')
  if (!file.exists(f)) stop('Missing annotated result: ',f,'; run script 05 first')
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
colnames(mat_all) <- names(res)
fwrite(data.table(direction=rownames(mat_all),as.data.table(mat_all)),
       file.path(OUT,'tables','DTU_all_comparisons_direction_counts.tsv'),sep='\t')
plot_heat <- function(mat,prefix,title) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- 'numeric'
  mx <- max(mat,na.rm=TRUE)
  if (!is.finite(mx)||mx<1) mx <- 1
  ht <- ComplexHeatmap::Heatmap(mat,name='DTU transcripts',
    col=circlize::colorRamp2(c(0,mx),c('#FFFFFF','#365F93')),
    cluster_rows=FALSE,cluster_columns=FALSE,
    show_row_dend=FALSE,show_column_dend=FALSE,
    column_names_rot=45,column_names_gp=grid::gpar(fontsize=12),
    row_names_gp=grid::gpar(fontsize=12),
    cell_fun=function(j,i,x,y,width,height,fill) {
      grid::grid.text(as.character(mat[i,j]),x,y,gp=grid::gpar(fontsize=13))
    },
    column_title=title,column_title_gp=grid::gpar(fontsize=15,fontface='bold'))
  grDevices::pdf(paste0(prefix,'.pdf'),width=max(9,ncol(mat)*1.4),height=4.6)
  ComplexHeatmap::draw(ht); grDevices::dev.off()
  grDevices::png(paste0(prefix,'.png'),width=max(9,ncol(mat)*1.4),height=4.6,units='in',res=300)
  ComplexHeatmap::draw(ht); grDevices::dev.off()
}
plot_heat(mat,file.path(OUT,'heatmaps','DTU_Disease_vs_Control_Heatmap'),
          'Differential transcript usage versus Control')
plot_heat(mat_all,file.path(OUT,'heatmaps','DTU_All_Comparisons_Heatmap'),
          'Differential transcript usage across comparisons')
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
    geom_point(alpha=.48,size=.75)+
    scale_color_manual(values=c('Increased usage'='#C33C39','Decreased usage'='#3478B9',
                                'Not significant'='grey75'),drop=FALSE)+
    ggrepel::geom_text_repel(data=top,aes(label=label),size=3.0,
                             max.overlaps=Inf,box.padding=.4,point.padding=.2,
                             min.segment.length=0,show.legend=FALSE)+
    labs(title=gsub('_',' ',nm),
         subtitle=sprintf('BH FDR < %.2f: %s increased; %s decreased | %s effects beyond ±%s displayed at boundary',FDR,nup,ndown,n_capped,cap),
         x='satuRn effect estimate (log-odds ratio; display range -10 to +10)',
         y=expression(-log[10](italic(p)*'-value')),color=NULL)+
    scale_x_continuous(limits=c(-cap,cap),breaks=seq(-cap,cap,by=2),expand=expansion(mult=.02))+
    theme_classic(base_size=14)+theme(plot.title=element_text(face='bold'),
      legend.position='bottom',axis.title=element_text(face='plain'))
  base <- file.path(OUT,'volcano',paste0('DTU_volcano_',nm))
  ggsave(paste0(base,'.pdf'),p,width=10,height=7.5)
  ggsave(paste0(base,'.png'),p,width=10,height=7.5,dpi=300)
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
      label='No BH-significant DTU features in the four disease-versus-Control comparisons',size=4) +
      xlim(-1,1) + ylim(-1,1) + theme_void() + ggtitle(title)
    ggsave(paste0(basename,'.pdf'),p,width=12,height=7)
    ggsave(paste0(basename,'.png'),p,width=12,height=7,dpi=300)
    return(invisible(NULL))
  }
  cm <- ComplexHeatmap::make_comb_mat(sets, mode='distinct')
  ht <- ComplexHeatmap::UpSet(cm, set_order=seq_along(sets),
                              comb_order=order(ComplexHeatmap::comb_size(cm),decreasing=TRUE))
  draw_one <- function(device,path) {
    if (device=='pdf') grDevices::pdf(path,width=12,height=7)
    else grDevices::png(path,width=12,height=7,units='in',res=300)
    on.exit(grDevices::dev.off(),add=TRUE)
    ComplexHeatmap::draw(ht)
    grid::grid.text(title,x=grid::unit(.5,'npc'),y=grid::unit(.98,'npc'),
                    gp=grid::gpar(fontsize=14,fontface='bold'))
  }
  draw_one('pdf',paste0(basename,'.pdf'))
  draw_one('png',paste0(basename,'.png'))
}
make_upset(sets_tx,file.path(OUT,'upset','DTU_UpSet_Disease_vs_Control_Transcripts'),
           'Shared DTU transcripts across disease-versus-Control comparisons')
make_upset(sets_gene,file.path(OUT,'upset','DTU_UpSet_Disease_vs_Control_Genes'),
           'Genes with significant DTU transcripts across disease-versus-Control comparisons')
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
