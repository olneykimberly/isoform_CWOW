# CWOW satuRn DTU: disease-vs-control count heatmap and Up/Down UpSet plots
# Same layout as 06e (DTE). Run interactively in Posit Workbench after 05c.
# No satuRn refitting or GTF import.
# Transcript usage effect (satuRn estimates) determines direction; BH FDR determines significance.
# Input/output: DTU_DIR/GENCODE_annotated -> DTU_DIR/DTU_Figures_GENCODE/DTU_heatmap_UpSet/.
# Paths/style: cwow_plot_functions.R.

source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
suppressPackageStartupMessages({
  library(grid)
  library(gridExtra)
})

# -------------------------- EDITABLE SETTINGS -------------------------------
INPUT_DIR <- file.path(DTU_DIR, 'GENCODE_annotated')   # from 05c
OUT_DIR <- file.path(DTU_DIR, 'DTU_Figures_GENCODE', 'DTU_heatmap_UpSet')
FDR <- 0.05
WIDTH_IN <- 3.4
HEIGHT_IN <- 2.6
BASE_SIZE <- font_size
UP_COLOR <- up_color
DOWN_COLOR <- down_color
MAX_INTERSECTIONS <- 12L
# ---------------------------------------------------------------------------
comparisons <- DISEASE_VS_CONTROL
# Disease group of each comparison, e.g. AD_vs_CONTROL -> 'AD(AT)'
labels <- setNames(unname(group_labels[vapply(DISEASE_COMPARISONS[comparisons],`[`,'',1)]),comparisons)
if (!dir.exists(INPUT_DIR)) stop('Missing ',INPUT_DIR,'; run 05_annotation/05c_DTU_satuRn_GENCODE_annotation.R first')
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
log_file <- file.path(OUT_DIR,'DTU_heatmap_UpSet_log.txt')
log_msg <- function(...) {
  msg <- paste0(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),' | ',paste0(...,collapse=''))
  message(msg)
  cat(msg,'\n',file=log_file,append=TRUE)
}
save_figure <- function(plot, stem, width=WIDTH_IN, height=HEIGHT_IN)
  save_plot(plot, stem, width=width, height=height, out_dir=OUT_DIR)
sets <- list(Up=setNames(vector('list',length(comparisons)),comparisons),
             Down=setNames(vector('list',length(comparisons)),comparisons))
count_rows <- list()
annotation_rows <- list()
for (cmp in comparisons) {
  f <- file.path(INPUT_DIR,cmp,'DTU_transcript_results_GENCODE.tsv.gz')
  if (!file.exists(f)) stop('Missing annotated satuRn output: ',f)
  cols <- names(fread(f,nrows=0))
  required <- c('feature_id','gene_id','gene_name','padj_BH','pval')
  if (!all(required %in% cols)) stop('Missing columns in ',cmp,': ',paste(setdiff(required,cols),collapse=', '))
  effect_col <- intersect(c('estimates','estimate','logOR','log_odds_ratio','logFC','coef','beta'),cols)[1]
  if (is.na(effect_col)) stop('Cannot identify satuRn effect column in ',cmp)
  extra <- intersect(c('gencode_gene_id','mapping_method'),cols)
  d <- fread(f,select=unique(c(required,effect_col,extra)))
  if (anyDuplicated(d$feature_id)) stop('Duplicate feature IDs in ',cmp)
  d[, effect:=suppressWarnings(as.numeric(get(effect_col)))]
  d[, direction:=fifelse(is.finite(padj_BH)&padj_BH<FDR & is.finite(effect)&effect>0,'Up',
                        fifelse(is.finite(padj_BH)&padj_BH<FDR & is.finite(effect)&effect<0,'Down','NS'))]
  annotation_rows[[cmp]] <- d[,.(transcript_id=as.character(feature_id),
                                  gene_id=as.character(gene_id),
                                  gene_name=as.character(gene_name),
                                  gencode_gene_id=if ('gencode_gene_id' %in% names(d)) as.character(gencode_gene_id) else NA_character_)]
  for (dir in c('Up','Down')) {
    ids <- unique(d[direction==dir,as.character(feature_id)])
    ids <- ids[!is.na(ids)&nzchar(ids)]
    sets[[dir]][[cmp]] <- ids
    count_rows[[paste(cmp,dir)]] <- data.table(comparison=cmp,
                        disease=unname(labels[cmp]),direction=dir,n_DTU=length(ids))
  }
  log_msg(cmp,' | tested=',sum(is.finite(d$pval)),
          ' unavailable=',sum(!is.finite(d$pval)),
          ' Up=',length(sets$Up[[cmp]]),' Down=',length(sets$Down[[cmp]]))
}
ann <- rbindlist(annotation_rows,use.names=TRUE)
# Check cross-comparison annotation consistency rather than arbitrarily selecting a symbol.
conflict <- ann[,.(n_gene=uniqueN(na.omit(gene_id)),
                   n_symbol=uniqueN(na.omit(gene_name))),by=transcript_id]
if (any(conflict$n_gene>1L|conflict$n_symbol>1L))
  stop('Inconsistent transcript annotation across comparisons; inspect input GENCODE tables')
ann <- unique(ann,by='transcript_id')
annotate_membership <- function(dt) merge(dt,ann,by='transcript_id',all.x=TRUE,sort=FALSE)
summary_file <- file.path(DTU_DIR,'DTU_all_comparisons_summary.tsv')
if (file.exists(summary_file)) {
  sm <- fread(summary_file)
  if ('results_complete' %in% names(sm) &&
      any(toupper(as.character(sm$results_complete))=='FALSE',na.rm=TRUE))
    log_msg('WARNING: some satuRn comparisons have unavailable tests; counts represent significant tested transcripts only')
}
counts <- rbindlist(count_rows)
fwrite(counts,file.path(OUT_DIR,'disease_vs_control_up_down_counts.tsv'),sep='\t')

# --------------------- FIGURE 1: DTU COUNT HEATMAP ---------------------------
counts[, disease:=factor(disease,levels=unname(labels))]
counts[, direction:=factor(direction,levels=c('Down','Up'))]
# Exactly two label colors: black for <=1500, white for >1500.
# IMPORTANT: do not inherit alpha=n_DTU for text, or text appears gray.
counts[, label_color := ifelse(n_DTU > 1500, 'white', 'black')]
heat <- ggplot(counts, aes(x=direction,y=disease,fill=direction,alpha=n_DTU)) +
  geom_tile(color='white',linewidth=0.6) +
  geom_text(data=counts,
            mapping=aes(x=direction,y=disease,label=scales::comma(n_DTU),
                        color=label_color),
            inherit.aes=FALSE,
            size=BASE_SIZE/ggplot2::.pt,show.legend=FALSE) +
  scale_fill_manual(values=c('Down'=DOWN_COLOR,'Up'=UP_COLOR),name='Direction',
                    breaks=c('Down','Up')) +
  scale_alpha_continuous(range=c(0.35,1),name='DTU count',
                         breaks=scales::pretty_breaks(n=4),
                         labels=scales::comma) +
  scale_color_identity(guide='none') +
  scale_y_discrete(limits=rev(unname(labels)),expand=c(0,0)) +
  scale_x_discrete(expand=c(0,0)) +
  # Disease versus Control, satuRn BH FDR < 0.05
  labs(x=NULL,y=NULL,title='DTU vs Control') +
  theme_cwow() +
  theme(panel.grid=element_blank(),
        axis.text=element_text(color='black'),
        legend.position='none')
save_figure(heat,'01_disease_vs_control_DTU_up_down_heatmap',width=2.2,height=1.9)

# ---------------------- FIGURES 2-4: UpSet plots -----------------------------
# Directional membership: 0 = not significant; + = significant Up;
# - = significant Down.  An intersection is EXACT across all four diseases.
# The combined UpSet includes ONLY transcripts Up in >=1 disease and Down
# in >=1 other disease; thus every intersection shown is direction-discordant.

all_ids <- sort(unique(unlist(sets,recursive=TRUE,use.names=FALSE)))
state <- data.table(transcript_id=all_ids)
for (cmp in comparisons) {
  state[,(cmp):=fifelse(transcript_id %in% sets$Up[[cmp]],1L,
                       fifelse(transcript_id %in% sets$Down[[cmp]],-1L,0L))]
}
fwrite(annotate_membership(state),file.path(OUT_DIR,'all_significant_transcript_direction_states.tsv.gz'),sep='\t')

# Use the SAME panel widths for the bar chart and membership matrix. This
# prevents the first intersection from being clipped or misaligned.
save_upset <- function(intersections, matrix_dt, stem, title, subtitle,
                       bar_color, directional=FALSE) {
  if (!nrow(intersections)) {
    log_msg('No intersections to plot for ',stem)
    empty_plot <- ggplot() + annotate('text',x=0,y=0,label='No significant DTU transcript intersections',size=BASE_SIZE/.pt) + theme_void() + labs(title=title)
    save_figure(empty_plot,stem,height=1.5)
    return(invisible(NULL))
  }
  n_all <- nrow(intersections)
  plot_dt <- copy(intersections[seq_len(min(n_all,MAX_INTERSECTIONS))])
  plot_dt[,x:=seq_len(.N)]
  n <- nrow(plot_dt)
  mat <- matrix_dt[pattern %in% plot_dt$pattern]
  mat <- merge(mat,plot_dt[,.(pattern,x)],by='pattern',sort=FALSE)
  mat[,y:=match(disease,rev(unname(labels)))]
  setorder(mat,x,y)
  connectors <- mat[present==TRUE,.(ymin=min(y),ymax=max(y)),by=x]

  # Explicit 0.5/ n+0.5 limits and extra margins avoid first-column clipping.
  xscale <- scale_x_continuous(limits=c(0.5,n+0.5),
                               breaks=NULL,expand=c(0,0))
  pbar <- ggplot(plot_dt,aes(x=x,y=n_DTU)) +
    geom_col(fill=bar_color,width=0.65) +
    geom_text(aes(label=scales::comma(n_DTU)),vjust=-0.25,
              size=(BASE_SIZE-1)/ggplot2::.pt) +
    xscale +
    # Lower expansion gives the zero tick room above the UpSet matrix;
    # without it the '0' gets cut by the panel boundary.
    scale_y_continuous(limits=c(0,NA),
                       expand=expansion(mult=c(0.10,0.24)),
                       breaks=function(lims) unique(c(0,pretty(c(0,lims[2]),n=4))),
                       labels=scales::comma) +
    labs(x=NULL,y='Shared DTUs',title=title) +
    theme_cwow() +
    theme(panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
          panel.border=element_blank(),axis.line.y=element_line(linewidth=0.25),
          axis.text.x=element_blank(),axis.ticks.x=element_blank(),
          plot.margin=margin(3,4,1,4))
  pmatrix <- ggplot(mat,aes(x=x,y=y)) +
    geom_segment(data=connectors,
                 aes(x=x,xend=x,y=ymin,yend=ymax),inherit.aes=FALSE,
                 color='#555555',linewidth=0.4) +
    geom_point(aes(color=state_color),size=1.6) +
    scale_color_identity(guide='none') +
    xscale +
    scale_y_continuous(breaks=seq_along(labels),labels=rev(unname(labels)),
                       limits=c(0.5,length(labels)+0.5),expand=c(0,0)) +
    labs(x=NULL,y=NULL) +
    theme_cwow() +
    theme(panel.grid=element_blank(),panel.border=element_blank(),
          axis.text.x=element_blank(),axis.ticks=element_blank(),
          axis.text.y=element_text(color='black'),
          plot.margin=margin(0,4,3,4))

  # gtable::unit.pmax aligns the plotting panels, including the first bar,
  # despite different y-axis text/label widths.
  g1 <- ggplotGrob(pbar)
  g2 <- ggplotGrob(pmatrix)
  common_widths <- grid::unit.pmax(g1$widths,g2$widths)
  g1$widths <- common_widths
  g2$widths <- common_widths
  combined <- gridExtra::arrangeGrob(g1,g2,ncol=1,heights=c(3.0,2.1))
  save_figure(combined,stem)
  log_msg('Saved ',stem,' | shown ',n,' of ',n_all,' intersections')
}

make_direction_upset <- function(direction) {
  s <- sets[[direction]]
  universe <- sort(unique(unlist(s,use.names=FALSE)))
  membership <- data.table(transcript_id=universe)
  if (!length(universe)) {
    fwrite(data.table(pattern=character(),n_DTU=integer()),file.path(OUT_DIR,paste0('UpSet_',tolower(direction),'_exact_intersections.tsv')),sep='\t')
    fwrite(annotate_membership(membership),file.path(OUT_DIR,paste0('UpSet_',tolower(direction),'_transcript_membership.tsv.gz')),sep='\t')
    save_upset(data.table(),data.table(),paste0(if(direction=='Up') '02' else '03','_disease_vs_control_UpSet_',tolower(direction)),
               paste0(direction,'-usage DTU transcripts'),'Disease vs Control | exact transcript intersections',
               if(direction=='Up') UP_COLOR else DOWN_COLOR)
    return(invisible(NULL))
  }
  for (cmp in comparisons) membership[,(cmp):=as.integer(transcript_id %in% s[[cmp]])]
  membership[,pattern:=do.call(paste0,.SD),.SDcols=comparisons]
  intersections <- membership[,.(n_DTU=.N),by=pattern][n_DTU>0]
  setorder(intersections,-n_DTU,pattern)
  intersections[,intersection:=vapply(pattern,function(p) {
    paste(unname(labels)[strsplit(p,'',fixed=TRUE)[[1]]=='1'],collapse=' & ')
  },character(1))]
  fwrite(intersections,file.path(OUT_DIR,
         paste0('UpSet_',tolower(direction),'_exact_intersections.tsv')),sep='\t')
  fwrite(annotate_membership(membership),file.path(OUT_DIR,
         paste0('UpSet_',tolower(direction),'_transcript_membership.tsv.gz')),sep='\t')
  mat <- rbindlist(lapply(intersections$pattern,function(p) {
    bits <- as.integer(strsplit(p,'',fixed=TRUE)[[1]])
    data.table(pattern=p,disease=unname(labels),present=bits==1L,
               state_color=ifelse(bits==1L,
                                  if(direction=='Up') UP_COLOR else DOWN_COLOR,
                                  '#D9D9D9'))
  }))
  save_upset(intersections,mat,
             paste0(if(direction=='Up') '02' else '03',
                    '_disease_vs_control_UpSet_',tolower(direction)),
             paste0(if(direction=='Up') 'Increased' else 'Decreased',' usage DTU vs Control'),
             'Disease vs Control | exact transcript intersections',
             if(direction=='Up') UP_COLOR else DOWN_COLOR)
}

make_mixed_direction_upset <- function() {
  # 3-state pattern across four comparisons, e.g. '+-00'.
  x <- copy(state)
  x[,pattern:=do.call(paste0,lapply(.SD,function(z)
    fifelse(z==1L,'+',fifelse(z== -1L,'-','0')))),
    .SDcols=comparisons]
  x[,mixed:=rowSums(.SD==1L)>0L & rowSums(.SD== -1L)>0L,
    .SDcols=comparisons]
  mixed <- x[mixed==TRUE]
  fwrite(annotate_membership(mixed),file.path(OUT_DIR,
         'UpSet_opposite_direction_transcript_membership.tsv.gz'),sep='\t')
  if (!nrow(mixed)) {
    log_msg('No transcripts with opposite significant directions across diseases')
    empty_plot <- ggplot() + annotate('text',x=0,y=0,label='No transcripts with opposite significant usage directions',size=BASE_SIZE/.pt) + theme_void() + labs(title='Opposite-direction DTU')
    save_figure(empty_plot,'04_disease_vs_control_UpSet_opposite_directions',height=1.5)
    return(invisible(NULL))
  }
  intersections <- mixed[,.(n_DTU=.N),by=pattern]
  setorder(intersections,-n_DTU,pattern)
  intersections[,intersection:=vapply(pattern,function(p) {
    z <- strsplit(p,'',fixed=TRUE)[[1]]
    paste(paste0(unname(labels)[z!='0'],ifelse(z[z!='0']=='+',' Up',' Down')),
          collapse=' & ')
  },character(1))]
  fwrite(intersections,file.path(OUT_DIR,
         'UpSet_opposite_direction_exact_intersections.tsv'),sep='\t')
  mat <- rbindlist(lapply(intersections$pattern,function(p) {
    z <- strsplit(p,'',fixed=TRUE)[[1]]
    data.table(pattern=p,disease=unname(labels),present=z!='0',
               state_color=fifelse(z=='+',UP_COLOR,
                                   fifelse(z=='-',DOWN_COLOR,'#D9D9D9')))
  }))
  save_upset(intersections,mat,
             '04_disease_vs_control_UpSet_opposite_directions',
             'Opposite-direction DTU',
             'Red = Up; blue = Down; gray = not significant | exact intersections',
             '#666666',directional=TRUE)
  log_msg('Opposite-direction transcripts=',nrow(mixed),
          ' | distinct patterns=',nrow(intersections))
}

make_direction_upset('Up')
make_direction_upset('Down')
make_mixed_direction_upset()
log_msg('DONE | output=',OUT_DIR)
