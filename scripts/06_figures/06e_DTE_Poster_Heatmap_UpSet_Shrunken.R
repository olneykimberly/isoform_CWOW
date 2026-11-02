# 07 | CWOW DTE poster: disease-vs-control count heatmap and Up/Down UpSet plots
# Run interactively in Posit Workbench: source('/path/to/07_DTE_Poster_Heatmap_UpSet_Shrunken.R')
# No DESeq2 refitting. Uses 06f transcript-level ashr outputs.
# FDR from original DESeq2; direction from shrunken log2FC.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gridExtra)
})

# -------------------------- EDITABLE SETTINGS -------------------------------
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
INPUT_DIR <- file.path(ROOT, 'results/DTE_Oarfish_IsoMatchMerge/DTE_Figures',
                       '06f_ashr_shrunken_20261012_194009', 'tables')
OUT_DIR <- file.path(ROOT, 'results/DTE_Oarfish_IsoMatchMerge/DTE_Figures',
                     '07_poster_DTE_heatmap_UpSet_shrunken')
FDR <- 0.05
WIDTH_IN <- 8.5
HEIGHT_IN <- 5.5
BASE_SIZE <- 20
DPI <- 300
UP_COLOR <- '#E41A1C'
DOWN_COLOR <- '#377EB8'
ANNOTATION_DIR <- file.path(ROOT, 'results/DTE_Oarfish_IsoMatchMerge/DTE_with_gene_names')
# Optional alternative: full IsoMatch-to-GENCODE map from the structure-aware annotation script
GENCODE_MAP <- file.path(ROOT, 'results/isomatch_outputs/05_DTE_DTU/GENCODE_structure_aware/moderate/IsoMatch_to_GENCODE_structure_aware.tsv.gz')
MAX_INTERSECTIONS <- 12L  # readable with 20-point text at 8.5 x 5.5 in
# Intersections show EXACT membership among the four comparisons.
# The same transcript can appear in both Up and Down figures if direction
# differs between comparisons; directions are never pooled.
# ---------------------------------------------------------------------------

comparisons <- c('AD_vs_CONTROL','LBD_S_vs_CONTROL',
                 'LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL')
labels <- c('AD(AT)','LBD(S)','LBD(AS)','LBD(ATS)')
names(labels) <- comparisons

stopifnot(dir.exists(INPUT_DIR))
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
log_file <- file.path(OUT_DIR, '07_poster_log.txt')
log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), '%Y-%m-%d %H:%M:%S'), ' | ', paste0(...,collapse=''))
  cat(msg, '\n')
  cat(msg, '\n', file=log_file, append=TRUE)
}

save_figure <- function(plot, stem) {
  ggplot2::ggsave(file.path(OUT_DIR,paste0(stem,'.pdf')),
                  plot=plot, width=WIDTH_IN, height=HEIGHT_IN,
                  units='in', limitsize=FALSE, bg='white')
  ggplot2::ggsave(file.path(OUT_DIR,paste0(stem,'.png')),
                  plot=plot, width=WIDTH_IN, height=HEIGHT_IN,
                  units='in', dpi=DPI, limitsize=FALSE, bg='white')
}

sets <- list(Up=setNames(vector('list',length(comparisons)),comparisons),
             Down=setNames(vector('list',length(comparisons)),comparisons))
count_rows <- list()
for (cmp in comparisons) {
  f <- file.path(INPUT_DIR,paste0(cmp,'_DTE_ashr_shrunken.tsv.gz'))
  if (!file.exists(f)) stop('Missing 06f output: ',f,
                            '\nRerun 06f with WRITE_FULL_TABLES <- TRUE.')
  d <- fread(f, select=c('transcript_id','padj','log2FC_shrunken'))
  if (anyDuplicated(d$transcript_id)) stop('Duplicate transcript IDs: ',cmp)
  d[, direction := fifelse(is.finite(padj) & padj<FDR &
                            is.finite(log2FC_shrunken) & log2FC_shrunken>0,'Up',
                          fifelse(is.finite(padj) & padj<FDR &
                                    is.finite(log2FC_shrunken) & log2FC_shrunken<0,'Down','NS'))]
  for (dir in c('Up','Down')) {
    ids <- unique(d[direction==dir,transcript_id])
    sets[[dir]][[cmp]] <- ids
    count_rows[[paste(cmp,dir)]] <- data.table(comparison=cmp,
                                               disease=unname(labels[cmp]),
                                               direction=dir, n_DTE=length(ids))
  }
  log_msg(cmp,' | Up=',length(sets$Up[[cmp]]),' Down=',length(sets$Down[[cmp]]))
}
# ------------------ GENCODE ANNOTATION (NO GUESSED MAPPINGS) ------------------
# The IsoMatch gene grouping ID is NOT a GENCODE gene ID. Use the
# structure-aware GENCODE v38 mapping from the existing annotation pipeline.
annotation_candidates <- c(
  file.path(ANNOTATION_DIR, comparisons[1], 'DTE_results_structure_annotated.tsv.gz'),
  file.path(ANNOTATION_DIR, comparisons[1], 'DTE_results_structure_annotated.tsv'),
  GENCODE_MAP
)
annotation_file <- annotation_candidates[file.exists(annotation_candidates)][1]
if (is.na(annotation_file)) {
  stop('GENCODE annotation file not found. Check ANNOTATION_DIR or GENCODE_MAP.\n',
       'Expected DTE_results_structure_annotated.tsv.gz or IsoMatch_to_GENCODE_structure_aware.tsv.gz')
}
log_msg('GENCODE annotation source: ', annotation_file)
ann_columns <- names(fread(annotation_file, nrows=0))
required_ann <- c('transcript_id','gencode_gene_id','gene_name')
if (!all(required_ann %in% ann_columns)) {
  stop('Annotation is missing required columns: ',
       paste(setdiff(required_ann,ann_columns),collapse=', '))
}
extra_ann <- intersect(c('annotation_status','isomatch_gene_id'),ann_columns)
ann <- fread(annotation_file, select=c(required_ann,extra_ann))
ann <- unique(ann)
if (anyDuplicated(ann$transcript_id)) {
  stop('Conflicting/duplicate transcript-to-GENCODE mappings in ',annotation_file,
       '. Resolve these rather than assigning arbitrary gene symbols.')
}
setnames(ann, 'gene_name', 'gencode_gene_name')
# Retain transcript IDs even when there is no confident GENCODE assignment.
# These are NA, not automatically inferred from IsoMatch gene IDs.
annotate_membership <- function(dt) {
  merge(dt, ann, by='transcript_id', all.x=TRUE, sort=FALSE)
}
log_msg('GENCODE map: ',nrow(ann),' unique transcripts')

counts <- rbindlist(count_rows)
fwrite(counts,file.path(OUT_DIR,'disease_vs_control_up_down_counts.tsv'),sep='\t')

# --------------------- FIGURE 1: DTE COUNT HEATMAP ---------------------------
counts[, disease:=factor(disease,levels=unname(labels))]
counts[, direction:=factor(direction,levels=c('Down','Up'))]
# Exactly two label colors: black for <=1500, white for >1500.
# IMPORTANT: do not inherit alpha=n_DTE for text, or text appears gray.
counts[, label_color := ifelse(n_DTE > 1500, 'white', 'black')]
heat <- ggplot(counts, aes(x=direction,y=disease,fill=direction,alpha=n_DTE)) +
  geom_tile(color='white',linewidth=1.5) +
  geom_text(data=counts,
            mapping=aes(x=direction,y=disease,label=scales::comma(n_DTE),
                        color=label_color),
            inherit.aes=FALSE,
            size=BASE_SIZE/ggplot2::.pt,fontface='bold',show.legend=FALSE) +
  scale_fill_manual(values=c('Down'=DOWN_COLOR,'Up'=UP_COLOR),name='Direction',
                    breaks=c('Down','Up')) +
  scale_alpha_continuous(range=c(0.35,1),name='DTE count',
                         breaks=c(500,1000,1500,2000),
                         labels=scales::comma) +
  scale_color_identity(guide='none') +
  scale_y_discrete(limits=rev(unname(labels)),expand=c(0,0)) +
  scale_x_discrete(expand=c(0,0)) +
  labs(x=NULL,y=NULL,title='Differential transcript expression',
       subtitle='Disease versus Control | DESeq2 FDR < 0.05') +
  theme_minimal(base_size=BASE_SIZE) +
  theme(panel.grid=element_blank(),
        axis.text=element_text(size=BASE_SIZE,color='black'),
        plot.title=element_text(size=BASE_SIZE,face='bold'),
        plot.subtitle=element_text(size=BASE_SIZE*0.75),
        legend.position='none',
        plot.margin=margin(10,12,10,12))
save_figure(heat,'01_disease_vs_control_DTE_up_down_heatmap')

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
  pbar <- ggplot(plot_dt,aes(x=x,y=n_DTE)) +
    geom_col(fill=bar_color,width=0.65) +
    geom_text(aes(label=scales::comma(n_DTE)),vjust=-0.25,
              size=BASE_SIZE/ggplot2::.pt) +
    xscale +
    # Lower expansion gives the zero tick room above the UpSet matrix;
    # without it the '0' gets cut by the panel boundary.
    scale_y_continuous(limits=c(0,NA),
                       expand=expansion(mult=c(0.10,0.24)),
                       breaks=function(lims) unique(c(0,pretty(c(0,lims[2]),n=4))),
                       labels=scales::comma) +
    labs(x=NULL,y='Shared DTEs',title=title,subtitle=subtitle) +
    theme_minimal(base_size=BASE_SIZE) +
    theme(panel.grid.major.x=element_blank(),
          axis.text.x=element_blank(),axis.ticks.x=element_blank(),
          plot.title=element_text(face='bold',size=BASE_SIZE),
          plot.subtitle=element_text(size=BASE_SIZE*0.65),
          axis.title.y=element_text(size=BASE_SIZE*0.72),
          axis.text.y=element_text(size=BASE_SIZE*0.67),
          plot.margin=margin(12,20,10,20))
  pmatrix <- ggplot(mat,aes(x=x,y=y)) +
    geom_segment(data=connectors,
                 aes(x=x,xend=x,y=ymin,yend=ymax),inherit.aes=FALSE,
                 color='#555555',linewidth=1.0) +
    geom_point(aes(color=state_color),size=4.1) +
    scale_color_identity(guide='none') +
    xscale +
    scale_y_continuous(breaks=seq_along(labels),labels=rev(unname(labels)),
                       limits=c(0.5,length(labels)+0.5),expand=c(0,0)) +
    labs(x=NULL,y=NULL) +
    theme_minimal(base_size=BASE_SIZE) +
    theme(panel.grid=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=BASE_SIZE*0.83,color='black'),
          plot.margin=margin(0,20,12,20))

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
  for (cmp in comparisons) membership[,(cmp):=as.integer(transcript_id %in% s[[cmp]])]
  membership[,pattern:=do.call(paste0,.SD),.SDcols=comparisons]
  intersections <- membership[,.(n_DTE=.N),by=pattern][n_DTE>0]
  setorder(intersections,-n_DTE,pattern)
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
             paste0(direction,'regulated DTEs'),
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
    return(invisible(NULL))
  }
  intersections <- mixed[,.(n_DTE=.N),by=pattern]
  setorder(intersections,-n_DTE,pattern)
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
             'Opposite-direction DTEs across diseases',
             'Red = Up; blue = Down; gray = not significant | exact intersections',
             '#666666',directional=TRUE)
  log_msg('Opposite-direction transcripts=',nrow(mixed),
          ' | distinct patterns=',nrow(intersections))
}

make_direction_upset('Up')
make_direction_upset('Down')
make_mixed_direction_upset()
log_msg('DONE | output=',OUT_DIR)
