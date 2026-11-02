# Short-read DEGs vs long-read DTEs: gene-level UpSet plots
# Source directly in Posit Workbench. No reanalysis or command-line arguments.
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(ComplexHeatmap)
  library(grid)
  library(ggplot2)
  library(gridExtra)
  library(scales)
})
# Prefer the full TGen HPC mount; also support the shorter /jfryer mount.
ROOT_CANDIDATES <- c(
  "/tgen_labs/jfryer/kolney/LBD_CWOW",
  "/jfryer/kolney/LBD_CWOW"
)
resolve_file <- function(relative_path, description) {
  paths <- file.path(ROOT_CANDIDATES, relative_path)
  found <- paths[file.exists(paths)]
  if (!length(found)) {
    stop("Cannot locate ", description, ".\nPaths checked:\n  ",
         paste(paths, collapse="\n  "),
         "\nCheck the mount location and spelling in Posit Workbench.",
         call.=FALSE)
  }
  message(description, ": ", found[1L])
  found[1L]
}
SHORT_LBD <- resolve_file(
  "bulkRNA/results/star_LBD_redefined/DEGs/LBD_redefined.DEGs.FDRq0.05_logFC_0.25.xlsx",
  "Short-read LBD workbook")
SHORT_AD <- resolve_file(
  "bulkRNA/results/star/DEGs/TYPE_ADvsControl_gene_DEGs_FDRq0.05_logFC_0.25.txt",
  "Short-read AD DEGs")
LONG_ROOT <- dirname(dirname(resolve_file(
  "isoform_CWOW/results/DTE_Oarfish_IsoMatchMerge/DTE_with_gene_names/AD_vs_CONTROL/DTE_FDR05_structure_annotated.tsv.gz",
  "Long-read AD DTE file")))
# LONG_ROOT must be the DTE_with_gene_names directory.
OUT <- file.path(dirname(LONG_ROOT), "ShortRead_DEG_vs_LongRead_DTE_UpSet")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

# Direction-concordance reports are always produced.
FDR_THRESHOLD <- 0.05
SHORT_LOG2FC_THRESHOLD <- 0.25 # already filtered files; used only if a column is available
DTE_LOG2FC_THRESHOLD <- 0      # DTE input is FDR05; no additional fold-change filter
FONT_SIZE <- 18
WIDTH <- 11
HEIGHT <- 7
COMPARE <- data.table(
  contrast=c("AD_vs_CONTROL","LBD_S_vs_CONTROL","LBD_AS_vs_CONTROL","LBD_ATS_vs_CONTROL"),
  sheet=c(NA_character_,"LBD_S_vs_Control","LBD_AS_vs_Control","LBD_ATS_vs_Control"),
  label=c("AD(AT) vs Control","LBD(S) vs Control","LBD(AS) vs Control","LBD(ATS) vs Control")
)

message("Reading sources...")

message("LBD workbook sheets: ",paste(readxl::excel_sheets(SHORT_LBD),collapse=", "))
if (!all(na.omit(COMPARE$sheet) %in% readxl::excel_sheets(SHORT_LBD)))
  stop("Missing expected workbook tabs. See printed sheet names.")

# Column-name matching supports several common result formats.
pick_col <- function(x,candidates,required=TRUE) {
  n <- names(x); canon <- function(z) tolower(gsub("[^a-z0-9]","",z))
  ix <- match(canon(candidates),canon(n)); ix <- ix[!is.na(ix)]
  if (length(ix)) return(n[ix[1]])
  if (required) stop("No matching column among: ",paste(candidates,collapse=", "),
                     "\nAvailable: ",paste(n,collapse=", "))
  NA_character_
}
clean_gene <- function(z) {
  z <- trimws(as.character(z))
  z <- sub("\\.[0-9]+$","",z) # strip Ensembl version
  z[z %in% c("","NA","N/A","NULL","-")] <- NA_character_
  z
}
is_ensembl <- function(z) grepl("^ENSG[0-9]+$",z)
# Distinguish Ensembl IDs from gene symbols. Do not silently mix identifier types.
detect_id_type <- function(z) {
  z <- z[!is.na(z)]
  if (!length(z)) return("empty")
  if (mean(is_ensembl(z))>0.8) "ensembl" else "symbol"
}
standardize <- function(x,kind,source_label) {
  setDT(x)
  # Prefer symbols, if provided, in both sources.
  sym <- pick_col(x,c("gene_name","gene_symbol","gene_names","external_gene_name",
                      "hgnc_symbol","symbol","GeneSymbol","GeneName","gene",
                      "annotated_gene_name","gencode_gene_name"),FALSE)
  eid <- pick_col(x,c("gencode_gene_id","ensembl_gene_id","gene_id","geneid"),FALSE)
  if (is.na(sym) && is.na(eid)) stop("No gene ID/symbol in ",source_label,
                                     "\nColumns: ",paste(names(x),collapse=", "))
  key <- if (!is.na(sym)) clean_gene(x[[sym]]) else clean_gene(x[[eid]])
  if (!is.na(sym) && !is.na(eid)) {
    # Some files put Ensembl IDs in a generic 'gene' column.
    alt <- clean_gene(x[[eid]])
    if (detect_id_type(key)=="ensembl" && detect_id_type(alt)=="symbol") key <- alt
  }
  id_type <- detect_id_type(key)
  fdr_col <- pick_col(x,c("padj","padj_BH","FDR","FDRq","qvalue","q_value",
                          "adj.P.Val","p_adj","adjusted_pvalue","pvalue_adj"),FALSE)
  fc_col <- pick_col(x,c("log2FoldChange","log2FC","logFC","log2_fold_change",
                         "log2foldchange_shrunken","log2FC_shrunken","lfc",
                         "log2FoldChange_shrunk"),FALSE)
  fdr <- if (!is.na(fdr_col)) suppressWarnings(as.numeric(x[[fdr_col]])) else rep(NA_real_,nrow(x))
  fc <- if (!is.na(fc_col)) suppressWarnings(as.numeric(x[[fc_col]])) else rep(NA_real_,nrow(x))
  keep <- !is.na(key)
  # Short-read inputs are already significance-filtered, but recheck when possible.
  if (!is.na(fdr_col)) keep <- keep & !is.na(fdr) & fdr < FDR_THRESHOLD
  if (kind=="short" && !is.na(fc_col))
    keep <- keep & !is.na(fc) & abs(fc)>=SHORT_LOG2FC_THRESHOLD
  if (kind=="long" && !is.na(fc_col) && DTE_LOG2FC_THRESHOLD>0)
    keep <- keep & !is.na(fc) & abs(fc)>=DTE_LOG2FC_THRESHOLD
  d <- data.table(gene=key[keep],log2FC=fc[keep],padj=fdr[keep])
  # Multiple significant transcripts can belong to the same gene, potentially in opposite directions.
  # 'Mixed' is deliberately not classified as Up or Down.
  out <- d[,.(n_significant_rows=.N,
               n_up=sum(log2FC>0,na.rm=TRUE),
               n_down=sum(log2FC<0,na.rm=TRUE),
               min_FDR=if(all(is.na(padj))) NA_real_ else min(padj,na.rm=TRUE)),
           by=gene]
  out[,direction:=fifelse(n_up>0 & n_down>0,"Mixed",
                    fifelse(n_up>0,"Up",fifelse(n_down>0,"Down","Unknown")))]
  attr(out,"id_type") <- id_type
  attr(out,"gene_column") <- if (!is.na(sym)) sym else eid
  attr(out,"fc_column") <- fc_col
  attr(out,"fdr_column") <- fdr_col
  out
}

read_short <- function(contrast,sheet) {
  if (contrast=="AD_vs_CONTROL") {
    # fread autodetects tab delimiters; support Excel-style TSV.
    z <- fread(SHORT_AD,showProgress=FALSE)
  } else {
    z <- as.data.table(readxl::read_excel(SHORT_LBD,sheet=sheet,.name_repair="unique"))
  }
  standardize(z,"short",paste0("short-read ",contrast))
}
read_long <- function(contrast) {
  path <- file.path(LONG_ROOT,contrast,"DTE_FDR05_structure_annotated.tsv.gz")
  if (!file.exists(path)) stop("Missing long-read DTE file: ",path)
  standardize(fread(path,showProgress=FALSE),"long",paste0("long-read ",contrast))
}
all_sets <- list()
all_rows <- list()
diagnostics <- list()
for (i in seq_len(nrow(COMPARE))) {
  ct <- COMPARE$contrast[i]; lab <- COMPARE$label[i]
  sr <- read_short(ct,COMPARE$sheet[i])
  lr <- read_long(ct)
  typ_s <- attr(sr,"id_type");typ_l <- attr(lr,"id_type")
  if (typ_s!=typ_l)
    stop("Identifier mismatch in ",ct,": short-read=",typ_s,"; long-read=",typ_l,
         ". Must map both to the same gene identifiers before plotting.")
  if (typ_s=="empty" || typ_l=="empty") warning("No genes for ",ct)
  short_name <- paste0(ct,"__Short_DEG")
  long_name <- paste0(ct,"__Long_DTE_gene")
  all_sets[[short_name]] <- sr$gene
  all_sets[[long_name]] <- lr$gene
  both <- merge(sr,lr,by="gene",all=TRUE,suffixes=c("_short","_long"))
  both[,`:=`(short_DEG=gene %in% sr$gene,long_DTE=gene %in% lr$gene,
              comparison=ct)]
  both[,direction_agreement:=fifelse(!short_DEG | !long_DTE,"Not shared",
      fifelse(direction_short %in% c("Up","Down") &
              direction_long %in% c("Up","Down"),
              fifelse(direction_short==direction_long,"Concordant","Discordant"),
              "Mixed or unknown"))]
  fwrite(both,file.path(OUT,paste0(ct,"_gene_overlap_and_direction.tsv")),sep="\t")
  all_rows[[ct]] <- both
  diagnostics[[ct]] <- data.table(
    comparison=ct,identifier_type=typ_s,
    short_gene_column=attr(sr,"gene_column"),long_gene_column=attr(lr,"gene_column"),
    short_fc_column=attr(sr,"fc_column"),long_fc_column=attr(lr,"fc_column"),
    short_FDR_column=attr(sr,"fdr_column"),long_FDR_column=attr(lr,"fdr_column"),
    short_DEG_genes=nrow(sr),long_DTE_genes=nrow(lr),
    shared_genes=sum(both$short_DEG & both$long_DTE),
    concordant=sum(both$direction_agreement=="Concordant"),
    discordant=sum(both$direction_agreement=="Discordant"),
    mixed_or_unknown=sum(both$direction_agreement=="Mixed or unknown")
  )
  message(ct,": ",nrow(sr)," DEGs; ",nrow(lr)," genes with significant DTEs; ",
          sum(both$short_DEG & both$long_DTE)," shared.")
}
diag <- rbindlist(diagnostics,fill=TRUE)
fwrite(diag,file.path(OUT,"overlap_summary_and_column_audit.tsv"),sep="\t")
fwrite(rbindlist(all_rows,fill=TRUE),file.path(OUT,"all_gene_overlap_and_direction.tsv"),sep="\t")

# POSTER-STYLE exact-intersection UpSet plots.
# Counts above EVERY bar; dots and connectors below, aligned panel widths.
# An intersection is exact: all other sets must be absent.
MAX_INTERSECTIONS <- 35L
POSTER_FONT <- 18
save_upset_poster <- function(sets,title,stem,top_n=MAX_INTERSECTIONS,
                              w=11,h=7,bar_color='#696969',directional_colors=FALSE) {
  sets <- lapply(sets,function(x) unique(as.character(na.omit(x))))
  universe <- sort(unique(unlist(sets,use.names=FALSE)))
  if (!length(universe)) {warning('No genes to plot: ',stem);return(invisible(NULL))}
  nsets <- length(sets)
  if (nsets>20L) stop('Too many sets for binary intersection patterns')
  # Membership is calculated across the full gene universe, before plotting.
  membership <- data.table(gene=universe)
  for (j in seq_along(sets)) membership[,paste0('s',j):=as.integer(gene %in% sets[[j]])]
  setcols <- paste0('s',seq_len(nsets))
  membership[,pattern:=do.call(paste0,.SD),.SDcols=setcols]
  intersections <- membership[,.(n_genes=.N),by=pattern]
  setorder(intersections,-n_genes,pattern)
  fwrite(intersections,file.path(OUT,paste0(stem,'_all_exact_intersections.tsv')),sep='\t')
  fwrite(membership,file.path(OUT,paste0(stem,'_gene_membership.tsv.gz')),sep='\t')
  shown <- head(intersections,top_n)
  shown[,x:=seq_len(.N)]
  shown[,bar_fill:=bar_color]
  if (directional_colors) {
    nm <- names(sets)
    if (!all(grepl(' \u2014 (Up|Down)$',nm)))
      stop('Directional set names must end in — Up or — Down')
    short_idx <- which(grepl('Short-read',nm,fixed=TRUE))
    long_idx <- which(grepl('Long-read',nm,fixed=TRUE))
    up_idx <- which(grepl(' — Up$',nm))
    down_idx <- which(grepl(' — Down$',nm))
    if (!length(up_idx) || !length(down_idx))
      stop('Unable to identify directional sets. Labels: ',paste(nm,collapse=' | '))
    classify_pattern <- function(pt) {
      active <- which(strsplit(pt,'',fixed=TRUE)[[1]]=='1')
      has_short <- any(active %in% short_idx)
      has_long <- any(active %in% long_idx)
      # Only shared short/long genes are direction-colored.
      if (!has_short || !has_long) return('Unique to one platform')
      has_up <- any(active %in% up_idx)
      has_down <- any(active %in% down_idx)
      if (has_up && has_down) return('Opposite or mixed directions')
      if (has_up) return('Shared up')
      if (has_down) return('Shared down')
      'Unclassified'
    }
    categories <- c('Shared up'='#E41A1C',
                    'Shared down'='#377EB8',
                    'Unique to one platform'='#808080',
                    'Opposite or mixed directions'='#9467BD',
                    'Unclassified'='#808080')
    shown[,intersection_class:=vapply(pattern,classify_pattern,character(1))]
    shown[,bar_fill:=unname(categories[intersection_class])]
    message(stem,' intersection colors: ',paste(shown[, .N, by=intersection_class][,paste0(intersection_class,'=',N)],collapse='; '))
    fwrite(shown[,.(pattern,n_genes,intersection_class,bar_fill)],
      file.path(OUT,paste0(stem,'_bar_colors.tsv')),sep='\t')
  }
  n <- nrow(shown)
  mat <- CJ(x=seq_len(n),set_idx=seq_len(nsets))
  mat <- merge(mat,shown[,.(x,pattern)],by='x',sort=FALSE)
  mat[,present:=substring(pattern,set_idx,set_idx)=='1']
  mat[,y:=nsets-set_idx+1L]
  mat <- merge(mat,shown[,.(x,bar_fill)],by='x',sort=FALSE)
  mat[,dot_color:=ifelse(present,bar_fill,'#D9D9D9')]
  connectors <- mat[present==TRUE,.(ymin=min(y),ymax=max(y)),by=x]
  xscale <- scale_x_continuous(limits=c(.5,n+.5),breaks=NULL,expand=c(0,0))
  pbar <- ggplot(shown,aes(x=x,y=n_genes))+
    geom_col(aes(fill=bar_fill),width=.65)+
    scale_fill_identity()+
    geom_text(aes(label=scales::comma(n_genes)),vjust=-.35,
              size=POSTER_FONT/ggplot2::.pt)+
    xscale+
    scale_y_continuous(expand=expansion(mult=c(0,.26)),labels=scales::comma)+
    labs(title=title,subtitle=if(directional_colors) 'Shared up = red; shared down = blue; unique = gray; opposite = purple | exact intersections' else 'Exact intersections | numbers = genes',
         x=NULL,y='Genes')+
    theme_minimal(base_size=POSTER_FONT)+
    theme(panel.grid.major.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),plot.title=element_text(face='bold',size=POSTER_FONT),
          plot.subtitle=element_text(size=POSTER_FONT*.7),
          axis.title.y=element_text(size=POSTER_FONT*.8),
          axis.text.y=element_text(size=POSTER_FONT*.7),
          plot.margin=margin(12,22,0,20))
  pmatrix <- ggplot(mat,aes(x=x,y=y))+
    geom_segment(data=connectors,aes(x=x,xend=x,y=ymin,yend=ymax),
                 inherit.aes=FALSE,color='#666666',linewidth=.9)+
    geom_point(aes(color=dot_color),size=3.7)+
    scale_color_identity()+xscale+
    scale_y_continuous(breaks=seq_len(nsets),labels=rev(names(sets)),
                       limits=c(.5,nsets+.5),expand=c(0,0))+
    labs(x=NULL,y=NULL)+theme_minimal(base_size=POSTER_FONT)+
    theme(panel.grid=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),axis.text.y=element_text(size=POSTER_FONT*.76,color='black'),
          plot.margin=margin(0,22,12,20))
  g1 <- ggplotGrob(pbar);g2 <- ggplotGrob(pmatrix)
  common_widths <- grid::unit.pmax(g1$widths,g2$widths)
  g1$widths <- common_widths;g2$widths <- common_widths
  combined <- gridExtra::arrangeGrob(g1,g2,ncol=1,heights=c(3,if(nsets>4) 2.6 else 1.8))
  for(ext in c('pdf','png')) {
    f <- file.path(OUT,paste0(stem,'.',ext))
    ggplot2::ggsave(f,plot=combined,width=w,height=h,units='in',dpi=300,
                    limitsize=FALSE)
  }
  message('Saved ',stem,': ',n,' of ',nrow(intersections),' nonempty exact intersections')
  invisible(shown)
}
# Individual disease contrasts: short-only, long-only, and shared (three bars).
for (i in seq_len(nrow(COMPARE))) {
  ct <- COMPARE$contrast[i]
  keys <- c(paste0(ct,'__Short_DEG'),paste0(ct,'__Long_DTE_gene'))
  two <- all_sets[keys]
  names(two) <- c('Short-read DEGs','Long-read DTE genes')
  save_upset_poster(two,COMPARE$label[i],paste0(ct,'_Short_vs_Long_UpSet'),
                    top_n=3L,w=8.5,h=5.5)
}
# Across four disease groups and two technologies (eight sets).
# Concise row labels are necessary for poster readability.
all_plot_sets <- all_sets
names(all_plot_sets) <- unlist(lapply(seq_len(nrow(COMPARE)),function(i) {
  c(paste0(COMPARE$label[i],' | short DEG'),
    paste0(COMPARE$label[i],' | long DTE'))
}))
save_upset_poster(all_plot_sets,
  'Short-read DEG and long-read DTE genes across diseases',
  'ALL_8_sets_UpSet',w=15,h=8.5)
# Directional gene sets: a long-read gene with both Up and Down DTEs is Mixed,
# so it is excluded from Up-only and Down-only membership.
for (direction in c('Up','Down')) {
  ds <- list()
  for (ct in COMPARE$contrast) {
    d <- all_rows[[ct]]
    ds[[paste0(ct,' | short DEG')]] <- d[short_DEG==TRUE & direction_short==direction,gene]
    ds[[paste0(ct,' | long DTE')]] <- d[long_DTE==TRUE & direction_long==direction,gene]
  }
  save_upset_poster(ds,paste0(direction,'regulated: short DEGs and long DTE genes'),
    paste0('ALL_8_sets_',direction,'_UpSet'),w=15,h=8.5,
    bar_color='#808080')
}

# COMBINED DIRECTIONAL UPSET: Up and Down on the SAME chart.
# Each dataset is represented by two distinct sets (Up and Down), preventing
# direction from being assigned arbitrarily to genes with multiple DTEs.
# Shared up = red; shared down = blue; unique to one platform = gray;
# shared opposite/mixed directions = purple. Bars AND active dots match.
# NOTE: mixed-direction long-read genes are excluded from both directional
# sets because their gene-level direction is ambiguous. They remain in the
# non-directional plots and overlap tables generated above.
all_directional_sets <- list()
for (i in seq_len(nrow(COMPARE))) {
  ct <- COMPARE$contrast[i]
  d <- all_rows[[ct]]
  s_up <- d[short_DEG==TRUE & direction_short=='Up',gene]
  s_down <- d[short_DEG==TRUE & direction_short=='Down',gene]
  l_up <- d[long_DTE==TRUE & direction_long=='Up',gene]
  l_down <- d[long_DTE==TRUE & direction_long=='Down',gene]
  individual <- list(s_up,s_down,l_up,l_down)
  names(individual) <- c('Short-read DEGs — Up','Short-read DEGs — Down',
                         'Long-read DTE genes — Up','Long-read DTE genes — Down')
  save_upset_poster(individual,
    paste0(COMPARE$label[i],': Up and Down in one UpSet'),
    paste0(ct,'_Short_vs_Long_UpDown_COMBINED'),
    top_n=15L,w=10,h=6.5,directional_colors=TRUE)
  for (j in seq_along(individual)) {
    nm <- paste0(COMPARE$label[i],' | ',names(individual)[j])
    all_directional_sets[[nm]] <- individual[[j]]
  }
}
# Sixteen directional sets (4 diseases x 2 technologies x 2 directions).
# This can be crowded: all 16 sets are retained, with 35 largest exact
# intersections shown; full membership and intersections are exported.
save_upset_poster(all_directional_sets,
  'Short-read DEGs and long-read DTEs: Up and Down across diseases',
  'ALL_16_directional_sets_UpDown_COMBINED',
  top_n=35L,w=18,h=11,directional_colors=TRUE)

message('Done. Outputs: ',OUT)
