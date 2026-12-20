# 13 | Short-read DEG vs long-read DTE log2FC correlations - UNSQUASHED AXES
# Run interactively in Posit Workbench (source the script).
# NOTE: With significance-filtered inputs, correlations are selection-biased.
# Only genes observed in BOTH supplied result tables are plotted/correlated.
# A long-read DTE log2FC is a TRANSCRIPT effect, not gene-level fold change.

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(ggplot2)
})

# ------------------------- EDITABLE SETTINGS -----------------------------
ROOT_CANDIDATES <- c('/tgen_labs/jfryer/kolney/LBD_CWOW',
                     '/jfryer/kolney/LBD_CWOW')
FDR <- 0.05
# Input tables are already filtered. For an unbiased all-tested-genes analysis,
# replace the short-read and long-read paths with FULL, unfiltered result tables.
SHORT_LBD_REL <- 'bulkRNA/results/star_LBD_redefined/DEGs/LBD_redefined.DEGs.FDRq0.05_logFC_0.25.xlsx'
SHORT_AD_REL <- 'bulkRNA/results/star/DEGs/TYPE_ADvsControl_gene_DEGs_FDRq0.05_logFC_0.25.txt'
LONG_REL <- 'isoform_CWOW/results/DTE_Oarfish_IsoMatchMerge/DTE_with_gene_names'
OUT_REL <- 'isoform_CWOW/results/DTE_Oarfish_IsoMatchMerge/Short_vs_Long_log2FC_correlations'
LABEL_TOP_GENES <- 6L
BASE_SIZE <- 17
PLOT_WIDTH <- 9.5
PLOT_HEIGHT <- 7.0
# -------------------------------------------------------------------------

resolve_file <- function(relative) {
  paths <- file.path(ROOT_CANDIDATES,relative)
  good <- paths[file.exists(paths)]
  if (!length(good)) stop('File not found. Checked:\n',paste(paths,collapse='\n'))
  normalizePath(good[1],mustWork=TRUE)
}
resolve_dir <- function(relative) {
  paths <- file.path(ROOT_CANDIDATES,relative)
  good <- paths[dir.exists(paths)]
  if (!length(good)) stop('Directory not found. Checked:\n',paste(paths,collapse='\n'))
  normalizePath(good[1],mustWork=TRUE)
}
SHORT_LBD <- resolve_file(SHORT_LBD_REL)
SHORT_AD <- resolve_file(SHORT_AD_REL)
LONG_DIR <- resolve_dir(LONG_REL)
ROOT <- ROOT_CANDIDATES[which(dir.exists(ROOT_CANDIDATES))[1]]
OUT <- file.path(ROOT,OUT_REL)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
message('Output: ',OUT)

COMPARE <- data.table(
  comparison=c('AD_vs_CONTROL','LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL'),
  sheet=c(NA_character_,'LBD_S_vs_Control','LBD_AS_vs_Control','LBD_ATS_vs_Control'),
  label=c('AD(AT) vs Control','LBD(S) vs Control','LBD(AS) vs Control','LBD(ATS) vs Control'))

canonical <- function(x) tolower(gsub('[^a-z0-9]','',x))
pick <- function(d,candidates,required=TRUE) {
  i <- match(canonical(candidates),canonical(names(d)))
  i <- i[!is.na(i)]
  if (length(i)) return(names(d)[i[1]])
  if (required) stop('Required column not found among: ',paste(candidates,collapse=', '),
                     '\nActual columns: ',paste(names(d),collapse=', '))
  NA_character_
}
clean_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub('\\.[0-9]+$','',x)
  x[x %in% c('','NA','N/A','NULL','-')] <- NA_character_
  x
}
identifier_type <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return('empty')
  if (mean(grepl('^ENSG[0-9]+$',x))>.8) 'ensembl' else 'symbol'
}
standardize <- function(x,source,already_filtered=TRUE) {
  setDT(x)
  sym <- pick(x,c('gene_name','gene_symbol','gene_names','external_gene_name',
                  'hgnc_symbol','symbol','GeneSymbol','GeneName','gene',
                  'annotated_gene_name','gencode_gene_name'),FALSE)
  eid <- pick(x,c('gencode_gene_id','ensembl_gene_id','gene_id','geneid'),FALSE)
  if (is.na(sym) && is.na(eid)) stop('No gene identifier in ',source)
  gene <- if (!is.na(sym)) clean_id(x[[sym]]) else clean_id(x[[eid]])
  if (!is.na(sym) && !is.na(eid)) {
    alt <- clean_id(x[[eid]])
    if (identifier_type(gene)=='ensembl' && identifier_type(alt)=='symbol') gene <- alt
  }
  fc_name <- pick(x,c('log2FoldChange','log2FC','logFC','log2_fold_change',
                      'log2foldchange_shrunken','log2FC_shrunken','lfc',
                      'log2FoldChange_shrunk','log2_foldchange'),TRUE)
  p_name <- pick(x,c('padj','padj_BH','FDR','FDRq','qvalue','q_value',
                     'adj.P.Val','p_adj','adjusted_pvalue','pvalue_adj'),FALSE)
  fc <- suppressWarnings(as.numeric(x[[fc_name]]))
  p <- if (is.na(p_name)) rep(NA_real_,nrow(x)) else suppressWarnings(as.numeric(x[[p_name]]))
  z <- data.table(gene=gene,log2FC=fc,padj=p)
  z <- z[!is.na(gene) & is.finite(log2FC)]
  if (already_filtered && !is.na(p_name)) z <- z[is.finite(padj) & padj<FDR]
  if (!nrow(z)) stop('No valid log2FC rows in ',source)
  attr(z,'identifier_type') <- identifier_type(z$gene)
  message(source,': gene=',if(!is.na(sym)) sym else eid,', log2FC=',fc_name,
          ', adjusted p=',if(is.na(p_name)) 'not available' else p_name,
          ', valid rows=',nrow(z))
  z
}

# A gene can have many significant DTEs. Choose the transcript with the lowest
# adjusted p-value (largest |log2FC| if ties) as a REPRESENTATIVE transcript.
# Export all transcript effects and flag mixed-direction genes separately.
collapse_long <- function(z) {
  z[, abs_fc_sort := abs(log2FC)]
  setorderv(z,c('gene','padj','abs_fc_sort'),order=c(1L,1L,-1L),na.last=TRUE)
  representative <- z[, .SD[1],by=gene][,abs_fc_sort:=NULL]
  info <- z[,.(n_significant_transcripts=.N,
               n_up=sum(log2FC>0),n_down=sum(log2FC<0),
               median_transcript_log2FC=median(log2FC),
               min_transcript_log2FC=min(log2FC),
               max_transcript_log2FC=max(log2FC)),by=gene]
  info[,mixed_DTE_direction:=n_up>0 & n_down>0]
  merge(representative,info,by='gene',sort=FALSE)
}
collapse_short <- function(z) {
  z[, abs_fc_sort := abs(log2FC)]
  setorderv(z,c('gene','padj','abs_fc_sort'),order=c(1L,1L,-1L),na.last=TRUE)
  z[, .SD[1],by=gene][,abs_fc_sort:=NULL]
}

results <- list()
for (i in seq_len(nrow(COMPARE))) {
  ct <- COMPARE$comparison[i]
  message('\n--- ',ct,' ---')
  if (ct=='AD_vs_CONTROL') {
    sr_raw <- fread(SHORT_AD,showProgress=FALSE)
  } else {
    available <- readxl::excel_sheets(SHORT_LBD)
    if (!(COMPARE$sheet[i] %in% available))
      stop('Missing sheet ',COMPARE$sheet[i],'. Available: ',paste(available,collapse=', '))
    sr_raw <- as.data.table(readxl::read_excel(SHORT_LBD,sheet=COMPARE$sheet[i]))
  }
  lr_path <- file.path(LONG_DIR,ct,'DTE_FDR05_structure_annotated.tsv.gz')
  if (!file.exists(lr_path)) stop('Missing long-read file: ',lr_path)
  lr_raw <- fread(lr_path,showProgress=FALSE)
  sr <- standardize(sr_raw,paste0(ct,' short-read'))
  lr <- standardize(lr_raw,paste0(ct,' long-read'))
  if (attr(sr,'identifier_type')!=attr(lr,'identifier_type'))
    stop('Gene ID type mismatch in ',ct,': short=',attr(sr,'identifier_type'),
         ', long=',attr(lr,'identifier_type'),'. Harmonize identifiers before correlation.')
  fwrite(lr,file.path(OUT,paste0(ct,'_all_significant_DTE_transcript_effects.tsv')),sep='\t')
  short_gene <- collapse_short(sr)
  long_gene <- collapse_long(lr)
  setnames(short_gene,c('log2FC','padj'),c('short_log2FC','short_padj'))
  setnames(long_gene,c('log2FC','padj'),c('long_representative_log2FC','long_padj'))
  shared <- merge(short_gene,long_gene,by='gene',all=FALSE)
  shared[,`:=`(comparison=ct,
    direction=ifelse(sign(short_log2FC)==sign(long_representative_log2FC),
                     'Concordant','Opposite'))]
  fwrite(shared,file.path(OUT,paste0(ct,'_shared_genes_log2FC.tsv')),sep='\t')
  summary <- data.table(comparison=ct,
    n_short_significant_genes=nrow(short_gene),
    n_long_significant_genes=nrow(long_gene),
    n_shared_genes=nrow(shared),
    n_mixed_long_direction=sum(shared$mixed_DTE_direction),
    n_concordant=sum(shared$direction=='Concordant'),
    n_opposite=sum(shared$direction=='Opposite'),
    pct_concordant=if(nrow(shared)) 100*mean(shared$direction=='Concordant') else NA_real_,
    pearson_r=if(nrow(shared)>=3 && sd(shared$short_log2FC)>0 &&
                 sd(shared$long_representative_log2FC)>0)
      cor(shared$short_log2FC,shared$long_representative_log2FC,method='pearson') else NA_real_,
    spearman_rho=if(nrow(shared)>=3 && sd(shared$short_log2FC)>0 &&
                    sd(shared$long_representative_log2FC)>0)
      cor(shared$short_log2FC,shared$long_representative_log2FC,method='spearman') else NA_real_)
  results[[ct]] <- summary
  if (nrow(shared)<3L) {warning('Fewer than 3 shared genes for ',ct);next}
  label <- sprintf('n = %s shared genes\nPearson r = %.3f\nSpearman rho = %.3f\nDirection concordance = %.1f%%',
                   format(nrow(shared),big.mark=','),summary$pearson_r,
                   summary$spearman_rho,summary$pct_concordant)
  # Mixed DTE genes can have both directions. Their representative DTE is
  # only one isoform; mark them separately to avoid overinterpretation.
  shared[,point_group:=ifelse(mixed_DTE_direction,'Mixed DTE directions',direction)]
  p <- ggplot(shared,aes(short_log2FC,long_representative_log2FC))+ 
    geom_hline(yintercept=0,color='gray70',linewidth=.4)+
    geom_vline(xintercept=0,color='gray70',linewidth=.4)+
    geom_abline(slope=1,intercept=0,linetype='dashed',color='gray55',linewidth=.6)+
    geom_point(aes(color=point_group),alpha=.65,size=2.0)+
    scale_color_manual(values=c('Concordant'='#377EB8',
                                'Opposite'='#9467BD',
                                'Mixed DTE directions'='#808080'),drop=FALSE)+
    coord_cartesian()+
    labs(title=COMPARE$label[i],
         subtitle='Significance-filtered overlap; representative significant DTE per gene',
         x='Short-read gene log2FC',
         y='Long-read representative transcript log2FC',
         color='Direction')+
    labs(caption=label)+
    theme_classic(base_size=BASE_SIZE)+
    theme(plot.title=element_text(face='bold'),
          legend.position='bottom',plot.subtitle=element_text(size=11),
          plot.caption=element_text(size=11,hjust=0,margin=margin(t=12)),
          plot.margin=margin(12,18,12,14))
  # Optional labels: limited to 6 genes to reduce crowding.
  if (LABEL_TOP_GENES>0 && requireNamespace('ggrepel',quietly=TRUE)) {
    lab <- copy(shared)[order(-abs(short_log2FC-long_representative_log2FC))]
    lab <- head(lab,LABEL_TOP_GENES)
    p <- p+ggrepel::geom_text_repel(data=lab,aes(label=gene),
                                   size=3.2,max.overlaps=Inf,box.padding=0.5,point.padding=0.3,
                                   show.legend=FALSE)
  }
  ggsave(file.path(OUT,paste0(ct,'_log2FC_correlation.pdf')),p,
         width=PLOT_WIDTH,height=PLOT_HEIGHT)
  ggsave(file.path(OUT,paste0(ct,'_log2FC_correlation.png')),p,
         width=PLOT_WIDTH,height=PLOT_HEIGHT,dpi=300)
  message(ct,': ',nrow(shared),' shared genes; Pearson r=',round(summary$pearson_r,3))
}
fwrite(rbindlist(results,fill=TRUE),file.path(OUT,'correlation_summary.tsv'),sep='\t')
writeLines(c(
  'IMPORTANT: These inputs contain only significant DEGs and DTEs.',
  'Correlations describe the overlap of these filtered sets, NOT all tested genes.',
  'Genes significant only in one platform cannot be compared until the full',
  'unfiltered short-read and long-read differential-expression results are supplied.',
  'Long-read representative transcript is selected by smallest BH-adjusted p-value;',
  'this is not a gene-level long-read fold change.',
  'Mixed-direction significant transcripts within a gene are explicitly flagged.',
  'Comparisons are cross-platform associations; avoid treating significance as equivalence.'),
  file.path(OUT,'INTERPRETATION_README.txt'))
message('\nDONE. Results: ',OUT)
