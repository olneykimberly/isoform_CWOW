# Unified | MAPT, SNCA, ITPKB: DTE, abundance, usage, exon structures
# Run interactively in Posit Workbench; uses fitted DDS, NO DESeq2 refitting.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(DESeq2)})
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
SNAPSHOT <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_194009')
ASHR_DIR <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/DTE_Figures','ashr_shrunken_fold_changes','tables')
ANNOTATION <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/DTE_with_gene_names','AD_vs_CONTROL','DTE_results_structure_annotated.tsv.gz')
ISO_GTF <- file.path(ROOT,'results/isomatch_outputs/04_confidence_filter_rescuedLR_274/moderate/CWOW_274_rescuedLR.confidence_filtered.gtf.gz')
OUT <- file.path(ROOT,'results/DTE_isoform_structure_investigation')
GENES <- c('MAPT','SNCA','ITPKB')
FDR <- 0.05
TOP_CONTEXT <- 1L
MAX_TRACKS <- 18L
CHUNK_SIZE <- 100000L
# Introns visually compressed for a paper-style exon schematic; genomic coordinates retained in TSV.
INTRON_VISUAL_WIDTH <- 60
EXON_MIN_VISUAL_WIDTH <- 8
DPI <- 300
BASE_FONT_SIZE <- 20
STRUCTURE_COLORS <- c('Primary / not significant'='grey70', 'Significant in LBD'='#7B3294', 'Significant in AD'='#D73027', 'Significant in both'='#F28E2B')
CMPS <- c('AD_vs_CONTROL','LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL')
GROUPS <- c('CONTROL','AD','LBD_S','LBD_AS','LBD_ATS')
GROUP_LABEL <- c(CONTROL='Control',AD='AD(AT)',LBD_S='LBD(S)',LBD_AS='LBD(AS)',LBD_ATS='LBD(ATS)')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
logit <- function(...) {s<-paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),paste0(...,collapse=''),sep=' | ');message(s);cat(s,'\n',file=file.path(OUT,'analysis_log.txt'),append=TRUE)}
plot_save <- function(p,stem,w=10,h=6) {ggsave(file.path(OUT,paste0(stem,'.pdf')),p,width=w,height=h,bg='white');ggsave(file.path(OUT,paste0(stem,'.png')),p,width=w,height=h,dpi=DPI,bg='white')}
for(p in c(ANNOTATION,ISO_GTF,file.path(SNAPSHOT,'fitted_disease_dds.rds')))if(!file.exists(p))stop('Missing input: ',p)

# Gene symbols and transcript IDs from the same annotation used for DTE.
ah <- names(fread(ANNOTATION,nrows=0))
idcol <- intersect(c('transcript_id','merged_isoform_id'),ah)[1]
symcol <- intersect(c('gene_name','gencode_gene_name','gene_symbol'),ah)[1]
if(is.na(idcol)||is.na(symcol))stop('Annotation lacks transcript or gene symbol columns: ',paste(ah,collapse=', '))
extras <- intersect(c('structural_category','structural_class','class_code','gencode_transcript_id','associated_transcript','annotation_status'),ah)
a <- fread(ANNOTATION,select=unique(c(idcol,symcol,extras)))
setnames(a,c(idcol,symcol),c('transcript_id','gene_name'))
a <- unique(a[gene_name %in% GENES]);if(!nrow(a))stop('No requested genes in annotation')
if(anyDuplicated(a$transcript_id)){
 fwrite(a[duplicated(transcript_id)|duplicated(transcript_id,fromLast=TRUE)],file.path(OUT,'ambiguous_annotations.tsv'),sep='\t')
 stop('Ambiguous transcript annotations: see ambiguous_annotations.tsv')
}
logit('Annotated models: ',paste(a[,paste0(gene_name,'=',.N),by=gene_name]$V1,collapse=', '))

# Load shrunken LFCs and original DESeq2 padj. Never infer significance from ashr alone.
read_cmp <- function(cmp) {
 f <- file.path(ASHR_DIR,paste0(cmp,'_DTE_ashr_shrunken.tsv.gz'))
 if(!file.exists(f))stop('Missing required disease-vs-control contrast: ',f)
 h <- names(fread(f,nrows=0)); req <- c('transcript_id','padj','log2FC_shrunken')
 if(!all(req %in% h))stop('Missing required columns in ',f)
 d <- fread(f,select=intersect(c(req,'baseMean','log2FoldChange'),h))
 d <- d[transcript_id %in% a$transcript_id];d[,comparison:=cmp];d
}
res <- rbindlist(lapply(CMPS,read_cmp),fill=TRUE)
if(!nrow(res))stop('No matching results')
res <- merge(res,a,by='transcript_id',all.x=TRUE)
res[,significant:=is.finite(padj)&padj<FDR]
res[,direction:=fifelse(!significant,'Not significant',fifelse(log2FC_shrunken>0,'Up','Down'))]
# Distinguish significance by disease, irrespective of effect direction.
sig_class <- res[significant == TRUE, .(
  AD_sig = any(comparison == 'AD_vs_CONTROL'),
  LBD_sig = any(comparison %in% c('LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL'))
), by=.(gene_name, transcript_id)]
sig_class[,structure_class:=fcase(AD_sig & LBD_sig, 'Significant in both',
  LBD_sig, 'Significant in LBD', AD_sig, 'Significant in AD',
  default='Primary / not significant')]
# Per-gene DTE tables are written below.

# Read normalized counts for all annotated models present in the fitted disease DDS.
dds <- readRDS(file.path(SNAPSHOT,'fitted_disease_dds.rds'))
if(!'group' %in% names(SummarizedExperiment::colData(dds)))stop('DDS lacks group column')
ids <- intersect(a$transcript_id,rownames(dds))
if(!length(ids))stop('No annotation IDs found in DDS')
mat <- counts(dds[ids,,drop=FALSE],normalized=TRUE)
long <- as.data.table(as.table(mat));setnames(long,c('V1','V2','N'),c('transcript_id','sample_id','normalized_count'))
meta <- data.table(sample_id=colnames(dds),group=as.character(SummarizedExperiment::colData(dds)$group))
long <- merge(long,meta,by='sample_id');long <- merge(long,a[,.(transcript_id,gene_name)],by='transcript_id')
long[,gene_total:=sum(normalized_count),by=.(gene_name,sample_id)]
long[,usage_pct:=fifelse(gene_total>0,100*normalized_count/gene_total,NA_real_)]
long[,rank_in_sample:=frank(-normalized_count,ties.method='min'),by=.(gene_name,sample_id)]
# Per-gene sample tables are written below.
rank <- long[,.(mean_count=mean(normalized_count),mean_usage_pct=if(all(is.na(usage_pct)))NA_real_ else mean(usage_pct,na.rm=TRUE),pct_samples_detected=100*mean(normalized_count>0)),by=.(gene_name,transcript_id)]
rank[,abundance_rank:=frank(-mean_count,ties.method='min'),by=gene_name]
rank <- merge(rank,a,by=c('gene_name','transcript_id'),all.x=TRUE)
rank[,sig_any:=transcript_id %in% res[significant==TRUE,transcript_id]]
rank[,sig_LBD_up:=transcript_id %in% res[significant==TRUE & log2FC_shrunken>0 & grepl('^LBD_',comparison),transcript_id]]
rank[,sig_LBD_down:=transcript_id %in% res[significant==TRUE & log2FC_shrunken<0 & grepl('^LBD_',comparison),transcript_id]]
setorder(rank,gene_name,abundance_rank)
# Per-gene abundance tables are written below.
bygrp <- long[,.(mean_count=mean(normalized_count),mean_usage_pct=if(all(is.na(usage_pct)))NA_real_ else mean(usage_pct,na.rm=TRUE)),by=.(gene_name,transcript_id,group)]
bygrp[,rank_within_group:=frank(-mean_count,ties.method='min'),by=.(gene_name,group)]
# Per-gene group summaries are written below.

# GTF exon reader: stream the ~10 million lines once for PRIMARY and significant DTE transcripts only.
selected <- rbindlist(lapply(GENES,function(g){
 r <- rank[gene_name==g];s <- unique(c(res[gene_name==g & significant==TRUE,transcript_id],head(r[order(abundance_rank),transcript_id],TOP_CONTEXT)))
 data.table(gene_name=g,transcript_id=s)
}))
selected <- unique(selected)
# Per-gene selected transcripts are written below.
getattr <- function(x,key){m<-regexec(paste0('(?:^|;)[[:space:]]*',key,'[[:space:]]+"([^"]+)"'),x,perl=TRUE);v<-regmatches(x,m);vapply(v,function(z)if(length(z)>1)z[2] else NA_character_,character(1))}
read_exons <- function(path,wanted){
 con <- if(grepl('\\.gz$',path))gzfile(path,'rt') else file(path,'rt')
 on.exit(close(con),add=TRUE)
 out <- list();n<-0L;total<-0L
 repeat{
  lines<-readLines(con,n=CHUNK_SIZE,warn=FALSE);if(!length(lines))break
  total<-total+length(lines)
  lines<-lines[!startsWith(lines,'#') & grepl('\texon\t',lines,fixed=TRUE)]
  if(!length(lines))next
  # One vectorized extraction, avoiding an expensive scan per requested transcript.
  ids_in_chunk <- sub('.*transcript_id[[:space:]]+"([^"]+)".*','\\1',lines,perl=TRUE)
  lines <- lines[ids_in_chunk %in% wanted]
  if(!length(lines))next
  f<-strsplit(lines,'\t',fixed=TRUE);f<-f[lengths(f)>=9]
  if(!length(f))next
  z<-data.table(seqnames=vapply(f,`[`,character(1),1),start=as.integer(vapply(f,`[`,character(1),4)),end=as.integer(vapply(f,`[`,character(1),5)),strand=vapply(f,`[`,character(1),7),attributes=vapply(f,`[`,character(1),9))
  z[,transcript_id:=getattr(attributes,'transcript_id')];z<-z[transcript_id %in% wanted];z[,attributes:=NULL]
  if(nrow(z)){n<-n+1L;out[[n]]<-z}
 }
 logit('GTF lines scanned: ',total)
 if(!length(out))return(data.table())
 unique(rbindlist(out))
}
# Identify ITPKB full-length isoform as the annotated ITPKB transcript with
# greatest summed exon length (not necessarily longest genomic span).
# Scan all annotated ITPKB transcript models, not only the previously selected ones.
itpkb_candidates <- unique(a[gene_name=='ITPKB',transcript_id])
if(length(itpkb_candidates)) {
  logit('Finding longest spliced ITPKB transcript among ',length(itpkb_candidates),' annotated models')
  itpkb_all_exons <- read_exons(ISO_GTF,itpkb_candidates)
  if(nrow(itpkb_all_exons)) {
    itpkb_lengths <- itpkb_all_exons[,.(spliced_length_bp=sum(end-start+1L),
                                      n_exons=.N),by=transcript_id]
    setorder(itpkb_lengths,-spliced_length_bp,transcript_id)
    full_length_itpkb <- itpkb_lengths$transcript_id[1L]
    logit('ITPKB full-length model: ',full_length_itpkb,
          '; spliced length=',itpkb_lengths$spliced_length_bp[1L],' bp')
    selected <- unique(rbindlist(list(selected,
      data.table(gene_name='ITPKB',transcript_id=full_length_itpkb))))
    fwrite(itpkb_lengths,file.path(OUT,'ITPKB_full_length_candidate_lengths.tsv'),sep='\t')
    # Reuse this read rather than rescanning the GTF a third time.
    remaining <- setdiff(selected$transcript_id,itpkb_candidates)
    other_exons <- if(length(remaining)) read_exons(ISO_GTF,remaining) else data.table()
    exons <- rbindlist(list(itpkb_all_exons[transcript_id %in% selected$transcript_id],
                            other_exons),fill=TRUE)
  } else {
    warning('No ITPKB exon coordinates found; using original selected transcripts')
    exons <- read_exons(ISO_GTF,selected$transcript_id)
  }
} else {
  exons <- read_exons(ISO_GTF,selected$transcript_id)
}
if(!nrow(exons))stop('No matching exon features in GTF')
exons <- merge(exons,selected,by='transcript_id',all.x=TRUE)
# Per-gene exon coordinates are written below.

# Structural descriptions are evidence-based: exon counts, termini and junction patterns,
# NOT automatic claims of novelty, UTRs, CDS, or splice-junction canonicality.
exons[,exon_width:=end-start+1L]
struct <- exons[,.(n_exons=.N,spliced_length_bp=sum(exon_width),genomic_start=min(start),genomic_end=max(end),strand=paste(unique(strand),collapse=','),chromosome=paste(unique(seqnames),collapse=',')),by=.(gene_name,transcript_id)]
struct <- merge(struct,rank[,.(gene_name,transcript_id,abundance_rank,mean_count,mean_usage_pct,sig_any,sig_LBD_up,sig_LBD_down)],by=c('gene_name','transcript_id'),all.x=TRUE)
# Per-gene structure summaries are written below.

# Shared intron-compressed coordinate mapping per gene, preserving exon order and relative
# exon lengths but deliberately NOT representing genomic distance. Labels make this explicit.
compress_gene <- function(z){
 intervals <- unique(z[,.(start,end)]);setorder(intervals,start,end)
 # Merge overlapping exon spans into shared genomic blocks for comparable tracks.
 merged <- list();cur_s<-intervals$start[1];cur_e<-intervals$end[1]
 for(i in if(nrow(intervals)>1L) 2L:nrow(intervals) else integer(0)){
  if(intervals$start[i]<=cur_e+1L)cur_e<-max(cur_e,intervals$end[i])
  else {merged[[length(merged)+1L]]<-c(cur_s,cur_e);cur_s<-intervals$start[i];cur_e<-intervals$end[i]}
 }
 merged[[length(merged)+1L]]<-c(cur_s,cur_e)
 blocks<-rbindlist(lapply(merged,function(x)data.table(start=x[1],end=x[2])))
 blocks[,width:=pmax(EXON_MIN_VISUAL_WIDTH,end-start+1)]
 blocks[,vis_start:=c(0, head(cumsum(width+INTRON_VISUAL_WIDTH), -1L))]
 blocks[,vis_end:=vis_start+width]
 map_pos <- function(v){vapply(v,function(x){
  k<-which(blocks$start<=x & blocks$end>=x)
  if(length(k))return(blocks$vis_start[k[1]]+(x-blocks$start[k[1]])*blocks$width[k[1]]/(blocks$end[k[1]]-blocks$start[k[1]]+1))
  left<-which(blocks$end<x);right<-which(blocks$start>x)
  if(!length(left))return(blocks$vis_start[1])
  if(!length(right))return(blocks$vis_end[nrow(blocks)])
  j<-max(left);h<-min(right)
  blocks$vis_end[j]+(x-blocks$end[j])/(blocks$start[h]-blocks$end[j])*(blocks$vis_start[h]-blocks$vis_end[j])
 },numeric(1))}
 z[,vis_start:=map_pos(start)];z[,vis_end:=map_pos(end)]
 z[vis_end-vis_start<1,vis_end:=vis_start+1]
 list(exons=z,blocks=blocks)
}

for(gene in GENES){
 gd <- file.path(OUT,gene);dir.create(gd,recursive=TRUE,showWarnings=FALSE)
 r <- copy(rank[gene_name==gene]);if(!nrow(r))next
 logit(gene,': ',nrow(r),' modeled isoforms; ',sum(r$sig_any),' significant; ',sum(r$sig_LBD_up),' LBD-upregulated')
 rr<-copy(res[gene_name==gene]);fwrite(rr,file.path(gd,'DTE_disease_vs_control.tsv'),sep='\t')
 fwrite(long[gene_name==gene],file.path(gd,'normalized_counts_per_sample.tsv.gz'),sep='\t')
 fwrite(r,file.path(gd,'transcript_abundance_ranks.tsv'),sep='\t')
 fwrite(bygrp[gene_name==gene],file.path(gd,'group_mean_expression_and_usage.tsv'),sep='\t')
 fwrite(merge(selected[gene_name==gene],sig_class[gene_name==gene],by=c('gene_name','transcript_id'),all.x=TRUE),file.path(gd,'selected_transcripts.tsv'),sep='\t')
 fwrite(exons[gene_name==gene],file.path(gd,'selected_exon_coordinates.tsv'),sep='\t')
 fwrite(struct[gene_name==gene],file.path(gd,'selected_structure_summary.tsv'),sep='\t')
 # Rank figure highlights LBD-upregulated, other significant, and nonsignificant models.
 r[,status:=fifelse(sig_LBD_up,'Significant LBD up',fifelse(sig_any,'Other significant DTE','Not significant'))]
 r[,iso:=factor(transcript_id,levels=rev(r[order(abundance_rank),transcript_id]))]
 p<-ggplot(r,aes(iso,mean_count,fill=status))+geom_col()+coord_flip()+
  scale_fill_manual(values=c('Significant LBD up'='#D73027','Other significant DTE'='#4575B4','Not significant'='grey75'))+
  labs(title=paste(gene,'transcript abundance'),subtitle='Mean normalized counts; ranked across all modeled samples',x=NULL,y='Mean normalized count',fill=NULL)+
  theme_minimal(base_size=BASE_FONT_SIZE)+theme(panel.grid.major.y=element_blank())
 plot_save(p,file.path(gene,'01_abundance_ranked'),w=9,h=max(5,0.25*nrow(r)+2))
 # DTE heatmap, only disease-versus-control; four rows, human-readable labels.
 sig<-unique(rr[significant==TRUE,transcript_id])
 if(length(sig)){
  sig <- r[transcript_id %in% sig][order(abundance_rank),transcript_id]
  z<-copy(rr[transcript_id %in% sig]);z[,comparison_label:=factor(GROUP_LABEL[sub('_vs_CONTROL$','',comparison)],levels=rev(unname(GROUP_LABEL[c('AD','LBD_S','LBD_AS','LBD_ATS')])))]
  z[,transcript_id:=factor(transcript_id,levels=sig)]
  z[,mark:=ifelse(significant,'*','')]
  p<-ggplot(z,aes(transcript_id,comparison_label,fill=log2FC_shrunken))+
   geom_tile(color='white',linewidth=0.5)+geom_text(aes(label=mark),size=6.5)+
   scale_fill_gradient2(low='#4575B4',mid='white',high='#D73027',midpoint=0,na.value='grey90')+
   labs(title=paste(gene,'significant DTE isoforms'),subtitle='Shrunken log2FC; * DESeq2 FDR < 0.05',x=NULL,y=NULL,fill='Shrunken\nlog2FC')+
   theme_minimal(base_size=BASE_FONT_SIZE)+theme(axis.text.x=element_text(angle=45,hjust=1,size=20),panel.grid=element_blank())
  plot_save(p,file.path(gene,'02_DTE_disease_vs_control_heatmap'),w=if(gene=='SNCA') 5 else max(6,length(sig)*0.7+3),h=5.5)
 }
 bg<-copy(bygrp[gene_name==gene]);bg[,group:=factor(group,levels=GROUPS,labels=unname(GROUP_LABEL[GROUPS]))]
 bg[,transcript_id:=factor(transcript_id,levels=rev(r[order(abundance_rank),transcript_id]))]
 p<-ggplot(bg,aes(group,transcript_id,fill=mean_usage_pct))+geom_tile(color='white')+
  scale_fill_gradient(low='white',high='#377EB8',na.value='grey85')+
  labs(title=paste(gene,'isoform usage by group'),subtitle='Percent of modeled gene transcripts; not a DTU test',x=NULL,y=NULL,fill='Usage (%)')+
  theme_minimal(base_size=BASE_FONT_SIZE)+theme(axis.text.x=element_text(angle=30,hjust=1,size=20),panel.grid=element_blank())
 plot_save(p,file.path(gene,'03_isoform_usage_all_transcripts'),w=8,h=max(5,0.23*nrow(r)+2))
 e<-copy(exons[gene_name==gene]);if(!nrow(e)){logit('WARNING no exon models: ',gene);next}
 mapped<-compress_gene(e);e<-mapped$exons
 fwrite(e,file.path(gd,'exons_with_compressed_coordinates.tsv'),sep='\t')
 tracks<-unique(selected[gene_name==gene,transcript_id]);tracks<-tracks[tracks %in% e$transcript_id]
 tracks<-tracks[order(match(tracks,r$transcript_id))]
 # Average normalized transcript expression (arithmetic mean across donors in each group),
 # exactly the same isoforms and order as genomic structure diagrams.
 expr <- copy(bygrp[gene_name==gene & transcript_id %in% tracks])
 expr[,group_label:=factor(GROUP_LABEL[group],levels=unname(GROUP_LABEL[GROUPS]))]
 expr[,transcript_id:=factor(transcript_id,levels=rev(tracks))]
 fwrite(expr,file.path(gd,'selected_transcripts_mean_expression_by_group.tsv'),sep='\t')
 pexpr<-ggplot(expr,aes(group_label,transcript_id,fill=mean_count))+
  geom_tile(color='white',linewidth=.6)+
  geom_text(aes(label=sprintf('%.1f',mean_count)),size=5.3)+
  scale_fill_gradient(low='white',high='#377EB8',trans='sqrt',na.value='grey90')+
  labs(title=paste(gene,'mean isoform expression'),subtitle='Mean normalized counts by group',x=NULL,y=NULL,fill='Mean normalized\ncount')+
  theme_minimal(base_size=BASE_FONT_SIZE)+theme(axis.text.x=element_text(angle=0,hjust=.5,size=20),axis.text.y=element_text(size=20),plot.title=element_text(size=20),plot.subtitle=element_text(size=20),legend.position='none',panel.grid=element_blank())
 plot_save(pexpr,file.path(gene,'06_selected_transcripts_mean_expression_heatmap'),w=8.5,h=2.5)
 # Selected-only usage heatmap: percentages computed against ALL modeled gene transcripts.
 use <- copy(bygrp[gene_name==gene & transcript_id %in% tracks])
 use[,group_label:=factor(GROUP_LABEL[group],levels=unname(GROUP_LABEL[GROUPS]))]
 use[,transcript_id:=factor(transcript_id,levels=rev(tracks))]
 p_use <- ggplot(use,aes(group_label,transcript_id,fill=mean_usage_pct))+
  geom_tile(color='white',linewidth=.6)+
  geom_text(aes(label=ifelse(is.na(mean_usage_pct),'',sprintf('%.2f',mean_usage_pct))),size=5.3)+
  scale_fill_gradient(low='white',high='#377EB8',na.value='grey90')+
  labs(title=paste(gene,'selected isoform usage'),subtitle='Mean donor-level percent of ALL modeled gene transcripts; not a DTU test',x=NULL,y=NULL,fill='Mean usage (%)')+
  theme_minimal(base_size=BASE_FONT_SIZE)+theme(axis.text.x=element_text(angle=35,hjust=1,size=20),panel.grid=element_blank())
  plot_save(p_use,file.path(gene,'07_selected_transcripts_usage_heatmap'),w=9,h=max(4.5,.42*length(tracks)+2.2))

  if(gene=='ITPKB') {
    # Stacked bars use group mean of each donor's within-gene usage. All modeled
    # isoforms contribute; only nonsignificant non-context models become Other.
    # Because percentages are averaged over donors, bars should total ~100%.
    # Always retain every significant disease-vs-control DTE, regardless of
    # abundance. Also show the primary (most abundant) and longest spliced
    # isoform for context. Only nonsignificant remaining models become Other.
    sig_ids <- unique(res[gene_name=='ITPKB' & significant==TRUE,transcript_id])
    primary_id <- r[order(abundance_rank),transcript_id][1L]
    context_ids <- primary_id
    if(exists('full_length_itpkb',inherits=FALSE))
      context_ids <- unique(c(context_ids,full_length_itpkb))
    top_ids <- unique(c(sig_ids,context_ids))
    top_ids <- r[transcript_id %in% top_ids][order(abundance_rank),transcript_id]
    if(!length(top_ids)) stop('No ITPKB transcripts available for stacked plot')
    logit('ITPKB stacked usage: ',length(sig_ids),' significant DTE IDs; ',
          length(top_ids),' individually displayed isoforms: ',
          paste(top_ids,collapse=', '))
    fwrite(data.table(transcript_id=top_ids,
                      significant_DTE=top_ids %in% sig_ids,
                      primary=top_ids==primary_id,
                      full_length=if(exists('full_length_itpkb',inherits=FALSE))
                        top_ids==full_length_itpkb else FALSE),
           file.path(gd,'08_ITPKB_stacked_isoform_inclusion_audit.tsv'),sep='\t')
    bd <- copy(bygrp[gene_name=='ITPKB',.(transcript_id,group,mean_usage_pct)])
    bd[,display:=ifelse(transcript_id %in% top_ids,transcript_id,'Other')]
    bd <- bd[,.(usage_pct=sum(mean_usage_pct,na.rm=TRUE)),by=.(group,display)]
    bd[,group:=factor(GROUP_LABEL[group],levels=unname(GROUP_LABEL[GROUPS]))]
    bd[,display:=factor(display,levels=c(top_ids,'Other'))]
    pal <- setNames(grDevices::hcl.colors(length(top_ids),'Dark 3'),top_ids)
    pal <- c(pal,Other='grey80')
    pbar <- ggplot(bd,aes(x=group,y=usage_pct,fill=display))+
      geom_col(width=.77,color='white',linewidth=.25)+
      scale_fill_manual(values=pal,drop=FALSE)+
      scale_y_continuous(breaks=seq(0,100,20),expand=expansion(mult=c(0,0)))+
      coord_cartesian(ylim=c(0,100))+
      labs(title='ITPKB isoform usage',x=NULL,y='Isoform usage (%)',fill='IsoMatch transcript')+
      theme_classic(base_size=20)+
      theme(plot.title=element_text(size=20,face='bold',hjust=.5),
            axis.title.y=element_text(size=20),axis.text.y=element_text(size=20),
            axis.text.x=element_text(size=20,angle=45,hjust=1),
            legend.title=element_text(size=20),legend.text=element_text(size=13),
            legend.position='bottom',legend.key.size=grid::unit(.35,'cm'),
            plot.margin=margin(8,8,8,8))+
      guides(fill=guide_legend(ncol=2,byrow=TRUE))
    # Export the legend as its own figure, then remove it from the 4 x 4.75 in panel.
    # Extract the legend from exactly the same ggplot so colors/order remain identical.
    legend_grob <- ggplot2::ggplotGrob(pbar)
    legend_idx <- which(grepl('^guide-box',legend_grob$layout$name))
    legend_idx <- legend_idx[vapply(legend_idx,function(i) {
      !inherits(legend_grob$grobs[[i]],'zeroGrob')
    },logical(1))]
    if(length(legend_idx)) {
      legend_only <- legend_grob$grobs[[legend_idx[1L]]]
      legend_width <- 9
      legend_height <- max(3,ceiling((length(top_ids)+1)/2)*0.48+1)
      for(ext in c('pdf','png')) {
        legend_path <- file.path(gd,paste0('08_ITPKB_stacked_isoform_usage_LEGEND.',ext))
        if(ext=='pdf') grDevices::pdf(legend_path,width=legend_width,height=legend_height)
        else grDevices::png(legend_path,width=legend_width*DPI,height=legend_height*DPI,res=DPI)
        grid::grid.newpage()
        grid::grid.draw(legend_only)
        grDevices::dev.off()
      }
    } else warning('ITPKB legend could not be extracted; plot still saved without legend')
    pbar_no_legend <- pbar + theme(legend.position='none')
    plot_save(pbar_no_legend,file.path(gene,'08_ITPKB_stacked_isoform_usage_4x4.75'),w=4,h=4.75)
    fwrite(bd,file.path(gd,'08_ITPKB_stacked_isoform_usage_data.tsv'),sep='\t')
    # Additional figure: EXACTLY the isoforms appearing on the exon structure atlas.
    # Preserve original within-gene percentages (denominator = ALL modeled ITPKB
    # isoforms), so bars may sum to <100%. No "Other" and NO renormalization.
    structure_ids <- unique(as.character(tracks))
    missing_ids <- setdiff(structure_ids,bygrp[gene_name=='ITPKB',unique(transcript_id)])
    if(length(missing_ids)) stop('Structure tracks missing from usage table: ',paste(missing_ids,collapse=', '))
    structure_ids <- r[transcript_id %in% structure_ids][order(abundance_rank),transcript_id]
    bs <- copy(bygrp[gene_name=='ITPKB' & transcript_id %in% structure_ids,
                     .(transcript_id,group,mean_usage_pct)])
    bs[,group:=factor(GROUP_LABEL[group],levels=unname(GROUP_LABEL[GROUPS]))]
    bs[,transcript_id:=factor(transcript_id,levels=structure_ids)]
    # Distinct colors, fixed order; legend is exported separately.
    structure_palette <- setNames(grDevices::hcl.colors(length(structure_ids),'Dark 3'),structure_ids)
    ps <- ggplot(bs,aes(x=group,y=mean_usage_pct,fill=transcript_id))+
      geom_col(width=.77,color='white',linewidth=.25,na.rm=TRUE)+
      scale_fill_manual(values=structure_palette,drop=FALSE)+
      scale_y_continuous(limits=c(0,100),breaks=seq(0,100,20),expand=expansion(mult=c(0,0)))+
      labs(title='ITPKB isoform usage',x=NULL,y='Isoform usage (%)',fill='IsoMatch transcript')+
      theme_classic(base_size=20)+
      theme(plot.title=element_text(size=20,face='bold',hjust=.5),
            axis.title.y=element_text(size=20),axis.text.y=element_text(size=20),
            axis.text.x=element_text(size=20,angle=45,hjust=1),
            legend.title=element_text(size=20),legend.text=element_text(size=13),
            legend.position='bottom',legend.key.size=grid::unit(.35,'cm'),
            plot.margin=margin(8,8,8,8))+
      guides(fill=guide_legend(ncol=2,byrow=TRUE))
    structure_stem <- file.path(gene,'09_ITPKB_structure_isoforms_only_stacked_usage_4x4.75')
    plot_save(ps+theme(legend.position='none'),structure_stem,w=4,h=4.75)
    lg <- ggplot2::ggplotGrob(ps)
    li <- which(grepl('^guide-box',lg$layout$name))
    li <- li[!vapply(lg$grobs[li],inherits,logical(1),'zeroGrob')]
    if(length(li)) {
      leg <- lg$grobs[[li[1L]]]
      for(ext in c('pdf','png')) {
        path <- file.path(gd,paste0('09_ITPKB_structure_isoforms_only_LEGEND.',ext))
        if(ext=='pdf') grDevices::pdf(path,width=9,height=max(3,ceiling(length(structure_ids)/2)*.48+1))
        else grDevices::png(path,width=9*DPI,height=max(3,ceiling(length(structure_ids)/2)*.48+1)*DPI,res=DPI)
        grid::grid.newpage();grid::grid.draw(leg);grDevices::dev.off()
      }
    } else warning('Unable to extract ITPKB structure-only legend')
    fwrite(bs,file.path(gd,'09_ITPKB_structure_isoforms_only_usage_data.tsv'),sep='\t')
    fwrite(data.table(transcript_id=structure_ids,
                      significant_DTE=structure_ids %in% sig_ids,
                      primary=structure_ids==primary_id,
                      full_length=if(exists('full_length_itpkb',inherits=FALSE)) structure_ids==full_length_itpkb else FALSE),
           file.path(gd,'09_ITPKB_structure_isoforms_only_inclusion_audit.tsv'),sep='\t')
    logit('ITPKB structure-only usage: ',paste(structure_ids,collapse=', '),
          '; percentages are relative to ALL modeled ITPKB transcripts (not renormalized)')
  }

 # SNCA poster panels: preserve all significant DTEs, plus primary structure track.
 # Usage is averaged within each donor (denominator: ALL measured SNCA isoforms).
 if(gene=='SNCA') {
   snca_sig <- unique(rr[significant==TRUE,transcript_id])
   snca_primary <- r[order(abundance_rank),transcript_id][1L]
   snca_ids <- r[transcript_id %in% unique(c(snca_sig,snca_primary))][order(abundance_rank),transcript_id]
   if(!length(snca_ids)) stop('No SNCA isoforms for stacked usage')
   fwrite(data.table(transcript_id=snca_ids,significant_DTE=snca_ids %in% snca_sig,
                     primary=snca_ids==snca_primary,shown_in_structure=snca_ids %in% tracks),
          file.path(gd,'08_SNCA_stacked_isoform_inclusion_audit.tsv'),sep='\t')
   make_snca_stack <- function(ids,stem,include_other=FALSE) {
     b <- copy(bygrp[gene_name=='SNCA',.(transcript_id,group,mean_usage_pct)])
     if(include_other) {
       b[,display:=fifelse(transcript_id %in% ids,transcript_id,'Other')]
       b <- b[,.(usage_pct=sum(mean_usage_pct,na.rm=TRUE)),by=.(group,display)]
       levels_used <- c(ids,'Other')
     } else {
       b <- b[transcript_id %in% ids]
       b[,display:=transcript_id]
       setnames(b,'mean_usage_pct','usage_pct')
       levels_used <- ids
     }
     b[,group:=factor(GROUP_LABEL[group],levels=unname(GROUP_LABEL[GROUPS]))]
     b[,display:=factor(display,levels=levels_used)]
     colors <- setNames(grDevices::hcl.colors(length(ids),'Dark 3'),ids)
     if(include_other) colors <- c(colors,Other='grey80')
     pp <- ggplot(b,aes(group,usage_pct,fill=display))+
       geom_col(width=.77,color='white',linewidth=.25,na.rm=TRUE)+
       scale_fill_manual(values=colors,drop=FALSE)+
       scale_y_continuous(breaks=seq(0,100,20),expand=expansion(mult=c(0,0)))+
       coord_cartesian(ylim=c(0,100))+
       labs(title='SNCA isoform usage',x=NULL,y='Isoform usage (%)',fill='IsoMatch transcript')+
       theme_classic(base_size=20)+
       theme(plot.title=element_text(size=20,face='bold',hjust=.5),
             axis.title.y=element_text(size=20),axis.text.y=element_text(size=20),
             axis.text.x=element_text(size=20,angle=45,hjust=1),
             legend.title=element_text(size=20),legend.text=element_text(size=13),
             legend.position='bottom',legend.key.size=grid::unit(.35,'cm'),
             plot.margin=margin(8,8,8,8))+
       guides(fill=guide_legend(ncol=2,byrow=TRUE))
     plot_save(pp+theme(legend.position='none'),file.path(gene,stem),w=4,h=4.75)
     grobs <- ggplot2::ggplotGrob(pp)
     idx <- which(grepl('^guide-box',grobs$layout$name))
     idx <- idx[!vapply(grobs$grobs[idx],inherits,logical(1),'zeroGrob')]
     if(length(idx)) {
       leg <- grobs$grobs[[idx[1L]]]
       leg_h <- max(3,ceiling(length(levels_used)/2)*.48+1)
       for(ext in c('pdf','png')) {
         dest <- file.path(gd,paste0(stem,'_LEGEND.',ext))
         if(ext=='pdf') grDevices::pdf(dest,width=9,height=leg_h)
         else grDevices::png(dest,width=9*DPI,height=leg_h*DPI,res=DPI)
         grid::grid.newpage();grid::grid.draw(leg);grDevices::dev.off()
       }
     } else warning('SNCA legend extraction failed for ',stem)
     fwrite(b,file.path(gd,paste0(stem,'_data.tsv')),sep='\t')
     logit('SNCA plot ',stem,': ',paste(ids,collapse=', '),
           '; denominator is ALL SNCA transcripts')
   }
   make_snca_stack(snca_ids,'08_SNCA_stacked_isoform_usage_4x4.75',include_other=TRUE)
   structure_ids <- r[transcript_id %in% tracks][order(abundance_rank),transcript_id]
   if(length(structure_ids)) {
     make_snca_stack(structure_ids,'09_SNCA_structure_isoforms_only_stacked_usage_4x4.75',include_other=FALSE)
   }
 }

 pages<-split(tracks,ceiling(seq_along(tracks)/MAX_TRACKS))
 for(k in seq_along(pages)){
  zz<-copy(e[transcript_id %in% pages[[k]]]);zz[,track:=match(transcript_id,rev(pages[[k]]))]
  lines<-zz[,.(xmin=min(vis_start),xmax=max(vis_end),track=track[1]),by=transcript_id]
  zz <- merge(zz, sig_class[gene_name==gene,.(transcript_id,structure_class)],by='transcript_id',all.x=TRUE,sort=FALSE)
  zz[is.na(structure_class),structure_class:='Primary / not significant']
  p<-ggplot()+geom_segment(data=lines,aes(x=xmin,xend=xmax,y=track,yend=track),linewidth=.5,color='grey45')+
   geom_rect(data=zz,aes(xmin=vis_start,xmax=vis_end,ymin=track-.3,ymax=track+.3,fill=structure_class),color='black',linewidth=.15)+
   scale_fill_manual(values=STRUCTURE_COLORS,drop=FALSE)+
   scale_y_continuous(breaks=seq_along(pages[[k]]),labels=rev(pages[[k]]),expand=expansion(add=.6))+
   labs(title=paste(gene,'exon structure atlas'),subtitle='Exons drawn to scale within shared blocks; introns compressed (NOT genomic scale)',x='Relative exon structure (introns compressed)',y=NULL,fill=NULL)+
   theme_minimal(base_size=BASE_FONT_SIZE)+theme(panel.grid.major.y=element_blank(),axis.text.y=element_text(size=20),legend.position='bottom')
  plot_save(p,file.path(gene,sprintf('04_exon_structure_atlas_page_%02d',k)),w=12,h=max(4.5,.45*length(pages[[k]])+2.5))
 }
 # Genomic coordinate plot, to preserve exact locus context for structural comparisons.
 for(k in seq_along(pages)){
  zz<-copy(exons[gene_name==gene & transcript_id %in% pages[[k]]]);zz[,track:=match(transcript_id,rev(pages[[k]]))]
  line<-zz[,.(xmin=min(start),xmax=max(end),track=track[1]),by=transcript_id]
  zz <- merge(zz, sig_class[gene_name==gene,.(transcript_id,structure_class)],by='transcript_id',all.x=TRUE,sort=FALSE)
  zz[is.na(structure_class),structure_class:='Primary / not significant']
  p<-ggplot()+geom_segment(data=line,aes(x=xmin,xend=xmax,y=track,yend=track),color='grey45')+
   geom_rect(data=zz,aes(xmin=start,xmax=end,ymin=track-.3,ymax=track+.3,fill=structure_class),color='black',linewidth=.15)+
   scale_fill_manual(values=STRUCTURE_COLORS,drop=FALSE)+
   scale_y_continuous(breaks=seq_along(pages[[k]]),labels=rev(pages[[k]]))+
   scale_x_continuous(labels=scales::label_comma())+
   labs(title=paste(gene,'exon structures | genomic scale'),subtitle='True genomic coordinates; exon widths may appear very small',x='Genomic coordinate (bp)',y=NULL,fill=NULL)+
   theme_minimal(base_size=BASE_FONT_SIZE)+theme(panel.grid.major.y=element_blank(),legend.position='bottom')
  plot_save(p,file.path(gene,sprintf('05_genomic_structure_page_%02d',k)),w=12,h=max(4.5,.45*length(pages[[k]])+2.5))
 }
}
logit('DONE: ',OUT)
logit('NOTE: GTF-only structural plots do not establish splice novelty, CDS changes, or UTR differences versus GENCODE.')
logit('NOTE: very large shrunken LFCs in low-abundance transcripts warrant raw-count and detection checks.')
