# 06 | DRIMSeq DTU poster heatmap and directional UpSet plots matching DTE style.
# Run interactively AFTER 05_DRIMSeq_Annotate_GENCODE.R.
# No refitting. TDP43 is not required.
# Direction is descriptive: mean donor-level isoform usage in disease minus Control.
# IMPORTANT: DRIMSeq gene-level FDR is primary; transcript BH is exploratory (not stageR).
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(grid);library(gridExtra)})
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
DTU <- file.path(ROOT,'results/DTU_DRIMSeq_pairwise_prop01_gene5_samples10')
ANNOT <- file.path(DTU,'GENCODE_annotated')
OUT <- file.path(DTU,'06_poster_DTU_heatmap_UpSet')
COUNTS_RDS <- file.path(DTU,'DTU_filtered_counts_prop01_gene5_samples10.rds')
METADATA <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_174918/disease_model_metadata.tsv')
FDR <- 0.05
# Require significant gene AND significant transcript, to avoid treating exploratory
# transcript BH as a standalone confirmatory test. Switch to FALSE for exploratory
# transcript-BH-only figures (explicitly label those figures exploratory).
REQUIRE_GENE_FDR <- TRUE
WIDTH_IN <- 8.5; HEIGHT_IN <- 5.5; BASE_SIZE <- 20; DPI <- 300
MAX_INTERSECTIONS <- 12L
UP_COLOR <- '#E41A1C'; DOWN_COLOR <- '#377EB8'
COMPS <- c('AD_vs_CONTROL','LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL')
LABELS <- setNames(c('AD(AT)','LBD(S)','LBD(AS)','LBD(ATS)'),COMPS)
GROUPS <- c('AD','LBD_S','LBD_AS','LBD_ATS')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
logmsg <- function(...) message(paste0(...,collapse=''))
save_plot <- function(p,stem) {
  ggsave(file.path(OUT,paste0(stem,'.pdf')),plot=p,width=WIDTH_IN,height=HEIGHT_IN,units='in',bg='white',limitsize=FALSE)
  ggsave(file.path(OUT,paste0(stem,'.png')),plot=p,width=WIDTH_IN,height=HEIGHT_IN,units='in',dpi=DPI,bg='white',limitsize=FALSE)
}
if(!file.exists(COUNTS_RDS)) stop('Missing filtered counts: ',COUNTS_RDS)
if(!file.exists(METADATA)) stop('Missing disease model metadata: ',METADATA)
md <- fread(METADATA)
if(!all(c('sample_id','group')%in%names(md))) stop('Metadata needs sample_id and group')
if(anyDuplicated(md$sample_id)) stop('Duplicate sample IDs in metadata')
logmsg('Loading filtered counts: ',COUNTS_RDS)
wide <- as.data.table(readRDS(COUNTS_RDS))
stopifnot(all(c('gene_id','feature_id')%in%names(wide)))
samples <- intersect(as.character(md$sample_id),names(wide))
if(!length(samples) || length(samples)!=nrow(md)) stop('Sample IDs do not fully match filtered count checkpoint')
md <- md[match(samples,sample_id)]
if(!all(c('CONTROL',GROUPS)%in%unique(md$group))) stop('Missing required disease groups in metadata')
if(anyDuplicated(wide$feature_id)) stop('Duplicate transcripts in filtered counts')
# Compute within-gene fractions per donor, then average per disease group.
# Gene denominators use ALL retained isoforms from this filtered checkpoint.
logmsg('Calculating donor-level within-gene usage')
mat <- as.matrix(wide[,..samples]);storage.mode(mat)<-'double'
if(any(!is.finite(mat)) || any(mat<0)) stop('Invalid counts')
gi <- match(wide$gene_id,unique(wide$gene_id))
gtot <- rowsum(mat,group=gi,reorder=TRUE)
den <- gtot[gi,,drop=FALSE]
usage <- mat / ifelse(den>0,den,NA_real_)
rm(mat,gtot,den);invisible(gc())
means <- lapply(c('CONTROL',GROUPS),function(gr) {
  ix <- which(md$group==gr)
  if(!length(ix)) stop('No samples in group: ',gr)
  v <- rowMeans(usage[,ix,drop=FALSE],na.rm=TRUE)
  v[is.nan(v)] <- NA_real_
  v
})
names(means) <- c('CONTROL',GROUPS)
usage_table <- data.table(feature_id=wide$feature_id,gene_id=wide$gene_id)
for(gr in names(means)) usage_table[,(paste0('mean_usage_',gr)):=means[[gr]]]
fwrite(usage_table,file.path(OUT,'mean_donor_isoform_usage_by_group.tsv.gz'),sep='\t')
rm(usage,means,wide);invisible(gc())
# Join DRIMSeq gene and transcript results for each contrast.
sets <- list(Up=setNames(vector('list',4),COMPS),Down=setNames(vector('list',4),COMPS))
counts <- list(); annotated <- list(); qc <- list()
for(k in seq_along(COMPS)) {
  cmp <- COMPS[k]; gr <- GROUPS[k]
  tf <- file.path(ANNOT,cmp,'DTU_transcript_results_GENCODE.tsv.gz')
  gf <- file.path(ANNOT,cmp,'DTU_gene_results_GENCODE.tsv.gz')
  sf <- file.path(DTU,cmp,'DTU_summary.tsv')
  if(!file.exists(tf)||!file.exists(gf)) stop('Missing annotated DRIMSeq output for ',cmp,'; run script 05')
  tx <- fread(tf); gene <- fread(gf)
  if(!all(c('feature_id','gene_id','padj')%in%names(tx))) stop('Missing transcript fields: ',cmp)
  if(!all(c('gene_id','padj')%in%names(gene))) stop('Missing gene fields: ',cmp)
  if(anyDuplicated(tx$feature_id) || anyDuplicated(gene$gene_id)) stop('Duplicate IDs: ',cmp)
  setnames(gene,'padj','gene_padj')
  z <- merge(tx,gene[,.(gene_id,gene_padj)],by='gene_id',all.x=TRUE,sort=FALSE)
  z <- merge(z,usage_table,by=c('feature_id','gene_id'),all.x=TRUE,sort=FALSE)
  z[,usage_delta:=get(paste0('mean_usage_',gr))-mean_usage_CONTROL]
  z[,direction:=fifelse(is.finite(usage_delta)&usage_delta>0,'Up',
                        fifelse(is.finite(usage_delta)&usage_delta<0,'Down','Unresolved'))]
  z[,sig_transcript:=is.finite(padj)&padj<FDR]
  z[,sig_gene:=is.finite(gene_padj)&gene_padj<FDR]
  z[,selected:=sig_transcript & (!REQUIRE_GENE_FDR | sig_gene) & direction!='Unresolved']
  for(d in c('Up','Down')) {
    ids <- unique(z[selected==TRUE & direction==d,feature_id])
    sets[[d]][[cmp]] <- ids
    counts[[paste(cmp,d)]] <- data.table(comparison=cmp,disease=unname(LABELS[cmp]),direction=d,n_DTU=length(ids))
  }
  z[,comparison:=cmp]
  fwrite(z,file.path(OUT,paste0(cmp,'_DTU_direction_annotation.tsv.gz')),sep='\t')
  qc[[cmp]] <- data.table(comparison=cmp,n_transcript_BH=sum(z$sig_transcript),
    n_gene_BH=sum(z$sig_gene),n_selected=sum(z$selected),
    n_significant_unresolved_direction=sum(z$sig_transcript & !is.finite(z$usage_delta)))
  if(file.exists(sf)) {
    ss <- fread(sf)
    if('fit_method'%in%names(ss) && any(ss$fit_method=='exploratory_batch_precision'))
      warning(cmp,': exploratory batch-precision fallback; not equivalent to full-cohort DRIMSeq')
    if('results_complete'%in%names(ss) && any(toupper(as.character(ss$results_complete))=='FALSE'))
      warning(cmp,': some genes not tested; do not interpret missing tests as nonsignificant')
  }
  logmsg(cmp,' | Up=',length(sets$Up[[cmp]]),' Down=',length(sets$Down[[cmp]]))
}
fwrite(rbindlist(qc),file.path(OUT,'DRIMSeq_significance_QC.tsv'),sep='\t')
counts <- rbindlist(counts)
fwrite(counts,file.path(OUT,'disease_vs_control_up_down_counts.tsv'),sep='\t')
# DTE-matched red/blue tile heatmap.
counts[,disease:=factor(disease,levels=unname(LABELS))]
counts[,direction:=factor(direction,levels=c('Down','Up'))]
counts[,label_color:=ifelse(n_DTU>1500,'white','black')]
heat <- ggplot(counts,aes(x=direction,y=disease,fill=direction,alpha=n_DTU))+
  geom_tile(color='white',linewidth=1.5)+
  geom_text(data=counts,aes(x=direction,y=disease,label=scales::comma(n_DTU),color=label_color),
            inherit.aes=FALSE,size=BASE_SIZE/ggplot2::.pt,fontface='bold',show.legend=FALSE)+
  scale_fill_manual(values=c(Down=DOWN_COLOR,Up=UP_COLOR))+
  scale_alpha_continuous(range=c(.35,1))+
  scale_color_identity(guide='none')+
  scale_y_discrete(limits=rev(unname(LABELS)),expand=c(0,0))+
  scale_x_discrete(expand=c(0,0))+
  labs(x=NULL,y=NULL,title='Differential transcript usage',
       subtitle=if(REQUIRE_GENE_FDR) 'Disease versus Control | DRIMSeq gene + transcript BH FDR < 0.05' else
         'Disease versus Control | exploratory transcript BH FDR < 0.05')+
  theme_minimal(base_size=BASE_SIZE)+
  theme(panel.grid=element_blank(),axis.text=element_text(size=BASE_SIZE,color='black'),
        plot.title=element_text(size=BASE_SIZE,face='bold'),
        plot.subtitle=element_text(size=BASE_SIZE*.64),legend.position='none',
        plot.margin=margin(10,12,10,12))
save_plot(heat,'01_disease_vs_control_DTU_up_down_heatmap')
# DTE-matched UpSet: exact 4-group intersection patterns, not inclusive overlaps.
# Plot bar/membership matrix with shared gtable widths (avoids blank/clipped figures).
save_upset <- function(intersections,matrix_dt,stem,title,subtitle,bar_color) {
  if(!nrow(intersections)) {
    p<-ggplot()+annotate('text',x=0,y=0,label='No qualifying DTU intersections',size=6)+
      xlim(-1,1)+ylim(-1,1)+theme_void()+ggtitle(title)
    save_plot(p,stem);return(invisible(NULL))
  }
  n_all<-nrow(intersections)
  pdt<-copy(intersections[seq_len(min(n_all,MAX_INTERSECTIONS))])
  pdt[,x:=seq_len(.N)]
  m<-merge(matrix_dt[pattern%in%pdt$pattern],pdt[,.(pattern,x)],by='pattern',sort=FALSE)
  m[,y:=match(disease,rev(unname(LABELS)))]
  connectors<-m[present==TRUE,.(ymin=min(y),ymax=max(y)),by=x]
  n<-nrow(pdt)
  xs<-scale_x_continuous(limits=c(.5,n+.5),breaks=NULL,expand=c(0,0))
  pbar<-ggplot(pdt,aes(x=x,y=n_DTU))+
    geom_col(fill=bar_color,width=.65)+
    geom_text(aes(label=scales::comma(n_DTU)),vjust=-.25,size=BASE_SIZE/ggplot2::.pt)+xs+
    scale_y_continuous(limits=c(0,NA),expand=expansion(mult=c(.1,.24)),
      breaks=function(lims) unique(c(0,pretty(c(0,lims[2]),n=4))),labels=scales::comma)+
    labs(x=NULL,y='Shared DTUs',title=title,subtitle=subtitle)+
    theme_minimal(base_size=BASE_SIZE)+
    theme(panel.grid.major.x=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank(),
      plot.title=element_text(face='bold',size=BASE_SIZE),plot.subtitle=element_text(size=BASE_SIZE*.65),
      axis.title.y=element_text(size=BASE_SIZE*.72),axis.text.y=element_text(size=BASE_SIZE*.67),
      plot.margin=margin(12,20,10,20))
  pmatrix<-ggplot(m,aes(x=x,y=y))+
    geom_segment(data=connectors,aes(x=x,xend=x,y=ymin,yend=ymax),inherit.aes=FALSE,
      color='#555555',linewidth=1)+
    geom_point(aes(color=state_color),size=4.1)+scale_color_identity(guide='none')+xs+
    scale_y_continuous(breaks=seq_along(LABELS),labels=rev(unname(LABELS)),
      limits=c(.5,length(LABELS)+.5),expand=c(0,0))+
    labs(x=NULL,y=NULL)+theme_minimal(base_size=BASE_SIZE)+
    theme(panel.grid=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank(),
      axis.text.y=element_text(size=BASE_SIZE*.83,color='black'),plot.margin=margin(0,20,12,20))
  g1<-ggplotGrob(pbar);g2<-ggplotGrob(pmatrix)
  cw<-grid::unit.pmax(g1$widths,g2$widths)
  g1$widths<-cw;g2$widths<-cw
  save_plot(gridExtra::arrangeGrob(g1,g2,ncol=1,heights=c(3,2.1)),stem)
  logmsg('Saved ',stem,' (top ',n,' of ',n_all,' intersections)')
}
all_ids<-sort(unique(unlist(sets,recursive=TRUE,use.names=FALSE)))
state<-data.table(feature_id=all_ids)
for(cmp in COMPS) state[,(cmp):=fifelse(feature_id%in%sets$Up[[cmp]],1L,
                                         fifelse(feature_id%in%sets$Down[[cmp]],-1L,0L))]
fwrite(state,file.path(OUT,'all_significant_transcript_direction_states.tsv.gz'),sep='\t')
make_direction <- function(d) {
  s<-sets[[d]];universe<-sort(unique(unlist(s,use.names=FALSE)))
  membership<-data.table(feature_id=universe)
  for(cmp in COMPS) membership[,(cmp):=as.integer(feature_id%in%s[[cmp]])]
  if(nrow(membership)) {
    membership[,pattern:=do.call(paste0,.SD),.SDcols=COMPS]
    inter<-membership[,.(n_DTU=.N),by=pattern][order(-n_DTU,pattern)]
  } else inter<-data.table(pattern=character(),n_DTU=integer())
  fwrite(membership,file.path(OUT,paste0('UpSet_',tolower(d),'_transcript_membership.tsv.gz')),sep='\t')
  fwrite(inter,file.path(OUT,paste0('UpSet_',tolower(d),'_exact_intersections.tsv')),sep='\t')
  matrix_dt<-if(nrow(inter)) rbindlist(lapply(inter$pattern,function(p) {
    bits<-as.integer(strsplit(p,'',fixed=TRUE)[[1]])
    data.table(pattern=p,disease=unname(LABELS),present=bits==1L,
      state_color=ifelse(bits==1L,if(d=='Up')UP_COLOR else DOWN_COLOR,'#D9D9D9'))
  })) else data.table(pattern=character(),disease=character(),present=logical(),state_color=character())
  save_upset(inter,matrix_dt,paste0(if(d=='Up')'02' else '03','_disease_vs_control_UpSet_',tolower(d)),
    paste0(if(d=='Up')'Increased' else 'Decreased',' transcript usage'),
    'Disease vs Control | exact transcript intersections',if(d=='Up')UP_COLOR else DOWN_COLOR)
}
make_direction('Up');make_direction('Down')
# Opposite directions: transcripts significantly Up in >=1 group and Down in >=1 other.
mixed<-copy(state)
if(nrow(mixed)) {
  mixed[,mixed:=rowSums(.SD==1L)>0 & rowSums(.SD== -1L)>0,.SDcols=COMPS]
  mixed<-mixed[mixed==TRUE]
}
fwrite(mixed,file.path(OUT,'UpSet_opposite_direction_transcript_membership.tsv.gz'),sep='\t')
if(nrow(mixed)) {
  mixed[,pattern:=do.call(paste0,lapply(.SD,function(v) fifelse(v==1L,'+',fifelse(v== -1L,'-','0')))),.SDcols=COMPS]
  inter<-mixed[,.(n_DTU=.N),by=pattern][order(-n_DTU,pattern)]
  mat<-rbindlist(lapply(inter$pattern,function(p) {
    bits<-strsplit(p,'',fixed=TRUE)[[1]]
    data.table(pattern=p,disease=unname(LABELS),present=bits!='0',
      state_color=fifelse(bits=='+',UP_COLOR,fifelse(bits=='-',DOWN_COLOR,'#D9D9D9')))
  }))
} else {
  inter<-data.table(pattern=character(),n_DTU=integer())
  mat<-data.table(pattern=character(),disease=character(),present=logical(),state_color=character())
}
fwrite(inter,file.path(OUT,'UpSet_opposite_direction_exact_intersections.tsv'),sep='\t')
save_upset(inter,mat,'04_disease_vs_control_UpSet_opposite_directions',
  'Opposite-direction transcript usage',
  'Red = increased; blue = decreased; gray = not significant | exact intersections','#666666')
logmsg('DONE: ',OUT)
