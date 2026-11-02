# 11 | CWOW candidate novel splicing event tests and figures
# Run interactively after script 10. Model uses gene-normalized transcript inclusion
# proxies; NOT junction-defined PSI. Candidate discovery != validated cryptic exon.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales)})
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
IN <- file.path(ROOT,'results/CWOW_cryptic_splicing_events')
OUT <- file.path(IN,'11_disease_models_figures')
FDR <- 0.05
MIN_GROUP_SAMPLES <- 3L
MIN_EVENT_SAMPLES <- 10L
MIN_VARIATION <- 1e-5
TOP_EVENTS_TO_PLOT <- 20L
HEATMAP_MAX_EVENTS <- 60L
BASE_SIZE <- 17
DPI <- 300
GROUPS <- c('CONTROL','AD','LBD_S','LBD_AS','LBD_ATS')
LABELS <- c(CONTROL='Control',AD='AD(AT)',LBD_S='LBD(S)',LBD_AS='LBD(AS)',LBD_ATS='LBD(ATS)')
COMPS <- list(AD_vs_CONTROL=c('AD','CONTROL'),LBD_S_vs_CONTROL=c('LBD_S','CONTROL'),
 LBD_AS_vs_CONTROL=c('LBD_AS','CONTROL'),LBD_ATS_vs_CONTROL=c('LBD_ATS','CONTROL'),
 LBD_S_vs_AD=c('LBD_S','AD'),LBD_AS_vs_AD=c('LBD_AS','AD'),
 LBD_ATS_vs_AD=c('LBD_ATS','AD'),LBD_AS_vs_LBD_S=c('LBD_AS','LBD_S'),
 LBD_ATS_vs_LBD_S=c('LBD_ATS','LBD_S'),LBD_ATS_vs_LBD_AS=c('LBD_ATS','LBD_AS'))
for (p in c('event_donor_usage.tsv.gz','candidate_event_structures.tsv.gz',
            'candidate_transcript_exons.tsv.gz','analysis_metadata.tsv'))
 if(!file.exists(file.path(IN,p))) stop('Missing discovery output: ',p)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
for(d in c('PSI_by_group','structures','heatmaps','tables'))
 dir.create(file.path(OUT,d),showWarnings=FALSE)
usage <- fread(file.path(IN,'event_donor_usage.tsv.gz'))
meta <- fread(file.path(IN,'analysis_metadata.tsv'))
structures <- fread(file.path(IN,'candidate_event_structures.tsv.gz'))
exons <- fread(file.path(IN,'candidate_transcript_exons.tsv.gz'))
meta[,`:=`(sample_id=as.character(sample_id),group=as.character(group))]
need <- c('Age_centered','RIN','run_pair','sex')
if(!all(need %in% names(meta))) stop('Missing covariates: ',paste(setdiff(need,names(meta)),collapse=', '))
usage <- merge(usage,meta[,c('sample_id',need),with=FALSE],by='sample_id',all.x=TRUE,sort=FALSE)
usage <- usage[informative==TRUE & total>0 & !is.na(usage)]
usage[,`:=`(group=as.character(group),run_pair=factor(run_pair),sex=factor(sex))]
# Independent per-pair quasibinomial models of event inclusion vs exclusion.
# Covariates are those used in the existing disease DTU model. The model
# is an exploratory count-weighted screen, not a beta-binomial validation.
fit_pair <- function(z,pair,nm) {
 x <- z[group %in% pair & is.finite(inclusion) & is.finite(exclusion)]
 if(nrow(x)<MIN_EVENT_SAMPLES || any(table(factor(x$group,levels=pair))<MIN_GROUP_SAMPLES)) return(NULL)
 if(diff(range(x$usage,na.rm=TRUE))<MIN_VARIATION) return(NULL)
 x[,group:=factor(group,levels=c(pair[2],pair[1]))]
 # A model matrix rank check prevents singular contrasts from being called significant.
 x <- x[complete.cases(x[,c('group',need),with=FALSE])]
 if(nrow(x)<MIN_EVENT_SAMPLES || any(table(x$group)<MIN_GROUP_SAMPLES)) return(NULL)
 x[,`:=`(run_pair=droplevels(run_pair),sex=droplevels(sex))]
 form <- cbind(inclusion,exclusion) ~ group + Age_centered + RIN + run_pair + sex
 mm <- tryCatch(model.matrix(form,x),error=function(e) NULL)
 if(is.null(mm)||qr(mm)$rank<ncol(mm)||nrow(mm)<=ncol(mm)+1L) return(NULL)
 f <- tryCatch(suppressWarnings(glm(form,data=x,family=quasibinomial())),error=function(e) NULL)
 if(is.null(f)||!isTRUE(f$converged)) return(NULL)
 co <- summary(f)$coefficients
 term <- paste0('group',pair[1]); if(!term %in% rownames(co)) return(NULL)
 pv <- co[term,'Pr(>|t|)']; if(!is.finite(pv)) return(NULL)
 mean_a <- mean(x[group==pair[1],usage]); mean_b <- mean(x[group==pair[2],usage])
 data.table(event_id=x$event_id[1],gene_id=x$gene_id[1],comparison=nm,
  group_a=pair[1],group_b=pair[2],n_samples=nrow(x),
  mean_usage_a=mean_a,mean_usage_b=mean_b,delta_usage=mean_a-mean_b,
  log_odds_coefficient=unname(co[term,'Estimate']),pvalue=pv,
  model='quasibinomial_gene_normalized_proxy')
}
message('Fitting disease comparisons for ',uniqueN(usage$event_id),' events...')
byevent <- split(usage,by='event_id',keep.by=TRUE)
allresults <- list()
for(nm in names(COMPS)) {
 message('Comparison: ',nm)
 out <- rbindlist(lapply(byevent,fit_pair,pair=COMPS[[nm]],nm=nm),fill=TRUE)
 if(nrow(out)) {
  out[,padj_BH:=p.adjust(pvalue,'BH')]
  out[,direction:=fifelse(padj_BH<FDR & delta_usage>0,'Increased',
                         fifelse(padj_BH<FDR & delta_usage<0,'Decreased','Not significant'))]
  fwrite(out,file.path(OUT,'tables',paste0(nm,'_event_results.tsv.gz')),sep='\t')
  allresults[[nm]] <- out
 }
}
# TDP43 optional: adjusted for disease group; skip if metadata absent or no usable status.
META_TDP <- file.path(ROOT,'results/QC_technical_RIN_normalization_CCA',
 'CWOW_n274_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv')
if(file.exists(META_TDP)) {
 tmd <- fread(META_TDP)
 if(all(c('sample_id','TDP.43') %in% names(tmd))) {
  status <- tmd[,.(sample_id=as.character(sample_id),TDP43=suppressWarnings(as.numeric(`TDP.43`)))]
  tdat <- merge(usage,status,by='sample_id',all.x=TRUE,sort=FALSE)
  tdat <- tdat[TDP43 %in% c(0,1)]
  if(nrow(tdat)) {
   tdat[,`:=`(TDP43=factor(TDP43,levels=c(0,1)),group=factor(group,levels=GROUPS))]
   fit_tdp <- function(x) {
    if(nrow(x)<MIN_EVENT_SAMPLES || any(table(factor(x$TDP43,levels=c(0,1)))<MIN_GROUP_SAMPLES)) return(NULL)
    if(diff(range(x$usage,na.rm=TRUE))<MIN_VARIATION) return(NULL)
    x[,`:=`(group=droplevels(group),run_pair=droplevels(run_pair),sex=droplevels(sex))]
    fm <- cbind(inclusion,exclusion) ~ TDP43 + group + Age_centered + RIN + run_pair + sex
    mm <- tryCatch(model.matrix(fm,x),error=function(e) NULL)
    if(is.null(mm)||qr(mm)$rank<ncol(mm)||nrow(mm)<=ncol(mm)+1L) return(NULL)
    fit <- tryCatch(suppressWarnings(glm(fm,data=x,family=quasibinomial())),error=function(e) NULL)
    if(is.null(fit)||!isTRUE(fit$converged)) return(NULL)
    cf <- summary(fit)$coefficients
    if(!'TDP431' %in% rownames(cf) || !is.finite(cf['TDP431','Pr(>|t|)'])) return(NULL)
    data.table(event_id=x$event_id[1],gene_id=x$gene_id[1],
      comparison='TDP43_positive_vs_negative',group_a='TDP43+',group_b='TDP43-',n_samples=nrow(x),
      mean_usage_a=mean(x[TDP43=='1',usage]),mean_usage_b=mean(x[TDP43=='0',usage]),
      delta_usage=mean(x[TDP43=='1',usage])-mean(x[TDP43=='0',usage]),
      log_odds_coefficient=cf['TDP431','Estimate'],pvalue=cf['TDP431','Pr(>|t|)'],
      model='quasibinomial_adjusted_for_disease_group')
   }
   tr <- rbindlist(lapply(split(tdat,by='event_id'),fit_tdp),fill=TRUE)
   if(nrow(tr)) {
    tr[,padj_BH:=p.adjust(pvalue,'BH')]
    tr[,direction:=fifelse(padj_BH<FDR & delta_usage>0,'Increased',
      fifelse(padj_BH<FDR & delta_usage<0,'Decreased','Not significant'))]
    fwrite(tr,file.path(OUT,'tables','TDP43_positive_vs_negative_event_results.tsv.gz'),sep='\t')
    allresults[['TDP43_positive_vs_negative']] <- tr
   }
  }
 }
}
if(!length(allresults)) stop('No models succeeded; inspect event filtering and covariate rank.')
results <- rbindlist(allresults,fill=TRUE)
fwrite(results,file.path(OUT,'tables','all_event_comparisons.tsv.gz'),sep='\t')
# Heatmap: significantly associated events ranked by smallest BH FDR.
sel <- results[padj_BH<FDR & comparison %in% names(COMPS)]
if(nrow(sel)) {
 best <- sel[,.(best_fdr=min(padj_BH)),by=event_id][order(best_fdr)]
 chosen <- head(best$event_id,HEATMAP_MAX_EVENTS)
 h <- CJ(event_id=chosen,comparison=names(COMPS))
 h <- merge(h,results[,.(event_id,comparison,delta_usage,padj_BH)],
            by=c('event_id','comparison'),all.x=TRUE)
 h[,plot_value:=fifelse(!is.na(padj_BH)&padj_BH<FDR,100*delta_usage,NA_real_)]
 h[,event_id:=factor(event_id,levels=rev(chosen))]
 h[,comparison:=factor(comparison,levels=names(COMPS))]
 p <- ggplot(h,aes(comparison,event_id,fill=plot_value))+
  geom_tile(color='white',linewidth=.3)+
  scale_fill_gradient2(low='#377EB8',mid='white',high='#E41A1C',midpoint=0,
                       na.value='grey93',name='Δ usage\n(percentage points)')+
  labs(title='Differential candidate event inclusion',
       subtitle='Significant exploratory event tests | gray = not significant or not tested',x=NULL,y=NULL)+
  theme_minimal(base_size=12)+theme(panel.grid=element_blank(),
  axis.text.x=element_text(angle=45,hjust=1),axis.text.y=element_text(size=7))
 ggsave(file.path(OUT,'heatmaps','candidate_event_delta_usage_heatmap.pdf'),p,
        width=13,height=max(7,length(chosen)*.19+2),limitsize=FALSE)
 ggsave(file.path(OUT,'heatmaps','candidate_event_delta_usage_heatmap.png'),p,
        width=13,height=max(7,length(chosen)*.19+2),dpi=DPI,limitsize=FALSE)
} else message('No BH-significant disease events: heatmap not generated; results tables retained.')
# Plot top events: individual donor points + group mean, with no fabricated PSI label.
priority <- results[comparison %in% names(COMPS)][order(padj_BH,pvalue)]
priority <- head(unique(priority$event_id),TOP_EVENTS_TO_PLOT)
for(id in priority) {
 z <- usage[event_id==id & group %in% GROUPS]
 z[,group:=factor(group,levels=GROUPS,labels=unname(LABELS[GROUPS]))]
 p <- ggplot(z,aes(group,100*usage))+
   geom_jitter(width=.13,height=0,alpha=.5,size=1.4)+
   stat_summary(fun=mean,geom='point',shape=18,size=4,color='#E41A1C')+
   scale_y_continuous(limits=c(0,100),breaks=seq(0,100,20))+
   labs(title=id,subtitle='Per-donor gene-normalized event inclusion proxy',
        x=NULL,y='Isoform-supported inclusion usage (%)')+
   theme_classic(base_size=BASE_SIZE)+theme(axis.text.x=element_text(angle=25,hjust=1))
 stem <- sprintf('%03d',match(id,priority))
 ggsave(file.path(OUT,'PSI_by_group',paste0(stem,'_inclusion.pdf')),p,width=10,height=6)
 ggsave(file.path(OUT,'PSI_by_group',paste0(stem,'_inclusion.png')),p,width=10,height=6,dpi=DPI)
}
# Structure diagrams for top candidate events. Transcript exon structures
# drawn for inclusion-supporting isoforms; not a complete reference comparison.
for(id in priority) {
 s <- unique(structures[event_id==id,.(feature_id,seqnames,start,end,strand)])
 z <- exons[feature_id %in% s$feature_id]
 if(!nrow(z)) next
 z[,feature_id:=factor(feature_id,levels=rev(unique(feature_id)))]
 p <- ggplot(z,aes(y=feature_id))+
  geom_segment(data=z[,.(xmin=min(start),xmax=max(end)),by=feature_id],
    aes(x=xmin,xend=xmax,y=feature_id,yend=feature_id),linewidth=.6,color='grey45')+
  geom_rect(aes(xmin=start,xmax=end,ymin=as.numeric(feature_id)-.22,
                ymax=as.numeric(feature_id)+.22),fill='#377EB8')+
  geom_rect(data=merge(z,s[,.(feature_id,start,end)],by=c('feature_id','start','end')),
    aes(xmin=start,xmax=end,ymin=as.numeric(feature_id)-.22,
        ymax=as.numeric(feature_id)+.22),fill='#E41A1C')+
  labs(title=id,subtitle='Red = candidate event exon; blue = other exons',
       x='Genomic position (hg38)',y=NULL)+theme_classic(base_size=12)
 stem <- sprintf('%03d',match(id,priority))
 h <- max(4,uniqueN(z$feature_id)*.35+2)
 ggsave(file.path(OUT,'structures',paste0(stem,'_structure.pdf')),p,width=12,height=h,limitsize=FALSE)
 ggsave(file.path(OUT,'structures',paste0(stem,'_structure.png')),p,width=12,height=h,dpi=DPI,limitsize=FALSE)
}
message('DONE: ',OUT)
message('Interpretation: novel structural CANDIDATES; inclusion proxy is not validated junction PSI.')
