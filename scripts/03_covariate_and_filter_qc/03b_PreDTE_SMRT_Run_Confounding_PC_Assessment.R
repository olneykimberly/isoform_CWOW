# =============================================================================
# CWOW | SMRT sequencing-run confounding and expression-PC associations
# Position: after 03a_PreDTE_covariate_assessment.R;
#           BEFORE selecting covariates for pairwise DESeq2 DTE.
# Directly source in Posit Workbench. Read-only inputs; no DTE rerun.
# INPUTS: 03a outputs for the with_sr (n = 276) cohort: augmented DTE metadata,
#         sample PCA scores, SMRT sample membership.
# OUTPUTS: TSV diagnostics, small PDF figures (cwow_plot_functions.R style),
#          interpretation checklist.
# IMPORTANT: 2 RGIDs per biological donor are NOT independent samples.
#           'run_pair' is a sample-level composite technical descriptor;
#           it is NOT proof of an independent sequencing batch effect.
# =============================================================================
# Shared paths, cohort (EXPECTED_SAMPLE_IDS), colors, theme_cwow() and save_plot()
source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
QC_DIR <- file.path(RESULTS_DIR,paste0('QC_technical_RIN_normalization_CCA_',RUN_TAG))
METADATA <- file.path(QC_DIR,paste0('CWOW_n',EXPECTED_SAMPLES,'_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv'))
PCA_FILE <- file.path(QC_DIR,'sample_PCA_scores_and_metadata.tsv')
MEMBERSHIP_FILE <- file.path(QC_DIR,'SMRTcell_sample_membership.tsv')
OUT <- file.path(QC_DIR,'SMRT_run_confounding_PC_assessment')
N_PCS <- 10L
MIN_SAMPLES_PER_RUN_PAIR <- 3L # reporting flag; do not discard small batches
for(f in c(METADATA,PCA_FILE,MEMBERSHIP_FILE)) if(!file.exists(f)) stop('Missing input (run 03a first): ',f)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
write_tab <- function(x,name) fwrite(as.data.table(x),file.path(OUT,name),sep='\t',na='NA')
fmt <- function(x) ifelse(is.na(x),'NA',formatC(x,format='fg',digits=3))
message('Loading existing sample-level QC metadata and expression PCs...')
md <- fread(METADATA,check.names=FALSE)
pc <- fread(PCA_FILE,check.names=FALSE)
member <- fread(MEMBERSHIP_FILE,check.names=FALSE)
needed <- c('sample_id','group','sex','Age','RIN','rgid_1','rgid_2','all_smrt_labels','all_pacbio_runs')
if(!all(needed %in% names(md))) stop('Missing metadata columns: ',paste(setdiff(needed,names(md)),collapse=', '))
if(!all(c('sample_id','smrt_label') %in% names(member))) stop('Membership table needs sample_id and smrt_label')
if(!'sample_id' %in% names(pc)) stop('PCA table needs sample_id')
if(anyDuplicated(md$sample_id)||anyDuplicated(pc$sample_id)) stop('Duplicate sample_id in metadata/PCA')
pcs <- paste0('PC',seq_len(N_PCS))
if(!all(pcs %in% names(pc))) stop('PCA scores missing: ',paste(setdiff(pcs,names(pc)),collapse=', '))
# Use authoritative augmented metadata fields, not similarly named PCA-file fields.
score <- merge(md,pc[,c('sample_id',pcs),with=FALSE],by='sample_id',all.x=TRUE,sort=FALSE)
if(anyNA(score$PC1)) stop('PCA scores absent for some samples; rerun 03a on the matching samples')
if(!setequal(score$sample_id,EXPECTED_SAMPLE_IDS)) stop('03a metadata samples (n = ',nrow(score),
  ') differ from the ',EXPECTED_SAMPLES,'-sample merge manifest; rerun 03a')
score[,group:=as_group_factor(group)]
score[,sex:=factor(as.character(sex))]
score[,Age:=suppressWarnings(as.numeric(Age))]
score[,RIN:=suppressWarnings(as.numeric(RIN))]
score[,Age_centered:=Age-mean(Age,na.rm=TRUE)]
# Run pairs are sorted from the two read-group-derived run IDs already in the metadata.
clean_pair <- function(x) {
  if(is.na(x)||!nzchar(trimws(x))) return(NA_character_)
  paste(sort(unique(trimws(strsplit(x,';',fixed=TRUE)[[1]]))),collapse=';')
}
score[,run_pair:=vapply(as.character(all_pacbio_runs),clean_pair,character(1))]
score[,smrt_pair:=vapply(as.character(all_smrt_labels),clean_pair,character(1))]
score[,run_pair:=factor(run_pair)]
score[,smrt_pair:=factor(smrt_pair)]
# Full run-pair IDs are too long for axis labels; plots show short codes (RP01...)
run_key <- data.table(run_pair=levels(score$run_pair))[,run_pair_code:=sprintf('RP%02d',.I)]
run_key <- merge(run_key,score[,.(n_samples=.N),by=run_pair],by='run_pair',sort=FALSE)
write_tab(run_key,'00_run_pair_code_key.tsv')
run_code_labels <- setNames(run_key$run_pair_code,run_key$run_pair)
write_tab(score[,c('sample_id','NPID','NPID_group','group','sex','Age','Age_centered','RIN',
                    'rgid_1','rgid_2','all_smrt_labels','all_pacbio_runs','run_pair',pcs),with=FALSE],
          '01_sample_run_pair_and_PCA.tsv')
# Validation: exactly two read groups, and run membership is not expanded to pseudo-replicates.
score[,n_rgids:=as.integer(!is.na(rgid_1)&nzchar(rgid_1)) + as.integer(!is.na(rgid_2)&nzchar(rgid_2))]
write_tab(score[,.(sample_id,NPID,group,rgid_1,rgid_2,n_rgids,run_pair,smrt_pair)],
          '02_run_membership_validation.tsv')
if(any(score$n_rgids!=2L)) warning('Some samples lack two RGIDs; inspect 02_run_membership_validation.tsv')
# Composite run-pair distribution across disease groups.
run_ct <- dcast(score[,.(n=.N),by=.(run_pair,group)],run_pair~group,value.var='n',fill=0)
write_tab(run_ct,'03_run_pair_by_group_counts.tsv')
run_n <- score[,.(n_samples=.N,n_groups=uniqueN(group),
                   groups=paste(sort(unique(as.character(group))),collapse=';')),
               by=run_pair][order(n_samples)]
run_n[,small_batch:=n_samples<MIN_SAMPLES_PER_RUN_PAIR]
write_tab(run_n,'04_run_pair_sample_sizes.tsv')
# Multi-membership: one sample can appear in multiple SMRT labels; use for descriptive QC only.
member <- unique(member[,.(sample_id=as.character(sample_id),smrt_label=as.character(smrt_label))])
member <- merge(member,score[,.(sample_id,group)],by='sample_id',all.x=TRUE)
write_tab(member[,.(n_samples=uniqueN(sample_id)),by=.(smrt_label,group)],
          '05_SMRT_label_by_group_membership_long.tsv')
# Chi-squared is descriptive; sparse contingency cells make asymptotic p unreliable.
ct <- table(score$group,score$run_pair)
chisq <- suppressWarnings(chisq.test(ct,simulate.p.value=TRUE,B=9999))
cramer_v <- sqrt(unname(sum((ct-chisq$expected)^2/chisq$expected))/
                   (sum(ct)*min(nrow(ct)-1,ncol(ct)-1)))
write_tab(data.table(test='Group vs run_pair; Monte Carlo chi-square',n=sum(ct),
                     statistic=unname(chisq$statistic),p_value=chisq$p.value,
                     cramers_v=cramer_v,n_groups=nrow(ct),n_run_pairs=ncol(ct)),
          '06_group_run_pair_confounding_test.tsv')
write_tab(as.data.table(as.table(ct)),'07_group_run_pair_contingency_long.tsv')
plot_counts <- as.data.table(as.table(ct));setnames(plot_counts,c('group','run_pair','N'))
# One observation per donor; two RGIDs retained in metadata
plot_counts[,group:=factor(group,levels=rev(levels(score$group)))]
p <- ggplot(plot_counts,aes(x=run_pair,y=group,fill=N))+geom_tile(color='white',linewidth=.3)+
  geom_text(aes(label=ifelse(N>0,N,'')),size=(font_size-2)/.pt)+
  scale_fill_gradient(low='white',high=group_colors[['CONTROL']])+
  scale_x_discrete(labels=run_code_labels)+
  theme_cwow(legend_position='right')+theme_rotate_x(90)+theme(panel.grid=element_blank())+
  labs(title='Donors per group and sequencing run pair',x='Run pair (see 00_run_pair_code_key.tsv)',y=NULL)
save_plot(p,'Figure_01_group_by_run_pair_heatmap',width=7.2,height=2.3)
p <- ggplot(score,aes(run_pair,fill=group))+geom_bar(position='fill',width=.8)+
  scale_fill_group(name=NULL)+scale_y_continuous(labels=percent_format(),expand=expansion(mult=c(0,.01)))+
  scale_x_discrete(labels=run_code_labels)+
  theme_cwow(legend_position='right')+theme_rotate_x(90)+
  labs(title='Group composition within run pairs',x='Run pair (see 00_run_pair_code_key.tsv)',y='Donors (%)')
save_plot(p,'Figure_02_group_composition_by_run_pair',width=7.2,height=2.3)
# Model estimability and confounding: compare covariate models on the SAME complete cases.
cc <- score[complete.cases(score[,.(group,sex,Age_centered,RIN,run_pair)])]
if(nrow(cc)<30) stop('Too few complete cases for age/sex/RIN/run-pair models')
cc[,run_pair:=droplevels(run_pair)];cc[,group:=droplevels(group)];cc[,sex:=droplevels(sex)]
forms <- list(
  baseline=~sex+Age_centered+RIN,
  disease=~sex+Age_centered+RIN+group,
  run_only=~sex+Age_centered+RIN+run_pair,
  disease_and_run=~sex+Age_centered+RIN+group+run_pair
)
model_diag <- rbindlist(lapply(names(forms),function(nm){
  mm <- model.matrix(forms[[nm]],as.data.frame(cc))
  q <- qr(mm)
  data.table(model=nm,n_samples=nrow(mm),n_columns=ncol(mm),rank=q$rank,
             residual_df=nrow(mm)-q$rank,full_rank=q$rank==ncol(mm),
             aliased_columns=if(q$rank<ncol(mm))paste(colnames(mm)[q$pivot[(q$rank+1):ncol(mm)]],collapse=';') else '',
             condition_number=tryCatch(kappa(mm),error=function(e)NA_real_))
}),fill=TRUE)
write_tab(model_diag,'08_DESeq2_design_rank_and_estimability.tsv')
# Is run_pair distinguishable from group? Incremental model rank tells us how many
# estimable dimensions each term contributes after accounting for the other.
rank_of <- function(f) qr(model.matrix(f,as.data.frame(cc)))$rank
increment <- data.table(n_complete=nrow(cc),
  group_df_after_run=rank_of(forms$disease_and_run)-rank_of(forms$run_only),
  run_df_after_group=rank_of(forms$disease_and_run)-rank_of(forms$disease),
  n_group_levels=nlevels(cc$group),n_run_pair_levels=nlevels(cc$run_pair),
  n_sex_levels=nlevels(cc$sex))
write_tab(increment,'09_incremental_rank_group_and_run.tsv')
if(!model_diag[model=='disease_and_run',full_rank]) {
  warning('Combined disease + run-pair design is rank deficient: DO NOT use it unchanged in DESeq2')
}
# Formal association of run pair with PC1-PC10 after controlling group, sex,
# centered age and RIN. Nested-model F tests are exploratory and unadjusted
# for transcript-level inference. No assumption that each RGID is a donor.
assoc <- rbindlist(lapply(pcs,function(axis){
  d <- cc[is.finite(get(axis))]
  if(nrow(d)<30)return(NULL)
  fit0 <- lm(reformulate(c('sex','Age_centered','RIN','group'),response=axis),data=d)
  fit1 <- lm(reformulate(c('sex','Age_centered','RIN','group','run_pair'),response=axis),data=d)
  fit2 <- lm(reformulate(c('sex','Age_centered','RIN','run_pair'),response=axis),data=d)
  an_run <- anova(fit0,fit1);an_group <- anova(fit2,fit1)
  r20 <- summary(fit0)$r.squared;r21 <- summary(fit1)$r.squared
  data.table(PC=axis,n=nrow(d),R2_without_run=r20,R2_with_run=r21,
             delta_R2_run=r21-r20,
             run_df=an_run$Df[2],run_F=an_run$F[2],run_p=an_run$`Pr(>F)`[2],
             group_df=an_group$Df[2],group_F=an_group$F[2],group_p=an_group$`Pr(>F)`[2])
}),fill=TRUE)
if(!nrow(assoc))stop('No expression PC association results')
assoc[,run_p_BH:=p.adjust(run_p,method='BH')]
assoc[,group_p_BH:=p.adjust(group_p,method='BH')]
write_tab(assoc,'10_PC1_10_run_and_group_partial_F_tests.tsv')
plot_a <- melt(assoc[,.(PC,delta_R2_run)],id.vars='PC',variable.name='metric',value.name='delta_R2')
# Nested linear models adjusting for disease group, sex, centered age, and RIN
plot_a[,PC:=factor(PC,levels=pcs)]
p <- ggplot(plot_a,aes(x=PC,y=delta_R2))+geom_col(width=.7,fill='#4F83B6')+
  geom_text(data=assoc,aes(x=PC,y=delta_R2_run,label=paste0('FDR=',fmt(run_p_BH))),
            inherit.aes=FALSE,angle=90,hjust=-.1,size=(font_size-2)/.pt)+
  # Headroom for the rotated FDR labels above the tallest bar
  scale_y_continuous(expand=expansion(mult=c(0,.6)))+
  theme_cwow()+theme_rotate_x()+
  labs(title='PC variance added by run pair',x='Expression PC',y='Change in R-squared')
save_plot(p,'Figure_03_PC1_10_incremental_run_R2',width=3.5,height=2.5)
# PCA plots use run pairs as a descriptive legend; groups use the fixed palette.
for(v in c('run_pair','group')) {
  p <- ggplot(score,aes(PC1,PC2,color=.data[[v]]))+geom_point(size=point_size,alpha=point_alpha)+
    theme_cwow(legend_position='right')+labs(title=paste('Expression PCA by',sub('_',' ',v)),
    x='PC1',y='PC2',color=NULL)
  if(v=='group')p<-p+scale_color_group()
  # Many run pairs: legend would dwarf the panel
  if(v=='run_pair' && nlevels(droplevels(score$run_pair))>12) p<-p+theme(legend.position='none')
  save_plot(p,paste0('Figure_04_PCA_',v),width=3.5,height=2.5)
}
# Quantify overlap of run-pair design with each disease group. No automatic
# batch selection: full-rank alone is not proof of a scientifically useful batch.
write_tab(cc[,.(n=.N,median_RIN=median(RIN,na.rm=TRUE),mean_age=mean(Age,na.rm=TRUE)),
             by=.(run_pair,group)][order(run_pair,group)],'11_run_pair_group_age_RIN.tsv')
notes <- c(
  paste('Total metadata donors:',nrow(score)),
  paste('Complete-case donors:',nrow(cc)),
  paste('Unique run-pair categories:',nlevels(cc$run_pair)),
  paste('Cramers V (group vs run pair):',fmt(cramer_v)),
  paste('Monte Carlo association p:',fmt(chisq$p.value)),
  paste('Combined DESeq2 design full rank:',model_diag[model=='disease_and_run',full_rank]),
  paste('Run dimensions after disease:',increment$run_df_after_group),
  paste('Disease dimensions after run:',increment$group_df_after_run),
  'INTERPRETATION: run-pair association with PCs does not prove a causal batch effect.',
  'Do not add two RGIDs as separate donor-level rows; each donor contributes one expression profile.',
  'Run pairs with few donors and groups represented in only one run require careful review.',
  'If group and run are perfectly confounded, no fixed-effects model can separate them.',
  'The primary DTE decision requires balancing estimability, effect size, power, and known experimental processing.'
)
writeLines(notes,file.path(OUT,'12_analysis_summary_and_cautions.txt'))
message('Complete. Results: ',OUT)
