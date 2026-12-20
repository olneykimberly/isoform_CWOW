# ============================================================================
# CWOW | SQANTI3 (with_sr) PRE-MERGE QUALITY CONTROL | 276 samples | Posit Workbench
# ============================================================================
# PURPOSE
#   Summarize rescued SQANTI3 classification files (run with short-read
#   support, "with_sr") before IsoMatch merging. Each sample-level transcript
#   model is counted as an observation, NOT as a unique merged IsoMatch
#   transcript. Uses ONLY *.sqanti3_with_sr_rescued_classification.txt files.
#
# INPUTS
#   1. CWOW cohort metadata, n=276 (defines the cohort, group and sex)
#   2. Per-sample SQANTI3 with_sr rescued classification files
#   3. Shared plotting style: scripts/cwow_plot_functions.R
#
# OUTPUT DIRECTORY: OUT (set below)
# TABLES (.tsv)
#   sample_metadata_276.tsv                 Sample IDs, group, sex
#   group_sex_sample_counts.tsv             Group-by-sex sample counts
#   missing_rescued_classifications.tsv     Missing with_sr files (if any)
#   sample_QC.tsv                           Transcript and FL support per sample
#   sample_structural_categories.tsv        Categories per sample
#   sample_transcript_length_summary.tsv    Length statistics (if available)
#   sample_quality_metrics.tsv              Available SQANTI3 quality metrics
#   group_structural_categories.tsv         Group-level category counts/percent
#   cohort_structural_categories.tsv        Cohort-level category counts/percent
#   group_yield_summary.tsv                 Per-group yield summary
#   cohort_category_pie_percentages.tsv     Pie-chart category counts/percent
#   group_sex_structural_categories.tsv     Group-by-sex category counts 
#   SQANTI3_filter_stage_file_inventory.tsv with_sr initial/filtered/rescued file presence
#   premerge_sample_summaries.rds           Cache of per-sample summaries
#
# FIGURES (small single-panel .pdf; draft legend text under each)
#   sample_category_proportions
#       Structural category proportions of with_sr rescued transcript models
#       per individual (n=276), before IsoMatch; ordered by yield within
#       group.
#   group_category_composition
#       Category composition of pooled sample-level transcript observations
#       per group (not unique cohort isoforms).
#   group_category_counts
#       Absolute transcript observations per group; group sizes differ.
#   group_sample_yield
#       Transcript observations and FL-read support per individual; each point
#       is one individual.
#   group_category_composition_FL_weighted
#       Group category composition weighted by aggregated FL-read support.
#   group_sample_category_distributions
#       Within-individual category fractions by group.
#   group_transcript_lengths
#       Per-individual median transcript length by category.
#   group_quality_indicators
#       Fraction of transcript models with canonical junctions, all junctions
#       short-read supported, CAGE peak, or polyA motif.
#   group_sex_category_composition
#       Category composition by group, split by sex.
#   cohort_category_counts
#       Category totals summed over 276 individuals; shared structures counted
#       once per individual.
#   cohort_category_pie_transcripts
#       Cohort category percentages of transcript observations.
#   cohort_category_pie_FL
#       Cohort category percentages weighted by FL-read support.
#
# Source directly in RStudio/Posit Workbench. No command-line arguments.
# Figures are small single-panel PDFs for multi-panel assembly: no subtitles,
# no figure/table numbers. Text under each figure above is draft legend text.
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

# --- User settings -----------------------------------------------------------
ROOT <- here::here()   # repository root (contains isoform_CWOW.Rproj)
PREMERGE_DIR <- file.path(ROOT, 'results/02_grandcanyon_discovery/grandcanyon_results')
METADATA <- file.path(ROOT, 'metadata/CWOW_full_long_read_cohort_n276.csv')
OUT <- file.path(ROOT, 'results/03_premerge_qc/03a_premerge_SQANTI3_QC_with_sr_n276')
EXPECTED_SAMPLES <- 276L
N_LABEL <- paste(EXPECTED_SAMPLES, 'samples')
# If TRUE, plot sex-by-disease facets as well.
MAKE_SEX_STRATIFIED <- TRUE
# Reading 276 classification files is slow. If TRUE, reuse the cached
# per-sample summaries when the input files are unchanged.
REUSE_CACHE <- TRUE

# Shared colors, group labels, theme and save_plot()
font_size <- 8
dpi <- 300
source(file.path(ROOT, 'scripts/cwow_plot_functions.R'))

stopifnot(file.exists(METADATA), dir.exists(PREMERGE_DIR))
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
save_table <- function(x, name) fwrite(x, file.path(OUT, name), sep='\t', na='NA')

# Display names for SQANTI3 quality metrics
QUALITY_LABELS <- c(
  canonical_splice           = 'Canonical junctions (multi-exonic)',
  SR_all_junctions_supported = 'All junctions short-read supported',
  CAGE_peak_support          = 'Within CAGE peak',
  polyA_evidence             = 'PolyA motif detected',
  polyA_site_within_50nt     = 'PolyA site within 50 nt'
)

# --- Cohort metadata (defines the 276-sample cohort) ------------------------
meta <- fread(METADATA, showProgress=FALSE)
need <- c('Study-Subject-ID','group','Gender')
if(!all(need %in% names(meta))) stop('Metadata missing columns: ',
                                      paste(setdiff(need,names(meta)),collapse=', '))
meta[,sample_id:=trimws(as.character(`Study-Subject-ID`))]
meta[,sample_id:=ifelse(grepl('^CWOW_',sample_id),sample_id,paste0('CWOW_',sample_id))]
meta[,sex:=toupper(trimws(as.character(Gender)))]
meta[sex %in% c('F','FEMALE','XX'),sex:='Female']
meta[sex %in% c('M','MALE','XY'),sex:='Male']
if(anyDuplicated(meta$sample_id)) stop('Duplicate metadata sample IDs.')
if(nrow(meta)!=EXPECTED_SAMPLES) stop('Metadata has ',nrow(meta),
  ' samples; expected ',EXPECTED_SAMPLES,'.')
if(any(!meta$sex %in% c('Female','Male'))) stop('Unexpected or missing sex values.')
cohort_ids <- meta$sample_id
# Display labels: Control, AD(AT), LBD(S), LBD(AS), LBD(ATS)
meta[,group:=as_group_factor(group)]
meta[,sex:=factor(sex,levels=c('Female','Male'))]
meta <- meta[,.(sample_id,group,sex)]
save_table(meta,'sample_metadata_276.tsv')
save_table(meta[,.(n_samples=.N),by=.(group,sex)][order(group,sex)],'group_sex_sample_counts.tsv')

# --- Locate with_sr rescued classifications ---------------------------------
message('Finding SQANTI3 with_sr rescued classifications...')
paths <- list.files(PREMERGE_DIR,pattern='\\.sqanti3_with_sr_rescued_classification\\.txt(\\.gz)?$',
                    recursive=TRUE,full.names=TRUE)
ids <- sub('\\.sqanti3_with_sr_rescued_classification\\.txt(\\.gz)?$','',basename(paths))
index <- data.table(sample_id=ids,path=paths)[sample_id %in% cohort_ids]
if(anyDuplicated(index$sample_id)) stop('Multiple rescued classifications for: ',
  paste(unique(index$sample_id[duplicated(index$sample_id)]),collapse=', '))
missing <- setdiff(cohort_ids,index$sample_id)
save_table(data.table(sample_id=missing),'missing_rescued_classifications.tsv')
if(length(missing)) stop('Missing with_sr rescued classifications for ',length(missing),
                        ' samples. See missing_rescued_classifications.tsv')
setorder(index,sample_id)
index[,mtime:=as.numeric(file.mtime(path))]

first_field <- function(header, candidates) {
  hit <- candidates[candidates %in% header]
  if(length(hit)) hit[1] else NA_character_
}
normalize_class <- function(x) {
  x <- tolower(trimws(as.character(x)))
  fcase(
    x %in% c('full-splice_match','full-splice match','fsm'), 'FSM',
    x %in% c('incomplete-splice_match','incomplete-splice match','ism'), 'ISM',
    x %in% c('novel_in_catalog','novel in catalog','nic'), 'NIC',
    x %in% c('novel_not_in_catalog','novel not in catalog','nnc'), 'NNC',
    grepl('fusion',x), 'Fusion',
    x %in% c('genic','genic_genomic','genic-genomic'), 'Genic',
    x %in% c('genic_intron','genic-intron'), 'Genic intron',
    grepl('antisense',x), 'Antisense',
    grepl('intergenic',x), 'Intergenic',
    grepl('more.*junction',x), 'More junctions',
    default='Other'
  )
}
truthy <- function(x) tolower(trimws(as.character(x))) %in% c('true','yes','y','1','within','supported')

# --- Process one sample at a time (or reuse cache) --------------------------
summarize_sample <- function(path, id) {
  header <- names(fread(path,nrows=0,showProgress=FALSE))
  if(!all(c('isoform','structural_category') %in% header))
    stop('SQANTI3 required columns missing in ',path)
  fl <- first_field(header,c('FL','FL.BioSample_1',grep('^FL\\.',header,value=TRUE)))
  len <- first_field(header,c('length','transcript_length'))
  junction <- first_field(header,c('all_canonical','canonical','non_canonical'))
  # Short-read junction coverage (with_sr only): min SR reads over all junctions.
  sr_cov <- first_field(header,c('min_cov'))
  cage <- first_field(header,c('within_CAGE_peak','within_CAGE','CAGE_peak'))
  polya <- first_field(header,c('polyA_motif','polyA_motif_found','polyA_dist','within_polyA_site'))
  selected <- unique(na.omit(c('isoform','structural_category',fl,len,junction,sr_cov,cage,polya)))
  d <- fread(path,select=selected,showProgress=FALSE)
  if(anyDuplicated(d$isoform)) warning('Duplicated isoform IDs: ',id)
  d[,category:=normalize_class(structural_category)]
  d[,FL_support:=if(!is.na(fl)) suppressWarnings(as.numeric(get(fl))) else NA_real_]
  if(any(d$FL_support < 0,na.rm=TRUE)) stop('Negative FL support: ',id)
  out <- list()
  out$sample <- data.table(sample_id=id,transcripts=nrow(d),
    total_FL_support=if(!is.na(fl)) sum(d$FL_support,na.rm=TRUE) else NA_real_,
    median_FL_per_transcript=if(!is.na(fl)) median(d$FL_support,na.rm=TRUE) else NA_real_)
  out$category <- d[,.(transcripts=.N,
    FL_support=if(!is.na(fl)) sum(FL_support,na.rm=TRUE) else NA_real_),by=category][,sample_id:=id][]
  if(!is.na(len)) {
    d[,tx_length:=suppressWarnings(as.numeric(get(len)))]
    out$length <- d[is.finite(tx_length) & tx_length>0,
      .(n=.N,median_length=median(tx_length),q25=as.numeric(quantile(tx_length,.25)),
        q75=as.numeric(quantile(tx_length,.75))),by=category][,sample_id:=id][]
  }
  q <- list()
  if(!is.na(junction)) {
    v <- as.character(d[[junction]])
    if(junction=='non_canonical') {
      numeric_v <- suppressWarnings(as.numeric(v))
      q[['canonical_splice']] <- if(all(is.na(numeric_v))) mean(!truthy(v),na.rm=TRUE)
                                 else mean(numeric_v==0,na.rm=TRUE)
    } else if(junction=='all_canonical') {
      # SQANTI3 codes this column as 'canonical' / 'non_canonical'; it is
      # empty for mono-exonic models, which are excluded (no junctions).
      v <- tolower(trimws(v)); v <- v[!is.na(v) & nzchar(v)]
      if(length(v)) q[['canonical_splice']] <- mean(v=='canonical')
    } else q[['canonical_splice']] <- mean(truthy(v),na.rm=TRUE)
  }
  if(!is.na(sr_cov)) {
    # Multi-exonic models only (mono-exonic have no junctions, min_cov = NA).
    cv <- suppressWarnings(as.numeric(d[[sr_cov]]))
    cv <- cv[!is.na(cv)]
    if(length(cv)) q[['SR_all_junctions_supported']] <- mean(cv>0)
  }
  if(!is.na(cage)) q[['CAGE_peak_support']] <- mean(truthy(d[[cage]]),na.rm=TRUE)
  if(!is.na(polya)) {
    v <- as.character(d[[polya]])
    if(polya=='polyA_dist') {
      nv <- suppressWarnings(as.numeric(v))
      q[['polyA_site_within_50nt']] <- mean(is.finite(nv)&abs(nv)<=50,na.rm=TRUE)
    } else q[['polyA_evidence']] <- mean(!is.na(v)&nzchar(v)&
      !tolower(v) %in% c('na','none','false','0'),na.rm=TRUE)
  }
  if(length(q)) out$quality <- data.table(sample_id=id,metric=names(q),fraction=unlist(q))
  out
}

cache_file <- file.path(OUT,'premerge_sample_summaries.rds')
cache <- if(REUSE_CACHE && file.exists(cache_file)) readRDS(cache_file) else NULL
# Bump CACHE_VERSION whenever summarize_sample() changes, to force a re-read.
CACHE_VERSION <- 2L
index_key <- function(x) paste(x$sample_id, x$path, x$mtime, sep='|')
cache_valid <- !is.null(cache) && identical(cache$version, CACHE_VERSION) &&
  identical(index_key(cache$index), index_key(index))
if(cache_valid) {
  message('Using cached per-sample summaries: ',cache_file)
  parts <- cache$parts
} else {
  parts <- vector('list',nrow(index))
  for(i in seq_len(nrow(index))) {
    parts[[i]] <- summarize_sample(index$path[i], index$sample_id[i])
    if(i %% 20L == 0L || i==nrow(index)) message('Processed ',i,'/',nrow(index),' samples')
  }
  saveRDS(list(version=CACHE_VERSION, index=index, parts=parts), cache_file)
}
collect <- function(name) rbindlist(lapply(parts, `[[`, name), fill=TRUE)

samples <- merge(collect('sample'),meta,by='sample_id',sort=FALSE)
cats <- merge(collect('category'),meta,by='sample_id',sort=FALSE)
lengths <- collect('length')
if(nrow(lengths)) lengths <- merge(lengths,meta,by='sample_id',sort=FALSE)
quality <- collect('quality')
if(nrow(quality)) quality <- merge(quality,meta,by='sample_id',sort=FALSE)
cats[,category:=factor(category,levels=category_levels)]
if(nrow(lengths)) lengths[,category:=factor(category,levels=category_levels)]
save_table(samples,'sample_QC.tsv')
save_table(cats,'sample_structural_categories.tsv')
if(nrow(lengths)) save_table(lengths,'sample_transcript_length_summary.tsv')
if(nrow(quality)) save_table(quality,'sample_quality_metrics.tsv')

# --- Summaries at sample, group and cohort levels ---------------------------
group_cat <- cats[,.(transcripts=sum(transcripts),
  FL_support=if(all(is.na(FL_support))) NA_real_ else sum(FL_support,na.rm=TRUE)),
  by=.(group,category)]
group_cat[,pct_transcripts:=100*transcripts/sum(transcripts),by=group]
group_cat[,pct_FL:=if(all(is.na(FL_support))) NA_real_ else 100*FL_support/sum(FL_support,na.rm=TRUE),by=group]
setorder(group_cat,group,category)
cohort_cat <- cats[,.(transcripts=sum(transcripts),
  FL_support=if(all(is.na(FL_support))) NA_real_ else sum(FL_support,na.rm=TRUE)),by=category]
cohort_cat[,pct_transcripts:=100*transcripts/sum(transcripts)]
cohort_cat[,pct_FL:=if(all(is.na(FL_support))) NA_real_ else 100*FL_support/sum(FL_support,na.rm=TRUE)]
setorder(cohort_cat,category)
group_yield <- samples[,.(n_samples=.N,median_transcripts=median(transcripts),
  mean_transcripts=mean(transcripts),median_FL=median(total_FL_support,na.rm=TRUE),
  total_transcript_observations=sum(transcripts),
  total_FL_support=sum(total_FL_support,na.rm=TRUE)),by=group][order(group)]
save_table(group_cat,'group_structural_categories.tsv')
save_table(cohort_cat,'cohort_structural_categories.tsv')
save_table(group_yield,'group_yield_summary.tsv')

# --- Figures -----------------------------------------------------------------
# Category proportions for every individual, ordered by group then yield.
setorder(samples,group,transcripts)
ordered_ids <- samples$sample_id
prop <- copy(cats)
prop[,proportion:=transcripts/sum(transcripts),by=sample_id]
prop[,sample_id:=factor(sample_id,levels=ordered_ids)]
p <- ggplot(prop,aes(sample_id,proportion,fill=category))+
  geom_col(width=1)+
  facet_grid(~group,scales='free_x',space='free_x')+
  scale_fill_category(name=NULL)+
  scale_y_continuous(labels=percent_format(),expand=expansion(mult=c(0,.01)))+
  labs(title='Structural categories per individual',
       x='Individual samples',y='Transcript models (%)')+
  guides(fill=guide_legend(nrow=2,byrow=TRUE))+
  theme_cwow()+theme_blank_x()+
  theme(panel.spacing.x=unit(1,'pt'),panel.grid.major.y=element_blank())
save_plot(p,'sample_category_proportions',width=7.2,height=2.6)

# Group-wise composition (100% stacked).
p <- ggplot(group_cat,aes(group,transcripts,fill=category))+
  geom_col(position='fill',width=.75)+
  scale_fill_category(name=NULL)+
  scale_y_continuous(labels=percent_format(accuracy=1),expand=expansion(mult=c(0,.02)))+
  labs(title='Structural categories by group',
       x=NULL,y='Transcript models (%)')+
  theme_cwow(legend_position='right')+theme_rotate_x()
save_plot(p,'group_category_composition',width=3.2,height=2.3)

# Group absolute counts (unequal group sizes are NOT normalized).
p <- ggplot(group_cat,aes(group,transcripts,fill=category))+
  geom_col(width=.75)+
  scale_fill_category(name=NULL)+
  scale_y_continuous(labels=label_comma(),expand=expansion(mult=c(0,.03)))+
  labs(title='Transcript observations by group',
       x=NULL,y='Rescued transcript observations')+
  theme_cwow(legend_position='right')+theme_rotate_x()
save_plot(p,'group_category_counts',width=3.2,height=2.3)

# Whole-cohort structural composition, count vs FL support.
cohort_long <- melt(copy(cohort_cat)[, transcripts := as.numeric(transcripts)],id.vars='category',
  measure.vars=c('transcripts','FL_support'),variable.name='measure',value.name='count')
cohort_long <- cohort_long[is.finite(count)]
cohort_long[,measure:=factor(measure,levels=c('transcripts','FL_support'),
                             labels=c('Transcript observations','Aggregated FL-read support'))]
p <- ggplot(cohort_long,aes(category,count,fill=category))+
  geom_col(width=.75)+
  facet_wrap(~measure,scales='free_y',ncol=2)+
  scale_fill_category()+
  scale_y_continuous(labels=label_comma(),expand=expansion(mult=c(0,.03)))+
  labs(title='Cohort structural categories',
       x=NULL,y='Count')+
  theme_cwow()+theme_rotate_x()+theme(legend.position='none')
save_plot(p,'cohort_category_counts',width=5,height=2.3)

# Pie charts from the same cohort summary (sample-level observations).
make_category_pie <- function(dt, value_col, title) {
  d <- data.table(category=as.character(dt$category), count=as.numeric(dt[[value_col]]))
  d <- d[is.finite(count) & count > 0]
  if (!nrow(d) || sum(d$count) <= 0) {
    warning('Skipping pie chart: no positive values for ', value_col)
    return(NULL)
  }
  d[, percent := 100 * count / sum(count)]
  d[, category := factor(category, levels=category_levels)]
  setorder(d, category)
  present <- as.character(d$category)
  legend_labels <- paste0(present, ' (', sprintf('%.1f%%', d$percent), ')')
  ggplot(d, aes(x=1, y=count, fill=category)) +
    geom_col(width=1, color='white', linewidth=0.25) +
    coord_polar(theta='y') +
    scale_fill_manual(values=category_colors, breaks=present, labels=legend_labels,
                      drop=TRUE, name=NULL) +
    xlim(0.5, 1.5) +
    labs(title=title) +
    theme_cwow(legend_position='right') +
    theme(axis.text=element_blank(), axis.ticks=element_blank(),
          axis.title=element_blank(), panel.grid=element_blank(),
          panel.border=element_blank())
}
p <- make_category_pie(cohort_cat,'transcripts','Transcript observations')
if (!is.null(p)) save_plot(p,'cohort_category_pie_transcripts',width=3,height=2)
p <- make_category_pie(cohort_cat,'FL_support','FL-read support')
if (!is.null(p)) save_plot(p,'cohort_category_pie_FL',width=3,height=2)
pie_summary <- melt(
  copy(cohort_cat)[, transcripts := as.numeric(transcripts)],
  id.vars='category', measure.vars=c('transcripts','FL_support'),
  variable.name='metric', value.name='count'
)
pie_summary[, percent := if (sum(count,na.rm=TRUE)>0)
  100 * count / sum(count,na.rm=TRUE) else NA_real_, by=metric]
save_table(pie_summary,'cohort_category_pie_percentages.tsv')

# Per-sample yield by group; avoids confounding by group size.
sample_long <- melt(copy(samples)[,transcripts:=as.numeric(transcripts)],id.vars=c('sample_id','group','sex'),
  measure.vars=c('transcripts','total_FL_support'),variable.name='measure',value.name='value')
sample_long[,measure:=factor(measure,levels=c('transcripts','total_FL_support'),
  labels=c('Transcript observations','Aggregated FL-read support'))]
p <- make_group_boxplot(sample_long,y='value',y_label='Count per sample',
  facet='measure',ncol=2,title='Transcript yield per individual')
save_plot(p,'group_sample_yield',width=5,height=2.3)

# FL-support-weighted group composition, only if FL is available.
if(any(is.finite(group_cat$FL_support)) && sum(group_cat$FL_support,na.rm=TRUE)>0) {
  p <- ggplot(group_cat[is.finite(FL_support)],aes(group,FL_support,fill=category))+
    geom_col(position='fill',width=.75)+
    scale_fill_category(name=NULL)+
    scale_y_continuous(labels=percent_format(accuracy=1),expand=expansion(mult=c(0,.02)))+
    labs(title='FL-read support by group',
         x=NULL,y='FL-read support (%)')+
    theme_cwow(legend_position='right')+theme_rotate_x()
  save_plot(p,'group_category_composition_FL_weighted',width=3.2,height=2.3)
}

# Within-sample category fractions by group.
p <- make_group_boxplot(prop,y='proportion',y_label='Within-sample fraction',
  facet='category',ncol=4,y_labels=percent_format(),
  title='Structural category fractions per individual',show_points=FALSE)+
  theme_rotate_x()
save_plot(p,'group_sample_category_distributions',width=7.2,height=5)

# Per-sample median transcript length by group and category.
if(nrow(lengths)) {
  p <- make_group_boxplot(lengths,y='median_length',y_label='Median transcript length (nt)',
    facet='category',ncol=4,title='Median transcript length by category',
    show_points=FALSE)+
    theme_rotate_x()
  save_plot(p,'group_transcript_lengths',width=7.2,height=5)
}

# Quality indicators by group, only for fields actually present.
if(nrow(quality)) {
  qplot_data <- quality[is.finite(fraction)&fraction>=0&fraction<=1]
  qplot_data[,metric:=factor(metric,levels=names(QUALITY_LABELS),labels=QUALITY_LABELS)]
  qplot_data <- qplot_data[!is.na(metric)]
  if(nrow(qplot_data)) {
    n_metrics <- uniqueN(qplot_data$metric)
    p <- make_group_boxplot(qplot_data,y='fraction',y_label='Fraction of transcript models',
      facet='metric',ncol=min(n_metrics,4),y_labels=percent_format(),
      title='SQANTI3 quality indicators')+
      theme_rotate_x()
    save_plot(p,'group_quality_indicators',width=min(7.2,1.8*min(n_metrics,4)),
              height=if(n_metrics>4) 4.2 else 2.3)
  }
}

# Optional sex-by-group structural composition.
if(MAKE_SEX_STRATIFIED) {
  sex_cat <- cats[,.(transcripts=sum(transcripts)),by=.(group,sex,category)]
  setorder(sex_cat,group,sex,category)
  save_table(sex_cat,'group_sex_structural_categories.tsv')
  p <- ggplot(sex_cat,aes(group,transcripts,fill=category))+
    geom_col(position='fill',width=.75)+
    facet_wrap(~sex,nrow=1)+
    scale_fill_category(name=NULL)+
    scale_y_continuous(labels=percent_format(),expand=expansion(mult=c(0,.02)))+
    labs(title='Structural categories by group and sex',
         x=NULL,y='Transcript models (%)')+
    theme_cwow(legend_position='right')+theme_rotate_x()
  save_plot(p,'group_sex_category_composition',width=5,height=2.4)
}

# --- Inventory of upstream SQANTI3 with_sr filtering stages -----------------
# Do not infer prefilter/filtered/rescued counts from rescued-only files.
all_class <- list.files(PREMERGE_DIR,pattern='classification\\.txt(\\.gz)?$',
                        recursive=TRUE,full.names=TRUE)
all_class <- all_class[grepl('sqanti3_with_sr',all_class)]
inv <- data.table(sample_id=cohort_ids)
for(stage in c('initial','rules_filtered','rescued')) {
  suffix <- switch(stage,initial='.sqanti3_with_sr_classification.txt',
                   rules_filtered='.sqanti3_with_sr_RulesFilter_classification.txt',
                   rescued='.sqanti3_with_sr_rescued_classification.txt')
  matches <- all_class[grepl(paste0(gsub('\\.','\\\\.',suffix),'(\\.gz)?$'),all_class)]
  found <- sub(paste0(gsub('\\.','\\\\.',suffix),'(\\.gz)?$'),'',basename(matches))
  inv[,(paste0('has_',stage)):=sample_id %in% found]
}
save_table(inv,'SQANTI3_filter_stage_file_inventory.tsv')
if(!all(unlist(inv[,-1]))) warning('Some samples lack a with_sr stage file; see SQANTI3_filter_stage_file_inventory.tsv')
message('DONE. Figures and tables saved to: ',OUT)
message('All results above are PRE-MERGE rescued sample-level SQANTI3 with_sr observations.')
message('Stage-specific filtering counts require actual initial and filtered classification files.')
