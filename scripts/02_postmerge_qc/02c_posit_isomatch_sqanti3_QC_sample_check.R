# ============================================================================
# CWOW FL audit: sample and disease-group plots
# Source directly in Posit Workbench. Does not modify audit or DTE inputs.
# Mapped FL = SQANTI3 (with_sr) full-length support successfully assigned to merged IDs.
# Run after 02b_IsoMatch_SQANTI3_FLNC_match.R.
# ============================================================================

# USER SETTINGS --------------------------------------------------------------
source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
AUDIT_DIR <- file.path(RESULTS_DIR, paste0('QC_IsoMatch_FL_reconciliation_', RUN_TAG))
INPUT <- file.path(AUDIT_DIR, 'sample_reconciliation.tsv')
OUT <- file.path(AUDIT_DIR, 'Sample_Reconciliation_Figures')
# ---------------------------------------------------------------------------
# Plot style (theme_cwow, group colors, save_plot) comes from cwow_plot_functions.R;
# figures are small vector PDFs.

dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
if (!file.exists(INPUT)) stop('Missing audit results: ',INPUT)

log_file <- file.path(OUT, paste0('sample_reconciliation_plots_',format(Sys.time(),'%Y%m%d_%H%M%S'),'.log'))
log_con <- file(log_file,'wt')
log_msg <- function(...) {
  z <- paste0(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),' | ',paste0(...,collapse=''))
  cat(z,'\n'); cat(z,'\n',file=log_con); flush(log_con)
}

tryCatch({
  d <- fread(INPUT)
  needed <- c('sample_id','source_total_FL','source_unmapped_FL',
              'mapped_expected_FL','observed_total_FL')
  if (!all(needed %in% names(d))) stop('Missing columns: ',paste(setdiff(needed,names(d)),collapse=', '))
  if (anyDuplicated(d$sample_id)) stop('Duplicate sample_id in reconciliation file')
  if (!setequal(d$sample_id, EXPECTED_SAMPLE_IDS))
    stop('Reconciliation samples (n = ',nrow(d),') differ from the ',EXPECTED_SAMPLES,
         '-sample merge manifest; re-run 02b')
  # Sample IDs end in the disease group, e.g. CWOW_NA00118-LBD-AS -> LBD(AS)
  d[, group := as_group_factor(sub('^CWOW_[^-]+-','',sample_id))]
  d[, mapped_FL := as.numeric(mapped_expected_FL)]
  d[, unmapped_FL := as.numeric(source_unmapped_FL)]
  d[, mapping_pct := fifelse(source_total_FL>0,
                             100*mapped_FL/source_total_FL,NA_real_)]
  d[, reconciliation_pct := fifelse(mapped_FL>0,
                                   100*observed_total_FL/mapped_FL,NA_real_)]
  if (any(!is.finite(d$mapped_FL))) stop('Nonfinite mapped FL counts')
  setorder(d,group,-mapped_FL,sample_id)
  d[, sample_order := seq_len(.N)]
  d[, within_group_order := seq_len(.N),by=group]
  fwrite(d,file.path(OUT,'sample_reconciliation_with_groups.tsv'),sep='\t')
  summary <- d[,.(n_samples=.N,
                  total_mapped_FL=sum(mapped_FL),
                  median_mapped_FL=median(mapped_FL),
                  mean_mapped_FL=mean(mapped_FL),
                  min_mapped_FL=min(mapped_FL),
                  max_mapped_FL=max(mapped_FL),
                  median_mapping_pct=median(mapping_pct,na.rm=TRUE)),by=group]
  fwrite(summary,file.path(OUT,'mapped_FL_by_disease_group_summary.tsv'),sep='\t')
  log_msg('Read ',nrow(d),' samples; group counts: ',
          paste(paste(summary$group,summary$n_samples,sep='='),collapse=', '))

  fmt <- label_comma(accuracy=1)
  save_logged <- function(p, stem, width, height) {
    save_plot(p, stem, width=width, height=height, out_dir=OUT)
    log_msg('Saved: ', file.path(OUT, paste0(stem,'.pdf')))
  }

  # 1. All samples; ordered by disease group and descending mapped FL within group.
  p1 <- ggplot(d,aes(x=factor(sample_order),y=mapped_FL,fill=group))+
    geom_col(width=1)+scale_fill_group(name=NULL)+
    facet_grid(~group,scales='free_x',space='free_x')+
    scale_y_continuous(labels=fmt,expand=expansion(mult=c(0,.05)))+
    labs(title='Mapped FL support per individual',x=paste0('Individual samples (n = ',nrow(d),')'),
         y='Mapped SQANTI3 FL')+
    theme_cwow()+theme_blank_x()+
    theme(legend.position='none',panel.spacing.x=unit(1,'pt'))
  save_logged(p1,'Figure_01_Mapped_FL_All_Samples_Bar',7.2,2.3)

  # 2. Group boxplots with sample points.
  p2 <- make_group_boxplot(d,y='mapped_FL',y_label='Mapped SQANTI3 FL',y_labels=fmt,
                           title='Mapped FL support by group')+theme_rotate_x()
  save_logged(p2,'Figure_02_Mapped_FL_Group_Boxplot',3.2,2.3)

  # 3. Sample bars faceted by group; shared y-axis for between-group comparison.
  p3 <- ggplot(d,aes(x=within_group_order,y=mapped_FL,fill=group))+
    geom_col(width=.92)+scale_fill_group()+
    facet_wrap(~group,ncol=1,scales='free_x')+
    scale_y_continuous(labels=fmt,expand=expansion(mult=c(0,.06)))+
    labs(title='Mapped FL support per individual, by group',
         x='Individual samples (sorted within group)',y='Mapped SQANTI3 FL')+
    theme_cwow()+theme_blank_x()+theme(legend.position='none')
  save_logged(p3,'Figure_03_Mapped_FL_Sample_Bars_Faceted',7.2,5)

  # 4. Diagnostic: percentage of source FL mapped to merged IDs
  #    (mapped expected FL / total source FL; not observed-vs-expected agreement).
  p4 <- make_group_boxplot(d,y='mapping_pct',y_label='Source FL mapped (%)',
                           y_labels=function(z) paste0(z,'%'),
                           title='SQANTI3 FL mapped to IsoMatch IDs')+theme_rotate_x()
  save_logged(p4,'Figure_04_Mapping_Percentage_Group_Boxplot',3.2,2.3)

  # 5. Diagnostic: observed vs expected FL; dashed line = perfect agreement.
  p5 <- ggplot(d,aes(x=mapped_FL,y=observed_total_FL,color=group))+
    geom_abline(slope=1,intercept=0,linetype='dashed',color='grey50',linewidth=line_width)+
    geom_point(size=point_size,alpha=point_alpha)+
    scale_color_group(name=NULL)+
    scale_x_continuous(labels=fmt)+scale_y_continuous(labels=fmt)+
    coord_equal()+
    labs(title='FL reconciliation across samples',
         x='Expected mapped SQANTI3 FL',y='Observed IsoMatch FL')+
    theme_cwow(legend_position='right')
  save_logged(p5,'Figure_05_Expected_vs_Observed_FL',3.5,2.5)

  log_msg('SUCCESS: all plots and summaries saved to ',OUT)
},error=function(e){log_msg('ERROR: ',conditionMessage(e));stop(e)},
finally={close(log_con)})
