# Oarfish quantification: incremental filtering sensitivity, two references.
# Source in Posit Workbench; no command-line arguments.
# No DESeq2 fits. Only finished, readable quant files are included.
# Cohort: the with_sr (n = 276) merge manifest. IsoMatch quant files must be
# newer than the current merged GTF: ISOMT IDs are reused between merges but
# denote different transcripts, so quants against an older merge are excluded.
# Paths, cohort and plot style come from cwow_plot_functions.R. With CWOW_BUILD set,
# the quants are the build's (sex-matched candidate indexes) and the whitelist is
# the candidate's transcripts (OARFISH_TRANSCRIPT_MAP); see cwow_plot_functions.R.

# ----------------------------- USER SETTINGS -----------------------------
source(here::here('scripts', 'cwow_plot_functions.R'))
MODERATE_MAP <- OARFISH_TRANSCRIPT_MAP  # step 04 moderate set; in a build, the 07 candidate
OUT <- file.path(DTE_DTU_DIR, paste0('09a_Oarfish_Filter_Sensitivity_', RUN_TAG))
QUANT_REFERENCES <- setNames(c(OARFISH_ISOMATCH_REF, OARFISH_GENCODE_REF),
                             c(OARFISH_ISOMATCH_LABEL, 'GENCODE_v38'))
COUNT_THRESHOLDS <- c(1, 2, 5, 10, 15, 20, 25)
SAMPLE_THRESHOLDS <- c(1, 2, 5, 10, 15, 20, 25)
# Counts are estimated Oarfish read counts, not IsoMatch FL counts.
# Run on partial samples now, rerun later as more samples finish.
RESUME <- TRUE
SAVE_CHECKPOINT_EVERY <- 1L
# Set to TRUE only if you deliberately want to discard all checkpoints.
REBUILD_CHECKPOINTS <- FALSE
# -------------------------------------------------------------------------

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(OUT, paste0('Oarfish_filter_', format(Sys.time(), '%Y%m%d_%H%M%S'), '.log'))
con <- file(LOG, 'wt')
log_msg <- function(...) {
  x <- paste0(format(Sys.time(), '%Y-%m-%d %H:%M:%S'), ' | ', paste0(..., collapse = ''))
  cat(x, '\n'); cat(x, '\n', file = con); flush(con)
}

# Oarfish versions may differ in column labels. Require an explicit count column.
read_quant <- function(path) {
  header <- names(fread(path, nrows=0, check.names=FALSE, showProgress=FALSE))
  id_candidates <- c('name','Name','target_id','target','transcript_id','transcript','tname')
  count_candidates <- c('num_reads','NumReads','numReads','est_counts','est_count',
                        'estimated_counts','estimated_count','count','counts','read_count')
  id <- intersect(id_candidates, header)[1]
  cnt <- intersect(count_candidates, header)[1]
  if (is.na(id) || is.na(cnt)) {
    stop('Unrecognized Oarfish quantification header for ', path, ': ',
         paste(header, collapse=', '), '. Need transcript ID and estimated count columns.')
  }
  q <- fread(path, select=c(id,cnt), check.names=FALSE, showProgress=FALSE)
  setnames(q, c(id,cnt), c('transcript_id','estimated_count'))
  q[, transcript_id := as.character(transcript_id)]
  q[, estimated_count := suppressWarnings(as.numeric(estimated_count))]
  if (anyNA(q$transcript_id) || anyDuplicated(q$transcript_id)) stop('Invalid/duplicate transcript IDs: ', path)
  if (anyNA(q$estimated_count) || any(!is.finite(q$estimated_count)) || any(q$estimated_count < 0))
    stop('Invalid estimated counts: ', path)
  q
}

# Quant paths and the stale-merge check come from oarfish_quant_manifest()
# in cwow_plot_functions.R.
find_quant <- function() {
  if (!EXPECTED_SAMPLES) stop('No merged samples: merge manifest missing (', MANIFEST, ')')
  log_msg('Looking up Oarfish quant files for ', EXPECTED_SAMPLES, ' merged samples')
  tab <- rbindlist(lapply(names(QUANT_REFERENCES), function(k)
    oarfish_quant_manifest(QUANT_REFERENCES[[k]])[, reference := k]))
  tab[, mtime := as.numeric(modified)]
  tab[, group := as.character(as_group_factor(sub('^CWOW_[^-]+-', '', sample_id)))]
  fwrite(tab, file.path(OUT, 'discovered_quant_files.tsv'), sep='\t')
  st <- tab[, .N, by=.(reference, status)]
  log_msg('Quant file status: ', paste(st$reference, st$status, st$N, sep=':', collapse='; '))
  if (tab[reference == OARFISH_ISOMATCH_LABEL, any(status == 'older_than_current_merged_GTF')])
    log_msg('WARNING IsoMatch quants older than ', OARFISH_REFERENCE_FILE,
            ' were made against a previous merge and are EXCLUDED; re-run Oarfish against the current merge.')
  tab[status == 'ok']
}

plot_outputs <- function(dt, ref_dir, reference, n_samples) {
  dt[, count_threshold := factor(count_threshold, levels=COUNT_THRESHOLDS)]
  dt[, sample_threshold := factor(sample_threshold, levels=SAMPLE_THRESHOLDS)]
  ref_label <- sub('_', ' ', reference)
  # Retained transcripts for each threshold pair; n = usable samples in the title
  p1 <- ggplot(dt, aes(x=sample_threshold, y=count_threshold, fill=n_retained)) +
    geom_tile(color='white', linewidth=0.3) +
    geom_text(aes(label=label_comma()(n_retained), color=n_retained < 200000),
              size=(font_size-2.5)/.pt) +
    scale_color_manual(values=c('TRUE'='white','FALSE'='black'), guide='none') +
    scale_fill_viridis_c(option='C', labels=label_comma(), name='Retained') +
    labs(title=paste0(ref_label, ': filter sensitivity (n = ', n_samples, ')'),
         x='Minimum samples', y='Minimum estimated counts') +
    theme_cwow(legend_position='right') + theme(panel.grid=element_blank())
  p2 <- ggplot(dt, aes(x=as.numeric(as.character(sample_threshold)), y=n_retained,
                       color=count_threshold, group=count_threshold)) +
    geom_line(linewidth=line_width) + geom_point(size=point_size) +
    scale_x_continuous(breaks=SAMPLE_THRESHOLDS) +
    scale_y_continuous(labels=label_comma()) +
    scale_color_viridis_d(option='C', end=.9) +
    labs(title=paste0(ref_label, ': transcripts retained'),
         x='Minimum samples', y='Transcripts retained', color='Min counts') +
    theme_cwow(legend_position='right')
  p3 <- ggplot(dt, aes(x=as.numeric(as.character(sample_threshold)), y=pct_retained,
                       color=count_threshold, group=count_threshold)) +
    geom_line(linewidth=line_width) + geom_point(size=point_size) +
    scale_x_continuous(breaks=SAMPLE_THRESHOLDS) +
    scale_color_viridis_d(option='C', end=.9) +
    labs(title=paste0(ref_label, ': transcripts retained (%)'),
         x='Minimum samples', y='% of reference transcripts', color='Min counts') +
    theme_cwow(legend_position='right')
  save_plot(p1, '01_Heatmap_retained_transcripts', width=4, height=3, out_dir=ref_dir)
  save_plot(p2, '02_Retention_curves', width=3.5, height=2.5, out_dir=ref_dir)
  save_plot(p3, '03_Percent_retained', width=3.5, height=2.5, out_dir=ref_dir)
}

run_reference <- function(manifest, reference, whitelist=NULL) {
  tab <- manifest[manifest$reference == reference]
  if (!nrow(tab)) { log_msg('No finished samples for ', reference); return(invisible(NULL)) }
  ref_dir <- file.path(OUT, reference)
  dir.create(ref_dir, recursive=TRUE, showWarnings=FALSE)
  cp_path <- file.path(ref_dir, 'prevalence_checkpoint.rds')
  if (REBUILD_CHECKPOINTS && file.exists(cp_path)) unlink(cp_path)
  # A whitelist is mandatory for the IsoMatch confidence-filtered analysis.
  if (identical(reference, OARFISH_ISOMATCH_LABEL) && is.null(whitelist)) stop('Moderate whitelist missing')
  state <- NULL
  if (RESUME && file.exists(cp_path)) {
    state <- readRDS(cp_path)
    if (!identical(state$reference,reference) || !identical(state$thresholds,COUNT_THRESHOLDS) ||
        !identical(state$whitelist_digest, if(is.null(whitelist)) NA_character_ else paste(length(whitelist),whitelist[1],tail(whitelist,1),sep='|')))
      stop('Checkpoint settings/reference changed for ', reference, '. Set REBUILD_CHECKPOINTS=TRUE.')
    log_msg('Resuming ', reference, ' with ', length(state$processed), ' processed samples')
  }
  # Establish reference ID universe from whitelist or first completed quant file.
  if (is.null(state)) {
    if (is.null(whitelist)) {
      q <- read_quant(tab$path[1]); universe <- q$transcript_id; rm(q)
    } else universe <- whitelist
    state <- list(reference=reference, thresholds=COUNT_THRESHOLDS,
                  whitelist_digest=if(is.null(whitelist)) NA_character_ else paste(length(whitelist),whitelist[1],tail(whitelist,1),sep='|'),
                  universe=universe, prevalence=matrix(0L,nrow=length(universe),ncol=length(COUNT_THRESHOLDS)),
                  processed=character(), per_sample=list(), per_sample_bins=list(), excluded=list())
    colnames(state$prevalence) <- as.character(COUNT_THRESHOLDS)
    rm(universe)
  }
  universe <- state$universe
  # Do not silently accept quant file modifications for already processed samples.
  current_keys <- paste(tab$sample_id, tab$size, tab$mtime, sep='|')
  done_samples <- sub('\\|.*$', '', state$processed)
  for (s in done_samples) {
    key <- current_keys[match(s,tab$sample_id)]
    old <- state$processed[match(s,done_samples)]
    if (is.na(key) || !identical(key,old)) stop('Previously processed quant file changed/disappeared: ', s,
                                                '. Set REBUILD_CHECKPOINTS=TRUE to recompute.')
  }
  for (i in seq_len(nrow(tab))) {
    s <- tab$sample_id[i]; key <- current_keys[i]
    if (s %in% done_samples) next
    log_msg(reference, ' | ', s, ' | sample ', i, '/', nrow(tab))
    # Failed/incomplete files are skipped, not counted as zero-expression samples.
    q <- tryCatch(read_quant(tab$path[i]), error=function(e) {
      log_msg('SKIP unreadable/incomplete ', s, ': ', conditionMessage(e)); NULL
    })
    if (is.null(q)) next
    if (is.null(whitelist)) {
      if (identical(q$transcript_id,universe)) {
        vals <- q$estimated_count
      } else {
        idx <- match(universe,q$transcript_id)
        if (anyNA(idx) || length(q$transcript_id)!=length(universe)) {
          log_msg('SKIP ', s, ': reference transcript IDs do not match established universe')
          rm(q); gc(FALSE); next
        }
        vals <- q$estimated_count[idx]
      }
    } else {
      idx <- match(universe,q$transcript_id)
      vals <- numeric(length(universe))
      found <- !is.na(idx)
      vals[found] <- q$estimated_count[idx[found]]
      # Absent transcript IDs count as zero only when the quant file is otherwise complete.
      if (mean(found) < 0.95) {
        log_msg('SKIP ', s, ': only ',round(100*mean(found),2),'% of moderate IDs present; inspect ID naming')
        rm(q,idx,vals,found); gc(FALSE); next
      }
      rm(idx,found)
    }
    for (j in seq_along(COUNT_THRESHOLDS)) {
      state$prevalence[,j] <- state$prevalence[,j] + as.integer(vals >= COUNT_THRESHOLDS[j])
    }
    state$per_sample_bins[[s]] <- data.table(sample_id=s, reference=reference,
        bin=c('0','(0,1)','[1,2)','[2,5)','[5,10)','[10,15)','[15,20)','[20,25)','25+'),
        n_transcripts=c(sum(vals==0),sum(vals>0 & vals<1),sum(vals>=1 & vals<2),
          sum(vals>=2 & vals<5),sum(vals>=5 & vals<10),sum(vals>=10 & vals<15),
          sum(vals>=15 & vals<20),sum(vals>=20 & vals<25),sum(vals>=25)))
    state$per_sample[[s]] <- data.table(sample_id=s, reference=reference,
                                        group=tab$group[i], n_reference=length(universe),
                                        n_nonzero=sum(vals>0), sum_estimated_counts=sum(vals),
                                        n_ge_1=sum(vals>=1), n_ge_5=sum(vals>=5), n_ge_10=sum(vals>=10),
                                        quant_file=tab$path[i])
    state$processed <- c(state$processed,key)
    rm(q,vals)
    if (length(state$processed) %% SAVE_CHECKPOINT_EVERY == 0L) {
      saveRDS(state, paste0(cp_path,'.tmp'), compress=FALSE)
      if (!file.rename(paste0(cp_path,'.tmp'), cp_path)) stop('Could not atomically replace checkpoint')
    }
    gc(FALSE)
  }
  saveRDS(state,paste0(cp_path,'.tmp'),compress=FALSE)
  if (!file.rename(paste0(cp_path,'.tmp'),cp_path)) stop('Could not save checkpoint')
  n_samples <- length(state$processed)
  if (!n_samples) { log_msg('No usable samples for ',reference); return(invisible(NULL)) }
  log_msg(reference, ' | usable samples: ', n_samples, '; transcript universe: ',length(universe))
  grid <- CJ(count_threshold=COUNT_THRESHOLDS, sample_threshold=SAMPLE_THRESHOLDS)
  grid[, n_retained := vapply(seq_len(.N), function(k) {
    if (sample_threshold[k] > n_samples) return(NA_integer_)
    sum(state$prevalence[,match(count_threshold[k],COUNT_THRESHOLDS)] >= sample_threshold[k])
  }, integer(1))]
  grid[, n_reference := length(universe)]
  grid[, n_samples := n_samples]
  grid[, pct_retained := 100*n_retained/n_reference]
  grid[, reference := reference]
  fwrite(grid,file.path(ref_dir,'filter_sensitivity_49_combinations.tsv'),sep='\t')
  sm <- rbindlist(state$per_sample,fill=TRUE)
  fwrite(sm,file.path(ref_dir,'per_sample_quantification_summary.tsv'),sep='\t')
  bins <- rbindlist(state$per_sample_bins,fill=TRUE)
  fwrite(bins,file.path(ref_dir,'per_sample_estimated_count_bins.tsv'),sep='\t')
  bins[, bin := factor(bin, levels=c('0','(0,1)','[1,2)','[2,5)','[5,10)','[10,15)','[15,20)','[20,25)','25+'))]
  agg <- bins[, .(mean_transcripts=mean(n_transcripts), median_transcripts=median(n_transcripts)),by=bin]
  # Mean transcripts per bin across usable samples
  p_dist <- ggplot(agg,aes(x=bin,y=mean_transcripts)) + geom_col(width=.75, fill='#4F83B6') +
    scale_y_continuous(labels=label_comma(), expand=expansion(mult=c(0,.05))) +
    labs(title=paste0(sub('_',' ',reference),': estimated-count distribution'),
         x='Oarfish estimated counts per transcript', y='Mean transcripts per sample') +
    theme_cwow() + theme_rotate_x()
  save_plot(p_dist, '05_Estimated_count_distribution', width=3.5, height=2.5, out_dir=ref_dir)
  fwrite(data.table(sample_id=tab$sample_id, included=tab$sample_id %in% sm$sample_id,
                    reference=reference,group=tab$group,path=tab$path),
         file.path(ref_dir,'sample_inclusion.tsv'),sep='\t')
  # Plot only thresholds attainable with the current number of completed samples.
  plot_dt <- copy(grid[!is.na(n_retained)])
  if (nrow(plot_dt)) plot_outputs(plot_dt,ref_dir,reference,n_samples)
  # Estimated-count sample distributions, not FL counts.
  p <- make_group_boxplot(sm[!is.na(group)], y='sum_estimated_counts',
                          y_label='Sum of estimated counts',
                          title=paste0(sub('_',' ',reference),': counts per sample')) + theme_rotate_x()
  save_plot(p, '04_Sample_total_estimated_counts_by_group', width=3.2, height=2.3, out_dir=ref_dir)
  log_msg('Finished ',reference,'; plots and tables: ',ref_dir)
  invisible(grid)
}

tryCatch({
  log_msg('Starting Oarfish filtering sensitivity; outputs: ',OUT)
  if (!file.exists(MODERATE_MAP)) stop('Moderate-confidence map not found: ',MODERATE_MAP)
  moderate <- fread(MODERATE_MAP, select='transcript_id', showProgress=TRUE)[['transcript_id']]
  if (!length(moderate) || anyDuplicated(moderate)) stop('Invalid moderate transcript whitelist')
  log_msg('Moderate-confidence transcript IDs: ',length(moderate))
  manifest <- find_quant()
  log_msg('Discovered files: ',nrow(manifest),'; merged=',sum(manifest$reference==OARFISH_ISOMATCH_LABEL),
          '; GENCODE=',sum(manifest$reference=='GENCODE_v38'))
  run_reference(manifest,OARFISH_ISOMATCH_LABEL,moderate)
  rm(moderate);gc(FALSE)
  run_reference(manifest,'GENCODE_v38')
  log_msg('ALL AVAILABLE QUANTIFICATIONS ANALYZED. Rerun later to add completed samples.')
},error=function(e){log_msg('ERROR: ',conditionMessage(e));stop(e)},finally={log_msg('Log saved: ',LOG);close(con)})
