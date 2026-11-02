
# 05: Annotate completed satuRn DTU results with GENCODE v38 gene symbols.
# Run interactively in Posit Workbench; NO DTU model refitting.

ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
DTU_DIR <- file.path(ROOT,'results/DTU_satuRn_pairwise_prop01_gene5_samples10')
GENCODE_GTF <- '/tgen_labs/jfryer/projects/references/human/GRCh38/gencode.v38.annotation.gtf'
ISOMATCH_GTF <- file.path(ROOT,'results/isomatch_outputs/04_confidence_filter_rescuedLR_274/moderate/CWOW_274_rescuedLR.confidence_filtered.gtf.gz')

# Existing DTE annotations are preferred where available.
DTE_ANNOTATION_DIR <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/DTE_with_gene_names')
OUT <- file.path(DTU_DIR,'GENCODE_annotated')

for (p in c('data.table','GenomicRanges','IRanges','S4Vectors','rtracklayer')) {
  if (!requireNamespace(p,quietly=TRUE)) stop('Install ',p)
}
suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
logfile <- file.path(OUT,'annotation.log')
logmsg <- function(...) {
  z <- paste(...,collapse='')
  message(z)
  cat(z,'\n',file=logfile,append=TRUE)
}

if (!file.exists(GENCODE_GTF)) stop('GENCODE GTF not found: ',GENCODE_GTF)

comparisons <- c(
  'AD_vs_CONTROL',
  'LBD_S_vs_CONTROL',
  'LBD_AS_vs_CONTROL',
  'LBD_ATS_vs_CONTROL',
  'LBD_S_vs_AD',
  'LBD_AS_vs_AD',
  'LBD_ATS_vs_AD',
  'LBD_AS_vs_LBD_S',
  'LBD_ATS_vs_LBD_S',
  'LBD_ATS_vs_LBD_AS',
  'TDP43_positive_vs_negative'
)

paths <- file.path(DTU_DIR,comparisons,'DTU_transcript_results.tsv.gz')
if (!any(file.exists(paths))) {
  stop('No satuRn transcript results found in ',DTU_DIR)
}

# Import GENCODE reference annotation.
logmsg('Importing GENCODE gene features...')
gtf <- rtracklayer::import(GENCODE_GTF)
g <- gtf[as.character(mcols(gtf)$type)=='gene']
if (!length(g)) stop('GENCODE GTF has no gene records')

gene <- data.table(
  gencode_gene_id=as.character(mcols(g)$gene_id),
  gene_name=as.character(mcols(g)$gene_name),
  gene_biotype=if ('gene_type' %in% names(mcols(g))) {
    as.character(mcols(g)$gene_type)
  } else NA_character_
)
gene <- unique(gene,by='gencode_gene_id')
gene[,gene_id_no_version:=sub('\\.[0-9]+$','',gencode_gene_id)]

# Reuse existing DTE annotations where available.
files <- file.path(
  DTE_ANNOTATION_DIR,'AD_vs_CONTROL',
  'DTE_results_structure_annotated.tsv.gz'
)

map <- data.table(
  feature_id=character(),
  gencode_gene_id=character(),
  gene_name=character(),
  mapping_method=character()
)

if (file.exists(files)) {
  a <- fread(files,showProgress=FALSE)
  txcol <- intersect(
    c('transcript_id','feature_id','merged_isoform_id','isoform_id'),
    names(a)
  )[1]
  namecol <- intersect(
    c('gene_name','gene_symbol','GENCODE_gene_name','gene_name_gencode'),
    names(a)
  )[1]
  idcol <- intersect(
    c('gencode_gene_id','GENCODE_gene_id','reference_gene_id','ensembl_gene_id'),
    names(a)
  )[1]

  if (!is.na(txcol) && (!is.na(namecol)||!is.na(idcol))) {
    map <- data.table(
      feature_id=as.character(a[[txcol]]),
      gencode_gene_id=if (!is.na(idcol)) as.character(a[[idcol]]) else NA_character_,
      gene_name=if (!is.na(namecol)) as.character(a[[namecol]]) else NA_character_,
      mapping_method='existing_DTE_annotation'
    )
    map <- map[!is.na(feature_id)&nzchar(feature_id)]
    map <- unique(map,by='feature_id')
    logmsg('Loaded existing DTE transcript annotations: ',nrow(map))
  } else {
    logmsg('Existing DTE annotation columns not recognized; using overlap fallback')
  }
}

# Read transcript IDs from the completed satuRn run.
idfile <- file.path(DTU_DIR,'DTU_filtered_ids.tsv.gz')
if (file.exists(idfile)) {
  ids <- fread(idfile,select=c('gene_id','feature_id'))
} else {
  first <- paths[which(file.exists(paths))[1]]
  ids <- unique(fread(first,select=c('gene_id','feature_id')))
}

ids[,`:=`(
  gene_id=as.character(gene_id),
  feature_id=as.character(feature_id)
)]
if (anyDuplicated(ids$feature_id)) stop('Duplicate feature_id in DTU input')

# Direct GENCODE gene-ID matching.
ids[,gene_id_no_version:=sub('\\.[0-9]+$','',gene_id)]
ids <- merge(
  ids,
  gene[,.(gene_id_no_version,
          gencode_gene_id_direct=gencode_gene_id,
          gene_name_direct=gene_name,
          gene_biotype_direct=gene_biotype)],
  by='gene_id_no_version',all.x=TRUE,sort=FALSE
)
ids <- merge(ids,map,by='feature_id',all.x=TRUE,sort=FALSE)

ids[,`:=`(
  gencode_gene_id=fcoalesce(gencode_gene_id,gencode_gene_id_direct),
  gene_name=fcoalesce(gene_name,gene_name_direct)
)]
ids[!is.na(gene_name_direct)&nzchar(gene_name_direct),
    mapping_method:='direct_GENCODE_gene_id']

ids[,lookup_id:=sub('\\.[0-9]+$','',gencode_gene_id)]
ids <- merge(
  ids,
  gene[,.(lookup_id=gene_id_no_version,
          gene_name_lookup=gene_name,
          gene_biotype_lookup=gene_biotype)],
  by='lookup_id',all.x=TRUE,sort=FALSE
)

ids[,`:=`(
  gene_name=fcoalesce(gene_name,gene_name_lookup),
  gene_biotype=fcoalesce(gene_biotype_direct,gene_biotype_lookup)
)]

# Find remaining transcripts needing annotation.
need <- ids[is.na(gene_name)|!nzchar(gene_name),feature_id]

if (length(need)) {
  if (!file.exists(ISOMATCH_GTF)) {
    logmsg('WARNING: IsoMatch GTF missing; ',length(need),
           ' transcript symbols may remain unmapped')
  } else {
    logmsg('Streaming IsoMatch GTF for ',length(need),
           ' unmapped transcripts (avoids readGFF line-length limit)...')

    # Read GTF as plain text rather than rtracklayer::import().
    # Only retain exon records for the transcripts we need.
    con <- if (grepl('\\.gz$',ISOMATCH_GTF,ignore.case=TRUE)) {
      gzfile(ISOMATCH_GTF,'rt')
    } else {
      file(ISOMATCH_GTF,'rt')
    }

    need_env <- new.env(hash=TRUE,parent=emptyenv())
    for (id in need) assign(id,TRUE,envir=need_env)

    chunks <- 0L
    exon_rows <- list()
    selected <- 0L

    extract_tx <- function(attributes) {
      m <- regexec(
        '(?:^|;)\\s*transcript_id\\s+"([^"]+)"',
        attributes,perl=TRUE
      )
      x <- regmatches(attributes,m)[[1L]]
      if (length(x)>=2L) x[2L] else NA_character_
    }

    repeat {
      lines <- readLines(con,n=10000L,warn=FALSE)
      if (!length(lines)) break
      chunks <- chunks+1L
      lines <- lines[!startsWith(lines,'#')]
      if (!length(lines)) next

      parts <- strsplit(lines,'\t',fixed=TRUE)
      parts <- Filter(
        function(x) length(x)>=9L && identical(x[3L],'exon'),
        parts
      )
      if (!length(parts)) next

      txs <- vapply(
        parts,function(x) extract_tx(x[9L]),character(1)
      )
      keep <- !is.na(txs) & vapply(
        txs,exists,logical(1),
        envir=need_env,inherits=FALSE
      )
      if (!any(keep)) next

      parts <- parts[keep]
      txs <- txs[keep]

      dt <- data.table(
        feature_id=txs,
        seqnames=vapply(parts,`[[`,character(1),1L),
        start=suppressWarnings(as.integer(
          vapply(parts,`[[`,character(1),4L)
        )),
        end=suppressWarnings(as.integer(
          vapply(parts,`[[`,character(1),5L)
        )),
        strand=vapply(parts,`[[`,character(1),7L)
      )

      dt <- dt[
        !is.na(start)&!is.na(end)&start<=end&
        strand %in% c('+','-')
      ]

      if (nrow(dt)) {
        exon_rows[[length(exon_rows)+1L]] <- dt
        selected <- selected+nrow(dt)
      }

      if (chunks %% 100L==0L) {
        logmsg('Read ',chunks*10000L,
               ' GTF lines; selected ',selected,' target exons')
      }
    }

    close(con)

    if (length(exon_rows)) {
      exons <- rbindlist(exon_rows,use.names=TRUE)
      rm(exon_rows)
      invisible(gc())

      logmsg('Selected ',nrow(exons),
             ' exon records for ',uniqueN(exons$feature_id),
             ' transcripts')

      iso <- GenomicRanges::GRanges(
        seqnames=exons$seqnames,
        ranges=IRanges::IRanges(
          start=exons$start,end=exons$end
        ),
        strand=exons$strand
      )

      hits <- GenomicRanges::findOverlaps(
        iso,g,ignore.strand=FALSE
      )

      if (length(hits)) {
        ov <- GenomicRanges::pintersect(
          iso[S4Vectors::queryHits(hits)],
          g[S4Vectors::subjectHits(hits)]
        )

        score <- data.table(
          feature_id=exons$feature_id[S4Vectors::queryHits(hits)],
          gi=S4Vectors::subjectHits(hits),
          overlap_bp=GenomicRanges::width(ov)
        )

        score <- score[
          ,.(overlap_bp=sum(overlap_bp)),
          by=.(feature_id,gi)
        ]
        setorder(score,feature_id,-overlap_bp,gi)
        score <- score[, .SD[1L],by=feature_id]

        score[,`:=`(
          gencode_gene_id_overlap=as.character(
            mcols(g)$gene_id[gi]
          ),
          gene_name_overlap=as.character(
            mcols(g)$gene_name[gi]
          ),
          gene_biotype_overlap=if ('gene_type' %in% names(mcols(g))) {
            as.character(mcols(g)$gene_type[gi])
          } else NA_character_
        )]

        ids <- merge(
          ids,
          score[,.(feature_id,gencode_gene_id_overlap,
                    gene_name_overlap,gene_biotype_overlap,
                    overlap_bp)],
          by='feature_id',all.x=TRUE,sort=FALSE
        )

        fill <- (
          is.na(ids$gene_name)|!nzchar(ids$gene_name)
        ) & !is.na(ids$gene_name_overlap)

        ids[fill,`:=`(
          gene_name=gene_name_overlap,
          gencode_gene_id=gencode_gene_id_overlap,
          gene_biotype=gene_biotype_overlap,
          mapping_method='strand_aware_max_exonic_overlap'
        )]

        logmsg('Overlap-annotated additional transcripts: ',sum(fill))
      } else {
        logmsg('No GENCODE gene overlaps found for selected IsoMatch exons')
      }
    } else {
      logmsg('No target exon records found; unresolved IDs will be retained')
    }
  }
}

# Retain unmapped transcripts using their IsoMatch gene IDs.
ids[is.na(gene_name)|!nzchar(gene_name),gene_name:=gene_id]
ids[is.na(mapping_method)|!nzchar(mapping_method),
    mapping_method:='unmapped_ISOMG_fallback']

keepcols <- c(
  'feature_id','gene_id','gencode_gene_id',
  'gene_name','gene_biotype','mapping_method'
)
annotation <- unique(ids[,..keepcols],by='feature_id')

fwrite(
  annotation,
  file.path(OUT,'DTU_transcript_GENCODE_mapping.tsv.gz'),
  sep='\t'
)

logmsg('Mapping complete: ',nrow(annotation),
       ' transcripts; ',
       sum(annotation$mapping_method=='unmapped_ISOMG_fallback'),
       ' unresolved')

# Annotate every completed comparison.
for (i in seq_along(comparisons)) {
  nm <- comparisons[i]
  if (!file.exists(paths[i])) next

  logmsg('Annotating ',nm)
  r <- fread(paths[i])

  stopifnot(all(
    c('feature_id','gene_id','padj_BH') %in% names(r)
  ))

  r <- merge(
    r,
    annotation[,.(feature_id,gencode_gene_id,
                   gene_name,gene_biotype,mapping_method)],
    by='feature_id',all.x=TRUE,sort=FALSE
  )

  setcolorder(
    r,
    c('gene_id','gene_name','gencode_gene_id',
      'gene_biotype','feature_id',
      setdiff(names(r),
              c('gene_id','gene_name','gencode_gene_id',
                'gene_biotype','feature_id')))
  )

  dir.create(
    file.path(OUT,nm),
    recursive=TRUE,showWarnings=FALSE
  )

  fwrite(
    r,
    file.path(OUT,nm,'DTU_transcript_results_GENCODE.tsv.gz'),
    sep='\t'
  )

  # Descriptive gene-level summary, not an omnibus DTU test.
  gs <- r[, .(
    n_transcripts_tested=sum(!is.na(pval)),
    n_significant_transcripts=sum(
      !is.na(padj_BH)&padj_BH<0.05
    ),
    min_transcript_FDR=if (all(is.na(padj_BH))) {
      NA_real_
    } else min(padj_BH,na.rm=TRUE)
  ),by=.(gene_id,gene_name,gencode_gene_id)]

  fwrite(
    gs,
    file.path(OUT,nm,'DTU_gene_descriptive_summary_GENCODE.tsv.gz'),
    sep='\t'
  )
}

logmsg('DONE: ',OUT)
