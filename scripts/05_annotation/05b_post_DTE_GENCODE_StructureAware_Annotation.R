
# ============================================================================
# 05b | CWOW Oarfish DTE: Structure-aware GENCODE gene annotation
# ============================================================================
#
# PURPOSE
#   Assign GENCODE v38 gene IDs and gene symbols to IsoMatch transcript IDs
#   from the completed Oarfish DESeq2 DTE analysis.
#
# INPUT DTE SNAPSHOT
#   Newest finished 04a snapshot (or DTE_SNAPSHOT below) in
#   results/DTE_Oarfish_IsoMatchMerge_with_sr_n276/
#   IsoMatch structures: with_sr moderate confidence-filtered GTF.
#
# OUTPUT
#   <DTE snapshot>/DTE_with_gene_names/
#   (inside the snapshot: ISOMT IDs differ between merges, so an annotation map
#   must never be reused across snapshots/merges)
#
#   Each comparison receives:
#     DTE_results_structure_annotated.tsv.gz
#     DTE_FDR05_structure_annotated.tsv.gz
#
#   Additional outputs:
#     IsoMatch_to_GENCODE_structure_aware.tsv.gz
#     annotation_status_summary.tsv
#     annotation_coverage_by_comparison.tsv
#     annotation_run.log
#
# IMPORTANT
#   - Does NOT rerun DESeq2.
#   - Does NOT modify the original DTE results.
#   - Preserves all original DTE statistics and row order.
#   - Gene symbols are assigned conservatively from transcript structure.
#   - Ambiguous or unsupported gene assignments remain NA.
#   - Uses GENCODE v38, matching the original 05b script.
#
# Run directly in Posit Workbench.
# ============================================================================


# ============================================================================
# 1. PACKAGES
# ============================================================================

required_packages <- c(
  "data.table",
  "GenomicRanges",
  "IRanges"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Missing required package: ", pkg)
  }
}

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
})


# ============================================================================
# 2. EDITABLE SETTINGS
# ============================================================================

source("/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R")

SCENARIO <- "moderate"

# with_sr confidence-filtered IsoMatch GTF (paths in cwow_plot_functions.R)
ISOMATCH_GTF <- confidence_filter_file("confidence_filtered.gtf.gz", SCENARIO)

# GENCODE_GTF (v38) comes from cwow_plot_functions.R

# NULL = newest finished 04a snapshot; or e.g. "snapshot_20270101_120000"
DTE_SNAPSHOT <- NULL
DTE_DIR <- dte_snapshot(DTE_SNAPSHOT)

# All annotated outputs go inside the snapshot.
OUT_DIR <- file.path(
  DTE_DIR,
  "DTE_with_gene_names"
)

# Annotate both full and FDR-significant results.
RESULT_PATTERN <- "^DTE_(results|FDR05)\\.tsv(\\.gz)?$"

# Original conservative annotation thresholds.
MIN_EXON_OVERLAP <- 0.80
MIN_WINNER_MARGIN <- 0.10

# Number of GTF lines read per iteration.
CHUNK_LINES <- 100000L

# Reuse an existing annotation map if it is complete
# for the transcript IDs in the current DTE snapshot.
REUSE_EXISTING_MAP <- TRUE

# Allow replacement of previously annotated result copies.
OVERWRITE_ANNOTATED_FILES <- TRUE


# ============================================================================
# 3. VALIDATE INPUTS AND INITIALIZE OUTPUTS
# ============================================================================

if (!dir.exists(DTE_DIR)) {
  stop("DTE snapshot directory does not exist: ", DTE_DIR)
}

if (!file.exists(ISOMATCH_GTF)) {
  stop("Missing IsoMatch GTF: ", ISOMATCH_GTF,
       "\nRun the with_sr cohort confidence filter first.")
}

if (!file.exists(GENCODE_GTF)) {
  stop("Missing GENCODE GTF: ", GENCODE_GTF)
}

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

LOG_FILE <- file.path(
  OUT_DIR,
  "annotation_run.log"
)

log_msg <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste0(..., collapse = "")
  )

  message(msg)

  cat(
    msg,
    "\n",
    file = LOG_FILE,
    append = TRUE
  )
}

log_msg("Starting Oarfish DTE GENCODE annotation")
log_msg("Input snapshot: ", DTE_DIR)
log_msg("Output directory: ", OUT_DIR)
log_msg("IsoMatch GTF: ", ISOMATCH_GTF)
log_msg("GENCODE GTF: ", GENCODE_GTF)


# ============================================================================
# 4. DISCOVER DTE RESULT FILES
# ============================================================================

# Only the per-comparison folders written by 04a
comparison_dirs <- file.path(DTE_DIR, ALL_COMPARISONS)
comparison_dirs <- comparison_dirs[dir.exists(comparison_dirs)]

result_files <- list.files(
  comparison_dirs,
  pattern = "\\.tsv(\\.gz)?$",
  full.names = TRUE,
  recursive = FALSE
)

result_files <- result_files[
  grepl(RESULT_PATTERN, basename(result_files))
]

result_files <- sort(result_files)

if (!length(result_files)) {
  stop(
    "No DTE_results.tsv.gz or DTE_FDR05.tsv.gz files found in: ",
    DTE_DIR
  )
}

log_msg("DTE result files found: ", length(result_files))

file_inventory <- data.table(
  source_file = result_files,
  comparison = basename(dirname(result_files)),
  result_type = basename(result_files)
)

fwrite(
  file_inventory,
  file.path(OUT_DIR, "DTE_input_file_inventory.tsv"),
  sep = "\t"
)

# Read transcript IDs from the full result files.
# Significant files are subsets and need not be read again for ID discovery.

full_files <- result_files[
  grepl("^DTE_results\\.tsv(\\.gz)?$", basename(result_files))
]

if (!length(full_files)) {
  stop("No full DTE_results files were found.")
}

result_ids <- unique(
  unlist(
    lapply(full_files, function(f) {
      z <- fread(
        f,
        select = "transcript_id",
        showProgress = FALSE
      )

      as.character(z$transcript_id)
    }),
    use.names = FALSE
  )
)

if (!length(result_ids) ||
    anyNA(result_ids) ||
    anyDuplicated(result_ids)) {
  stop("Invalid transcript ID collection.")
}

log_msg("Unique DTE transcripts: ", length(result_ids))


# ============================================================================
# 5. HELPER FUNCTIONS
# ============================================================================

attr_get <- function(x, key) {

  pattern <- paste0(
    "(?:^|;[[:space:]]*)",
    key,
    '[[:space:]]+"([^"]*)"'
  )

  matches <- regmatches(
    x,
    regexec(pattern, x, perl = TRUE)
  )

  vapply(
    matches,
    function(y) {
      if (length(y) >= 2L) y[2L] else NA_character_
    },
    character(1)
  )
}

open_gtf <- function(path) {
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzfile(path, "rt")
  } else {
    file(path, "rt")
  }
}

# Ensure that transcript-to-annotation joins cannot multiply rows.
check_annotation_map <- function(annotation, required_ids) {

  required_cols <- c(
    "transcript_id",
    "gencode_gene_id",
    "gene_name",
    "annotation_status",
    "exon_overlap_fraction",
    "n_junctions",
    "n_supported_junctions",
    "candidate_gene_count"
  )

  if (!all(required_cols %in% names(annotation))) {
    stop(
      "Annotation map missing columns: ",
      paste(
        setdiff(required_cols, names(annotation)),
        collapse = ", "
      )
    )
  }

  if (anyNA(annotation$transcript_id) ||
      anyDuplicated(annotation$transcript_id)) {
    stop("Annotation map has missing or duplicated transcript IDs.")
  }

  missing_ids <- setdiff(required_ids, annotation$transcript_id)

  if (length(missing_ids)) {
    stop(
      "Annotation map is missing ",
      length(missing_ids),
      " DTE transcript IDs."
    )
  }

  invisible(TRUE)
}


# ============================================================================
# 6. BUILD OR REUSE THE STRUCTURE-AWARE ANNOTATION MAP
# ============================================================================

MAP_FILE <- file.path(
  OUT_DIR,
  "IsoMatch_to_GENCODE_structure_aware.tsv.gz"
)

use_cached_map <- FALSE

if (REUSE_EXISTING_MAP && file.exists(MAP_FILE)) {

  log_msg("Checking existing annotation map...")

  cached <- fread(
    MAP_FILE,
    showProgress = FALSE
  )

  valid_cache <- tryCatch({

    check_annotation_map(cached, result_ids)

    TRUE

  }, error = function(e) {

    log_msg(
      "Existing map cannot be reused: ",
      conditionMessage(e)
    )

    FALSE
  })

  if (valid_cache) {

    annotation <- cached[
      match(result_ids, transcript_id)
    ]

    use_cached_map <- TRUE

    log_msg("Reusing existing complete annotation map.")
  }

  rm(cached)
  invisible(gc())
}


if (!use_cached_map) {

  # --------------------------------------------------------------------------
  # 6A. READ TARGET ISOMATCH TRANSCRIPT AND EXON FEATURES
  # --------------------------------------------------------------------------

  log_msg("Reading target IsoMatch transcript/exon features...")

  con <- open_gtf(ISOMATCH_GTF)

  iso_parts <- list()
  ni <- 0L

  repeat {

    lines <- readLines(
      con,
      n = CHUNK_LINES,
      warn = FALSE
    )

    if (!length(lines)) break

    lines <- lines[
      !startsWith(lines, "#") &
        grepl("\\t(transcript|exon)\\t", lines)
    ]

    if (!length(lines)) next

    fields <- tstrsplit(
      lines,
      "\t",
      fixed = TRUE,
      keep = 1:9
    )

    tid <- attr_get(fields[[9]], "transcript_id")

    selected <- !is.na(tid) & tid %chin% result_ids

    if (!any(selected)) next

    ni <- ni + 1L

    iso_parts[[ni]] <- data.table(
      transcript_id = tid[selected],
      chr = fields[[1]][selected],
      feature = fields[[3]][selected],
      start = as.integer(fields[[4]][selected]),
      end = as.integer(fields[[5]][selected]),
      strand = fields[[7]][selected],
      isomatch_gene_id = attr_get(
        fields[[9]][selected],
        "gene_id"
      )
    )
  }

  close(con)

  if (!length(iso_parts)) {
    stop("No DTE transcript IDs found in the IsoMatch GTF.")
  }

  iso <- rbindlist(iso_parts)

  rm(iso_parts)
  invisible(gc())

  valid_iso <- (
    !is.na(iso$start) &
      !is.na(iso$end) &
      iso$start >= 1L &
      iso$end >= iso$start &
      !is.na(iso$chr) &
      nzchar(iso$chr) &
      iso$strand %chin% c("+", "-")
  )

  log_msg(
    "Invalid IsoMatch records excluded: ",
    sum(!valid_iso)
  )

  if (any(!valid_iso)) {

    fwrite(
      iso[!valid_iso],
      file.path(
        OUT_DIR,
        "invalid_IsoMatch_GTF_records.tsv"
      ),
      sep = "\t"
    )
  }

  iso <- iso[valid_iso]

  iso_tx <- unique(
    iso[
      feature == "transcript",
      .(
        transcript_id,
        isomatch_gene_id,
        chr,
        strand
      )
    ]
  )

  iso_ex <- unique(
    iso[
      feature == "exon",
      .(
        transcript_id,
        chr,
        start,
        end,
        strand
      )
    ]
  )

  if (!nrow(iso_ex)) {
    stop("No IsoMatch exon records found.")
  }

  setorder(
    iso_ex,
    transcript_id,
    start,
    end
  )

  log_msg(
    "IsoMatch transcript records: ",
    nrow(iso_tx),
    "; exon records: ",
    nrow(iso_ex)
  )


  # --------------------------------------------------------------------------
  # 6B. READ GENCODE V38 GENE AND EXON FEATURES
  # --------------------------------------------------------------------------

  log_msg("Reading GENCODE v38 genes and exons...")

  con <- open_gtf(GENCODE_GTF)

  gene_parts <- list()
  exon_parts <- list()

  ng <- 0L
  ne <- 0L

  repeat {

    lines <- readLines(
      con,
      n = CHUNK_LINES,
      warn = FALSE
    )

    if (!length(lines)) break

    lines <- lines[
      !startsWith(lines, "#") &
        grepl("\\t(gene|exon)\\t", lines)
    ]

    if (!length(lines)) next

    fields <- tstrsplit(
      lines,
      "\t",
      fixed = TRUE,
      keep = 1:9
    )

    gid <- attr_get(
      fields[[9]],
      "gene_id"
    )

    feature <- fields[[3]]

    is_gene <- feature == "gene" & !is.na(gid)

    if (any(is_gene)) {

      ng <- ng + 1L

      gene_parts[[ng]] <- data.table(
        chr = fields[[1]][is_gene],
        start = as.integer(fields[[4]][is_gene]),
        end = as.integer(fields[[5]][is_gene]),
        strand = fields[[7]][is_gene],
        gencode_gene_id = gid[is_gene],
        gene_name = attr_get(
          fields[[9]][is_gene],
          "gene_name"
        )
      )
    }

    is_exon <- feature == "exon" & !is.na(gid)

    if (any(is_exon)) {

      ne <- ne + 1L

      exon_parts[[ne]] <- data.table(
        chr = fields[[1]][is_exon],
        start = as.integer(fields[[4]][is_exon]),
        end = as.integer(fields[[5]][is_exon]),
        strand = fields[[7]][is_exon],
        gencode_gene_id = gid[is_exon],
        gencode_transcript_id = attr_get(
          fields[[9]][is_exon],
          "transcript_id"
        )
      )
    }
  }

  close(con)

  genes <- unique(
    rbindlist(gene_parts),
    by = "gencode_gene_id"
  )

  exons <- unique(
    rbindlist(exon_parts)
  )

  valid_gene <- (
    !is.na(genes$start) &
      !is.na(genes$end) &
      genes$start >= 1L &
      genes$end >= genes$start &
      !is.na(genes$chr) &
      genes$strand %chin% c("+", "-")
  )

  valid_exon <- (
    !is.na(exons$start) &
      !is.na(exons$end) &
      exons$start >= 1L &
      exons$end >= exons$start &
      !is.na(exons$chr) &
      exons$strand %chin% c("+", "-")
  )

  genes <- genes[valid_gene]

  exons <- exons[
    valid_exon &
      gencode_gene_id %chin% genes$gencode_gene_id
  ]

  rm(gene_parts, exon_parts)
  invisible(gc())

  log_msg(
    "GENCODE genes: ",
    nrow(genes),
    "; exon records: ",
    nrow(exons)
  )


  # --------------------------------------------------------------------------
  # 6C. CONSTRUCT GENCODE EXON UNIONS AND JUNCTIONS
  # --------------------------------------------------------------------------

  log_msg("Building GENCODE exon unions and splice junctions...")

  exons[
    ,
    gene_index := match(
      gencode_gene_id,
      genes$gencode_gene_id
    )
  ]

  exons <- exons[!is.na(gene_index)]

  exons[
    ,
    transcript_key := paste(
      gencode_gene_id,
      gencode_transcript_id,
      sep = "|"
    )
  ]

  setorder(
    exons,
    transcript_key,
    start,
    end
  )

  gj <- exons[
    ,
    if (.N >= 2L) {
      .(
        left = end[-.N],
        right = start[-1L]
      )
    } else {
      NULL
    },
    by = .(
      gene_index,
      transcript_key
    )
  ]

  gj <- unique(
    gj[
      ,
      .(
        gene_index,
        left,
        right
      )
    ]
  )

  gj[
    ,
    jkey := paste(
      gene_index,
      left,
      right,
      sep = ":"
    )
  ]

  all_jkeys <- unique(gj$jkey)

  rm(gj)

  shared_chr <- intersect(
    unique(iso_ex$chr),
    unique(exons$chr)
  )

  log_msg(
    "Shared sequence levels: ",
    length(shared_chr)
  )

  iso_ex <- iso_ex[
    chr %chin% shared_chr
  ]

  if (!nrow(iso_ex)) {
    stop("No shared chromosome names between IsoMatch and GENCODE.")
  }

  iso_gr <- GRanges(
    seqnames = iso_ex$chr,
    ranges = IRanges(
      iso_ex$start,
      iso_ex$end
    ),
    strand = iso_ex$strand
  )

  exon_groups <- split(
    GRanges(
      seqnames = exons$chr,
      ranges = IRanges(
        exons$start,
        exons$end
      ),
      strand = exons$strand
    ),
    exons$gene_index
  )

  union_exons <- endoapply(
    exon_groups,
    reduce
  )

  union_gr <- unlist(
    union_exons,
    use.names = FALSE
  )

  union_gene <- rep(
    as.integer(names(union_exons)),
    lengths(union_exons)
  )

  rm(exon_groups)
  invisible(gc())


  # --------------------------------------------------------------------------
  # 6D. SCORE EXON OVERLAP WITH CANDIDATE GENES
  # --------------------------------------------------------------------------

  log_msg("Calculating IsoMatch-to-GENCODE exon overlap...")

  hits <- findOverlaps(
    iso_gr,
    union_gr,
    ignore.strand = FALSE
  )

  q <- queryHits(hits)
  s <- subjectHits(hits)

  overlap_bp <- pmax(
    0L,
    pmin(
      end(iso_gr)[q],
      end(union_gr)[s]
    ) -
      pmax(
        start(iso_gr)[q],
        start(union_gr)[s]
      ) + 1L
  )

  score <- data.table(
    transcript_id = iso_ex$transcript_id[q],
    gene_index = union_gene[s],
    overlap_bp = overlap_bp
  )

  score <- score[
    ,
    .(
      overlap_bp = sum(overlap_bp)
    ),
    by = .(
      transcript_id,
      gene_index
    )
  ]

  iso_length <- iso_ex[
    ,
    .(
      iso_exonic_bp = sum(end - start + 1L)
    ),
    by = transcript_id
  ]

  score <- merge(
    score,
    iso_length,
    by = "transcript_id"
  )

  score[
    ,
    exon_overlap_fraction := pmin(
      1,
      overlap_bp / iso_exonic_bp
    )
  ]


  # --------------------------------------------------------------------------
  # 6E. EVALUATE SPLICE-JUNCTION SUPPORT
  # --------------------------------------------------------------------------

  log_msg("Calculating GENCODE splice-junction support...")

  iso_j <- iso_ex[
    ,
    if (.N >= 2L) {
      .(
        left = end[-.N],
        right = start[-1L]
      )
    } else {
      NULL
    },
    by = transcript_id
  ]

  iso_nj <- iso_j[
    ,
    .(
      n_junctions = .N
    ),
    by = transcript_id
  ]

  score <- merge(
    score,
    iso_nj,
    by = "transcript_id",
    all.x = TRUE
  )

  score[
    is.na(n_junctions),
    n_junctions := 0L
  ]

  if (nrow(iso_j)) {

    sj <- merge(
      score[
        ,
        .(
          transcript_id,
          gene_index
        )
      ],
      iso_j,
      by = "transcript_id",
      allow.cartesian = TRUE
    )

    sj[
      ,
      jkey := paste(
        gene_index,
        left,
        right,
        sep = ":"
      )
    ]

    sj[
      ,
      supported := jkey %chin% all_jkeys
    ]

    ns <- sj[
      ,
      .(
        n_supported_junctions = sum(supported)
      ),
      by = .(
        transcript_id,
        gene_index
      )
    ]

    score <- merge(
      score,
      ns,
      by = c(
        "transcript_id",
        "gene_index"
      ),
      all.x = TRUE
    )

  } else {

    score[
      ,
      n_supported_junctions := 0L
    ]
  }

  score[
    is.na(n_supported_junctions),
    n_supported_junctions := 0L
  ]


  # --------------------------------------------------------------------------
  # 6F. ASSIGN THE BEST-SUPPORTED GENCODE GENE
  # --------------------------------------------------------------------------

  log_msg("Assigning conservative gene annotations...")

  score[
    ,
    tier := fifelse(
      n_junctions > 0 &
        n_supported_junctions == n_junctions &
        exon_overlap_fraction >= MIN_EXON_OVERLAP,
      2L,
      fifelse(
        exon_overlap_fraction >= MIN_EXON_OVERLAP,
        1L,
        0L
      )
    )
  ]

  setorder(
    score,
    transcript_id,
    -tier,
    -exon_overlap_fraction,
    gene_index
  )

  ranked <- score[
    ,
    {

      best <- .SD[1L]

      runner <- if (.N > 1L) {
        .SD[2L]
      } else {
        NULL
      }

      tie <- (
        !is.null(runner) &&
          runner$tier == best$tier &&
          (
            best$exon_overlap_fraction -
              runner$exon_overlap_fraction
          ) < MIN_WINNER_MARGIN
      )

      .(
        gene_index = best$gene_index,
        tier = best$tier,
        exon_overlap_fraction = best$exon_overlap_fraction,
        n_junctions = best$n_junctions,
        n_supported_junctions = best$n_supported_junctions,
        candidate_gene_count = .N,
        ambiguous = tie
      )

    },
    by = transcript_id
  ]

  ranked[
    ,
    annotation_status := fifelse(
      tier == 0L,
      "insufficient_exon_support",
      fifelse(
        ambiguous,
        "ambiguous_gene_assignment",
        fifelse(
          tier == 2L,
          "junction_supported_gene",
          "provisional_exon_supported_gene"
        )
      )
    )
  ]

  ranked[
    ,
    `:=`(
      gencode_gene_id = genes$gencode_gene_id[gene_index],
      gene_name = genes$gene_name[gene_index]
    )
  ]

  ranked[
    annotation_status %chin% c(
      "insufficient_exon_support",
      "ambiguous_gene_assignment"
    ),
    `:=`(
      gencode_gene_id = NA_character_,
      gene_name = NA_character_
    )
  ]

  annotation <- merge(
    iso_tx,
    ranked[
      ,
      .(
        transcript_id,
        gencode_gene_id,
        gene_name,
        annotation_status,
        exon_overlap_fraction,
        n_junctions,
        n_supported_junctions,
        candidate_gene_count
      )
    ],
    by = "transcript_id",
    all.x = TRUE
  )

  annotation[
    is.na(annotation_status),
    annotation_status := "no_same_strand_exon_overlap"
  ]

  annotation <- unique(
    annotation,
    by = "transcript_id"
  )

  # Include transcripts missing from the GTF with NA annotations.
  annotation <- merge(
    data.table(transcript_id = result_ids),
    annotation,
    by = "transcript_id",
    all.x = TRUE,
    sort = FALSE
  )

  annotation[
    is.na(annotation_status),
    annotation_status := "not_found_in_isomatch_gtf"
  ]

  check_annotation_map(
    annotation,
    result_ids
  )

  fwrite(
    annotation,
    MAP_FILE,
    sep = "\t"
  )

  log_msg("Saved annotation map: ", MAP_FILE)
}


# ============================================================================
# 7. ANNOTATION STATUS SUMMARY
# ============================================================================

status_summary <- annotation[
  ,
  .(
    n_transcripts = .N,
    n_with_gene_name = sum(
      !is.na(gene_name) & nzchar(gene_name)
    )
  ),
  by = annotation_status
]

setorder(
  status_summary,
  -n_transcripts
)

fwrite(
  status_summary,
  file.path(
    OUT_DIR,
    "annotation_status_summary.tsv"
  ),
  sep = "\t"
)

n_annotated <- sum(
  !is.na(annotation$gene_name) &
    nzchar(annotation$gene_name)
)

log_msg(
  "Gene names assigned: ",
  n_annotated,
  " / ",
  length(result_ids),
  " (",
  round(100 * n_annotated / length(result_ids), 2),
  "%)"
)


# ============================================================================
# 8. ANNOTATE ALL DTE RESULT FILES
# ============================================================================

log_msg("Annotating DTE comparison files...")

annotation_columns <- c(
  "transcript_id",
  "gencode_gene_id",
  "gene_name",
  "annotation_status",
  "exon_overlap_fraction",
  "n_junctions",
  "n_supported_junctions",
  "candidate_gene_count"
)

annotation_join <- annotation[
  ,
  ..annotation_columns
]

setkey(
  annotation_join,
  transcript_id
)

coverage_list <- vector(
  "list",
  length(result_files)
)

for (i in seq_along(result_files)) {

  f <- result_files[i]

  log_msg(
    "File ",
    i,
    "/",
    length(result_files),
    ": ",
    f
  )

  d <- fread(
    f,
    showProgress = FALSE
  )

  if (!"transcript_id" %in% names(d)) {
    stop("Missing transcript_id column in: ", f)
  }

  if (anyDuplicated(d$transcript_id)) {
    stop("Duplicate transcript IDs in: ", f)
  }

  original_names <- names(d)
  original_n <- nrow(d)

  # The DTE output already contains IsoMatch gene_id.
  # Retain it and add separate GENCODE annotation columns.
  new_columns <- setdiff(
    annotation_columns,
    "transcript_id"
  )

  if (any(new_columns %in% names(d))) {
    stop(
      "Input DTE file already has annotation columns: ",
      f
    )
  }

  # Direct lookup preserves original DESeq2 row order.
  idx <- match(
    d$transcript_id,
    annotation_join$transcript_id
  )

  for (col in new_columns) {
    set(
      d,
      j = col,
      value = annotation_join[[col]][idx]
    )
  }

  if (nrow(d) != original_n) {
    stop("Row count changed during annotation: ", f)
  }

  if (!all(original_names %in% names(d))) {
    stop("Original DTE columns were lost: ", f)
  }

  # Place gene names immediately after transcript_id and gene_id.
  first_columns <- c(
    "transcript_id",
    "gene_id",
    "gencode_gene_id",
    "gene_name",
    "annotation_status"
  )

  first_columns <- intersect(
    first_columns,
    names(d)
  )

  setcolorder(
    d,
    c(
      first_columns,
      setdiff(names(d), first_columns)
    )
  )

  # Preserve the comparison folder structure.
  relative <- substring(
    f,
    nchar(DTE_DIR) + 2L
  )

  dest_dir <- file.path(
    OUT_DIR,
    dirname(relative)
  )

  dir.create(
    dest_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  output_name <- paste0(
    sub(
      "\\.tsv(\\.gz)?$",
      "",
      basename(f)
    ),
    "_structure_annotated.tsv.gz"
  )

  outfile <- file.path(
    dest_dir,
    output_name
  )

  if (file.exists(outfile) &&
      !OVERWRITE_ANNOTATED_FILES) {
    stop("Output already exists: ", outfile)
  }

  fwrite(
    d,
    outfile,
    sep = "\t"
  )

  n_named <- sum(
    !is.na(d$gene_name) &
      nzchar(d$gene_name)
  )

  coverage_list[[i]] <- data.table(
    comparison = basename(dirname(f)),
    result_type = basename(f),
    n_transcripts = nrow(d),
    n_with_gene_name = n_named,
    pct_with_gene_name = if (nrow(d)) {
      round(100 * n_named / nrow(d), 2)
    } else {
      NA_real_
    },
    output_file = outfile
  )

  log_msg(
    "Saved ",
    outfile,
    " | named ",
    n_named,
    "/",
    nrow(d)
  )

  rm(d)
  invisible(gc())
}


# ============================================================================
# 9. SAVE COMPARISON-LEVEL COVERAGE AND README
# ============================================================================

coverage <- rbindlist(
  coverage_list,
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  coverage,
  file.path(
    OUT_DIR,
    "annotation_coverage_by_comparison.tsv"
  ),
  sep = "\t"
)

readme_lines <- c(
  "CWOW Oarfish DTE: GENCODE v38 structure-aware annotation",
  "",
  paste("Input DTE snapshot:", DTE_DIR),
  paste("Output directory:", OUT_DIR),
  paste("IsoMatch GTF:", ISOMATCH_GTF),
  paste("GENCODE GTF:", GENCODE_GTF),
  "",
  paste("Unique DTE transcripts:", length(result_ids)),
  paste("Transcripts assigned gene names:", n_annotated),
  paste("DTE result files processed:", length(result_files)),
  "",
  "Original DESeq2 results were not modified.",
  "Original transcript_id and gene_id columns were preserved.",
  "",
  "Added annotation columns:",
  "  gencode_gene_id",
  "  gene_name",
  "  annotation_status",
  "  exon_overlap_fraction",
  "  n_junctions",
  "  n_supported_junctions",
  "  candidate_gene_count",
  "",
  "Gene assignment:",
  "  Same-strand overlap of IsoMatch exons with GENCODE gene exons.",
  "  Splice-junction compatibility used to prioritize assignments.",
  "  Ambiguous or insufficiently supported genes remain unassigned.",
  "  Junction-supported does not mean an exact transcript match.",
  "",
  paste("Minimum exon overlap:", MIN_EXON_OVERLAP),
  paste("Minimum winner margin:", MIN_WINNER_MARGIN),
  "",
  "Results are annotated copies, not new differential analyses."
)

writeLines(
  readme_lines,
  file.path(
    OUT_DIR,
    "README_gene_annotation.txt"
  )
)

log_msg("ALL ANNOTATION FILES COMPLETED")
log_msg("Results saved to: ", OUT_DIR)

print(coverage)
