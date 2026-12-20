# 10 | CWOW candidate novel splicing events: structural discovery + event counts
# Run interactively in Posit Workbench. This is a CANDIDATE screen, not proof of cryptic splicing.
suppressPackageStartupMessages({library(data.table);library(GenomicRanges);library(IRanges);library(rtracklayer)})
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
ISO_GTF <- file.path(ROOT,'results/isomatch_outputs/04_confidence_filter_rescuedLR_274/moderate/CWOW_274_rescuedLR.confidence_filtered.gtf.gz')
# REQUIRED: point to the SAME hg38 GENCODE v38 comprehensive annotation GTF used for gene annotation.
GENCODE_GTF <- '/tgen_labs/jfryer/projects/references/human/GRCh38/gencode.v38.annotation.gtf'
COUNTS_RDS <- file.path(ROOT,'results/DTU_DRIMSeq_pairwise_prop01_gene5_samples10/DTU_counts_unfiltered.rds')
FALLBACK_COUNTS <- file.path(ROOT,'results/DTU_DRIMSeq/DTU_counts.rds')
META <- file.path(ROOT,'results/DTE_Oarfish_IsoMatchMerge/snapshot_20261012_174918/disease_model_metadata.tsv')
OUT <- file.path(ROOT,'results/CWOW_cryptic_splicing_events')
MIN_EVENT_READS <- 10             # total counts across donors
MIN_SUPPORTING_DONORS <- 3        # donors with >= MIN_READS_PER_DONOR
MIN_READS_PER_DONOR <- 2
MIN_GENE_READS_PER_DONOR <- 10    # informative gene expression
MIN_EXPRESSED_DONORS <- 10
MIN_GROUP_SUPPORT <- 2           # supporting donors in >=1 neuropathology group
MAX_EVENTS <- Inf                # change for pilot testing
# WARNING: candidate intron retention and first/last exon calls require orthogonal validation.
for (p in c(ISO_GTF,GENCODE_GTF,META)) if(!file.exists(p)) stop('Missing input: ',p)
cp <- c(COUNTS_RDS,FALLBACK_COUNTS); cp <- cp[file.exists(cp)][1]
if(is.na(cp)) stop('Missing unfiltered count checkpoint; do not use the DTU-filtered counts for discovery.')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
message('Reading unfiltered Oarfish count checkpoint: ',cp)
w <- as.data.table(readRDS(cp))
stopifnot(all(c('gene_id','feature_id') %in% names(w)))
w[,`:=`(gene_id=as.character(gene_id),feature_id=as.character(feature_id))]
if(anyDuplicated(w$feature_id)) stop('Duplicate transcript IDs in counts')
md <- fread(META); md[,sample_id:=as.character(sample_id)]
samples <- intersect(md$sample_id,names(w)); if(!length(samples)) stop('No matching samples')
md <- md[match(samples,sample_id)]; md[,group:=as.character(group)]
# Restrict structure parsing to transcripts observed in >=1 sample; avoid 1.3M transcript GTF explosion.
expressed <- w[rowSums(as.matrix(w[,..samples])>0)>0,feature_id]
message('Expressed transcripts to inspect: ',length(expressed))
parse_attr <- function(a,key) {
  m <- regexec(paste0('(?:^|;[[:space:]]*)',key,' "([^"]+)"'),a,perl=TRUE)
  z <- regmatches(a,m)
  vapply(z,function(q) if(length(q)>=2) q[2] else NA_character_,character(1))
}
# Streaming avoids rtracklayer import failing on exceptionally long IsoMatch GTF lines.
con <- if(grepl('\\.gz$',ISO_GTF)) gzfile(ISO_GTF,'rt') else file(ISO_GTF,'rt')
open(con)
chunks <- list(); k <- 0L; nline <- 0L
repeat {
  x <- readLines(con,n=50000L,warn=FALSE); if(!length(x)) break
  nline <- nline+length(x); x <- x[!startsWith(x,'#')]
  x <- x[grepl('\\texon\\t',x,fixed=FALSE)]; if(!length(x)) next
  # Parse transcript ID from GTF attribute; only retain expressed transcripts.
  a <- strsplit(x,'\t',fixed=TRUE)
  a <- a[lengths(a)>=9L]; if(!length(a)) next
  ids <- parse_attr(vapply(a,`[`,character(1),9L),'transcript_id')
  keep <- !is.na(ids) & ids %in% expressed
  if(!any(keep)) next
  a <- a[keep]; ids <- ids[keep]
  k <- k+1L
  chunks[[k]] <- data.table(feature_id=ids,
    seqnames=vapply(a,`[`,character(1),1L),
    start=as.integer(vapply(a,`[`,character(1),4L)),
    end=as.integer(vapply(a,`[`,character(1),5L)),
    strand=vapply(a,`[`,character(1),7L))
  if(k%%20L==0L) message('Retained exon chunks: ',k,'; lines: ',nline)
}
close(con)
if(!length(chunks)) stop('No expressed transcript exons found. Check GTF IDs.')
e <- unique(rbindlist(chunks)); rm(chunks);gc()
e <- merge(e,w[,.(feature_id,gene_id)],by='feature_id',all.x=TRUE,sort=FALSE)
e <- e[!is.na(gene_id) & start<=end & strand %in% c('+','-')]
setorder(e,feature_id,start,end)
e[,exon_index:=seq_len(.N),by=feature_id]
e[,n_exons:=.N,by=feature_id]
# GENCODE reference exons: use known annotation; match chromosome, strand, coordinates.
message('Importing GENCODE reference exons...')
ref <- rtracklayer::import(GENCODE_GTF,format='gtf',feature.type='exon')
refdt <- unique(data.table(seqnames=as.character(seqnames(ref)),start=start(ref),end=end(ref),
                           strand=as.character(strand(ref)),
                           ref_gene_id=as.character(mcols(ref)$gene_id),
                           ref_transcript_id=as.character(mcols(ref)$transcript_id)))
rm(ref);gc()
# Only reference exon boundaries on the same chromosome and strand are used.
# Known exact exon coordinates alone do not establish reference gene identity.
ref_ex <- unique(refdt[,.(seqnames,strand,start,end)])
ref_start <- unique(refdt[,.(seqnames,strand,start)])
ref_end <- unique(refdt[,.(seqnames,strand,end)])
setkey(ref_ex,seqnames,strand,start,end)
setkey(ref_start,seqnames,strand,start)
setkey(ref_end,seqnames,strand,end)
e[,exact_known:=!is.na(ref_ex[.SD,on=.(seqnames,strand,start,end),which=TRUE]),.SDcols=c('seqnames','strand','start','end')]
e[,start_known:=!is.na(ref_start[.SD,on=.(seqnames,strand,start),which=TRUE]),.SDcols=c('seqnames','strand','start')]
e[,end_known:=!is.na(ref_end[.SD,on=.(seqnames,strand,end),which=TRUE]),.SDcols=c('seqnames','strand','end')]
# Reference introns inferred from consecutive exons of EACH annotated transcript.
setorder(refdt,ref_transcript_id,start,end)
refdt[,`:=`(prev_end=data.table::shift(end),prev_tx=data.table::shift(ref_transcript_id)),by=ref_transcript_id]
intr <- unique(refdt[!is.na(prev_end) & start>prev_end+1L,
  .(seqnames,strand,istart=prev_end+1L,iend=start-1L)])
# Classify novel internal exons, alternative first/last exons, novel boundaries, retention.
# Structural classes are NOT mutually exclusive; event IDs include class and genomic coordinates.
e[,`:=`(is_first=exon_index==1L,is_last=exon_index==n_exons)]
e[,novel_internal:=!exact_known & !is_first & !is_last]
e[,novel_boundary:=!start_known | !end_known]
e[,novel_first:=!exact_known & ifelse(strand=='+',is_first,is_last)]
e[,novel_last:=!exact_known & ifelse(strand=='+',is_last,is_first)]
# A transcript exon overlapping a reference intron is a RETENTION CANDIDATE,
# not necessarily a fully retained intron; require exon spans full intron for this label.
# Avoid huge Cartesian overlap by GRanges findOverlaps, chromosome and strand aware.
q <- GRanges(seqnames=e$seqnames,ranges=IRanges(e$start,e$end),strand=e$strand)
r <- GRanges(seqnames=intr$seqnames,ranges=IRanges(intr$istart,intr$iend),strand=intr$strand)
h <- findOverlaps(q,r,ignore.strand=FALSE)
retained <- logical(nrow(e))
if(length(h)) {
  qi <- queryHits(h); ri <- subjectHits(h)
  retained[unique(qi[e$start[qi]<=intr$istart[ri] & e$end[qi]>=intr$iend[ri]])] <- TRUE
}
e[,retained_intron_candidate:=retained]
# One candidate event per (class, genomic exon interval, IsoMatch gene group).
classes <- c(novel_internal='novel_internal_exon',novel_boundary='novel_splice_site',
             novel_first='alternative_first_exon',novel_last='alternative_last_exon',
             retained_intron_candidate='intron_retention')
evlist <- lapply(names(classes),function(flag) {
  z <- e[get(flag)==TRUE,.(gene_id,feature_id,seqnames,start,end,strand)]
  if(!nrow(z)) return(NULL)
  z[,event_type:=classes[[flag]]]
  z
})
ev <- unique(rbindlist(evlist,fill=TRUE))
if(!nrow(ev)) stop('No candidate events found')
ev[,event_id:=paste(event_type,gene_id,seqnames,start,end,strand,sep='|')]
if(is.finite(MAX_EVENTS)) ev <- ev[event_id %in% head(unique(event_id),MAX_EVENTS)]
# Important: all isoforms of the same gene are provisional denominator for
# terminal/splice-site/retention events; this is GENE-LEVEL USAGE, not strict PSI.
# For internal exon candidates, require the comparator isoform to span the
# candidate exon genomic interval with flanking exons and lack that exon.
message('Building event-by-transcript inclusion matrix...')
inc <- unique(ev[,.(event_id,gene_id,feature_id)])
setkey(w,feature_id)
inc <- inc[feature_id %in% w$feature_id]
if(!nrow(inc)) stop('No events match count checkpoint')
# Summarize transcript-level counts for each event without expanding to a huge long table.
# Event inclusion is sum of Oarfish transcript counts for isoforms carrying that event.
mat <- as.matrix(w[,..samples]); storage.mode(mat) <- 'double'
gene_ix <- split(seq_len(nrow(w)),w$gene_id)
gene_counts <- lapply(gene_ix,function(ix) colSums(mat[ix,,drop=FALSE]))
tx_index <- setNames(seq_len(nrow(w)),w$feature_id)
events <- unique(inc[,.(event_id,gene_id)])
res <- vector('list',nrow(events)); audit <- vector('list',nrow(events))
for(i in seq_len(nrow(events))) {
  id <- events$event_id[i]; gene <- events$gene_id[i]
  ids <- inc[event_id==id,feature_id]; ix <- unname(tx_index[ids]); ix <- ix[!is.na(ix)]
  incl <- colSums(mat[ix,,drop=FALSE]); total <- gene_counts[[gene]]
  excl <- pmax(total-incl,0)
  valid <- total>=MIN_GENE_READS_PER_DONOR
  support <- incl>=MIN_READS_PER_DONOR & valid
  n_support <- sum(support); n_gene <- sum(valid)
  bygrp <- tapply(support,md$group,sum)
  pass <- sum(incl)>=MIN_EVENT_READS && n_support>=MIN_SUPPORTING_DONORS &&
          n_gene>=MIN_EXPRESSED_DONORS && any(bygrp>=MIN_GROUP_SUPPORT)
  audit[[i]] <- data.table(event_id=id,gene_id=gene,n_total_inclusion=sum(incl),
      n_supporting_donors=n_support,n_gene_expressed_donors=n_gene,
      max_group_support=max(bygrp),pass=pass)
  if(pass) res[[i]] <- data.table(event_id=id,gene_id=gene,sample_id=samples,
      group=md$group,inclusion=incl,exclusion=excl,total=total,
      usage=ifelse(total>0,incl/total,NA_real_),informative=valid)
  if(i%%5000L==0L) message('Screened ',i,'/',nrow(events),' candidate events')
}
audit <- rbindlist(audit); fwrite(audit,file.path(OUT,'event_filter_audit.tsv.gz'),sep='\t')
pass_ids <- audit[pass==TRUE,event_id]
events <- events[event_id %in% pass_ids]
inc <- inc[event_id %in% pass_ids]
usage <- rbindlist(Filter(Negate(is.null),res),fill=TRUE)
if(!nrow(usage)) stop('No events pass event-level filters; inspect event_filter_audit.tsv.gz')
fwrite(unique(ev[event_id %in% pass_ids]),file.path(OUT,'candidate_event_structures.tsv.gz'),sep='\t')
fwrite(inc,file.path(OUT,'event_including_transcripts.tsv.gz'),sep='\t')
fwrite(usage,file.path(OUT,'event_donor_usage.tsv.gz'),sep='\t')
fwrite(e[e$feature_id %in% inc$feature_id],file.path(OUT,'candidate_transcript_exons.tsv.gz'),sep='\t')
fwrite(md,file.path(OUT,'analysis_metadata.tsv'),sep='\t')
message('DONE: ',length(pass_ids),' candidate events retained. Output: ',OUT)
message('CAUTION: event_donor_usage is gene-normalized inclusion proxy, NOT junction-defined PSI.')
