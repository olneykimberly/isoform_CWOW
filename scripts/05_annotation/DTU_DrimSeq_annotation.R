# 05 | Annotate completed DRIMSeq DTU results using existing validated GENCODE mappings.
# Interactive Posit Workbench; no model refitting; safe while TDP43 is still running.
suppressPackageStartupMessages(library(data.table))
ROOT <- '/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW'
DTU <- file.path(ROOT,'results/DTU_DRIMSeq_pairwise_prop01_gene5_samples10')
OUT <- file.path(DTU,'GENCODE_annotated')
MAP_CANDIDATES <- c(
  file.path(ROOT,'results/isomatch_outputs/05_DTE_DTU/GENCODE_structure_aware/moderate/IsoMatch_to_GENCODE_structure_aware.tsv.gz'),
  file.path(ROOT,'results/DTU_satuRn_pairwise_prop01_gene5_samples10/GENCODE_annotated/DTU_transcript_GENCODE_mapping.tsv.gz'))
COMPS <- c('AD_vs_CONTROL','LBD_S_vs_CONTROL','LBD_AS_vs_CONTROL','LBD_ATS_vs_CONTROL',
           'LBD_S_vs_AD','LBD_AS_vs_AD','LBD_ATS_vs_AD',
           'LBD_AS_vs_LBD_S','LBD_ATS_vs_LBD_S','LBD_ATS_vs_LBD_AS',
           'TDP43_positive_vs_negative')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
first_col <- function(cols,candidates) { x<-intersect(candidates,cols);if(length(x)) x[1] else NA_character_ }
# Merge only unique, non-conflicting annotations; priority is the structure-aware map.
map_list <- list()
for (f in MAP_CANDIDATES[file.exists(MAP_CANDIDATES)]) {
  message('Reading annotation: ',f)
  h <- names(fread(f,nrows=0))
  tx <- first_col(h,c('transcript_id','feature_id','merged_isoform_id','isoform_id'))
  gn <- first_col(h,c('gene_name','gencode_gene_name','gene_symbol','GENCODE_gene_name'))
  gid <- first_col(h,c('gencode_gene_id','GENCODE_gene_id','reference_gene_id','ensembl_gene_id'))
  if (is.na(tx) || (is.na(gn) && is.na(gid))) {warning('Skipping map with unsupported columns: ',f);next}
  cols <- unique(na.omit(c(tx,gn,gid,'mapping_method')))
  cols <- intersect(cols,h)
  x <- fread(f,select=cols)
  setnames(x,tx,'feature_id')
  if(!is.na(gn)) setnames(x,gn,'gene_name') else x[,gene_name:=NA_character_]
  if(!is.na(gid)) setnames(x,gid,'gencode_gene_id') else x[,gencode_gene_id:=NA_character_]
  if(!'mapping_method'%in%names(x)) x[,mapping_method:=basename(f)]
  x <- x[,.(feature_id=as.character(feature_id),gene_name=as.character(gene_name),
             gencode_gene_id=as.character(gencode_gene_id),mapping_method=as.character(mapping_method))]
  x <- x[!is.na(feature_id) & nzchar(feature_id)]
  # An unmapped ISOMG label is not a GENCODE gene symbol.
  x[grepl('^ISOMG_',gene_name),gene_name:=NA_character_]
  x[grepl('^ISOMG_',gencode_gene_id),gencode_gene_id:=NA_character_]
  x <- unique(x)
  # Do not silently choose between conflicting annotations in the same source.
  conflict <- x[,.(n_symbols=uniqueN(na.omit(gene_name)),n_genes=uniqueN(na.omit(gencode_gene_id))),by=feature_id]
  bad <- conflict[n_symbols>1L | n_genes>1L,feature_id]
  if(length(bad)) {warning(length(bad),' conflicting transcript mappings excluded from ',f);x<-x[!feature_id%in%bad]}
  # Explicit indexing avoids S4Vectors::first() masking issues.
  x <- x[, .(gene_name={v<-unique(na.omit(gene_name));if(length(v)) v[1] else NA_character_},
             gencode_gene_id={v<-unique(na.omit(gencode_gene_id));if(length(v)) v[1] else NA_character_},
             mapping_method=mapping_method[1L]),by=feature_id]
  x <- x[!is.na(gene_name) | !is.na(gencode_gene_id)]
  map_list[[length(map_list)+1L]] <- x
}
if(!length(map_list)) stop('No usable GENCODE map found. Edit MAP_CANDIDATES to an existing validated mapping file.')
map <- rbindlist(map_list)
# Priority: first source listed; never override an earlier valid match.
map <- map[!duplicated(feature_id)]
fwrite(map,file.path(OUT,'DRIMSeq_GENCODE_mapping_used.tsv.gz'),sep='\t')
summary <- list()
for(nm in COMPS) {
  src <- file.path(DTU,nm)
  ff <- file.path(src,'DTU_transcript_results.tsv.gz')
  gf <- file.path(src,'DTU_gene_results.tsv.gz')
  if(!file.exists(ff) || !file.exists(gf)) {message('SKIP unfinished: ',nm);next}
  dest <- file.path(OUT,nm);dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  f <- fread(ff);g <- fread(gf)
  stopifnot(all(c('feature_id','gene_id','padj')%in%names(f)),all(c('gene_id','padj')%in%names(g)))
  if(anyDuplicated(f$feature_id)) stop('Duplicate feature_id in ',nm)
  f <- merge(f,map,by='feature_id',all.x=TRUE,sort=FALSE)
  # A gene may have several transcripts: gene-level symbol only if unambiguous.
  by_gene <- f[,.(gencode_gene_id={v<-unique(na.omit(gencode_gene_id));if(length(v)==1L)v else NA_character_},
                   gene_name={v<-unique(na.omit(gene_name));if(length(v)==1L)v else NA_character_},
                   n_distinct_symbols=uniqueN(na.omit(gene_name))),by=gene_id]
  g <- merge(g,by_gene,by='gene_id',all.x=TRUE,sort=FALSE)
  fwrite(f,file.path(dest,'DTU_transcript_results_GENCODE.tsv.gz'),sep='\t')
  fwrite(g,file.path(dest,'DTU_gene_results_GENCODE.tsv.gz'),sep='\t')
  summary[[nm]] <- data.table(comparison=nm,n_transcripts=nrow(f),
     n_annotated_transcripts=sum(!is.na(f$gene_name)),n_genes=nrow(g),
     n_annotated_genes=sum(!is.na(g$gene_name)),n_ambiguous_genes=sum(g$n_distinct_symbols>1,na.rm=TRUE))
  message('Annotated ',nm,': ',sum(!is.na(f$gene_name)),'/',nrow(f),' transcripts')
}
if(length(summary)) fwrite(rbindlist(summary),file.path(OUT,'annotation_coverage.tsv'),sep='\t')
message('DONE: ',OUT)
