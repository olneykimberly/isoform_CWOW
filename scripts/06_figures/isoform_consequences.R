# MAPT / SNCA / ITPKB: sequence-level ORF, translation, NMD and domain triage
# Run interactively in Posit Workbench. NO DESeq2 fitting.
# Input: isoform_structure.R output for the newest finished DTE snapshot (or SNAPSHOT_NAME).
# Outputs: <DTE snapshot>/DTE_Figures/isoform_structure_investigation/<GENE>/protein_consequences/
# Paths/style: cwow_plot_functions.R.
# Predictions are hypotheses, NOT proof of translation, toxicity, NMD or loss of function.

source('/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R')
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(IRanges)
  library(Biostrings)
  library(Rsamtools)
})
SNAPSHOT_NAME <- NULL   # NULL = newest finished 04a snapshot; or 'snapshot_<time>'
ATLAS <- file.path(dte_snapshot(SNAPSHOT_NAME),'DTE_Figures','isoform_structure_investigation')
# GENCODE_GTF (v38) comes from cwow_plot_functions.R
# REQUIRED: exact GRCh38 reference FASTA used with both GTFs; edit to an existing file.
GENOME_FASTA <- '/tgen_labs/jfryer/projects/references/human/GRCh38/GRCh38.primary_assembly.genome.fa'
# OPTIONAL domain TSV: gene_name, reference_transcript, domain_name, start_aa, end_aa
# Coordinates must refer to the translated reference protein of that transcript.
DOMAIN_TSV <- ''
GENES <- c('MAPT','SNCA','ITPKB')
MIN_ORF_AA <- 30L
MAX_ORFS_PER_TRANSCRIPT <- 10L
NMD_DISTANCE_NT <- 55L
CHUNK_SIZE <- 100000L

if(!file.exists(GENOME_FASTA))stop('Set GENOME_FASTA to an existing GRCh38 FASTA: ',GENOME_FASTA)
if(!file.exists(GENCODE_GTF))stop('Missing GENCODE GTF: ',GENCODE_GTF)
for(g in GENES)for(n in c('selected_exon_coordinates.tsv','selected_transcripts.tsv','DTE_disease_vs_control.tsv')){
 f<-file.path(ATLAS,g,n);if(!file.exists(f))stop('Run unified atlas first; missing: ',f)
}
if(nzchar(DOMAIN_TSV) && !file.exists(DOMAIN_TSV))stop('Missing domain TSV: ',DOMAIN_TSV)
logit <- function(...)message(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),' | ',paste0(...,collapse=''))
getattr <- function(x,key){
 m<-regexec(paste0('(?:^|;)[[:space:]]*',key,'[[:space:]]+"([^"]+)"'),x,perl=TRUE)
 v<-regmatches(x,m);vapply(v,function(z)if(length(z)>1L)z[2] else NA_character_,character(1))
}
# Read only exon/CDS/stop_codon records for these genes, once.
read_ref <- function(path,genes){
 con<-if(grepl('\\.gz$',path))gzfile(path,'rt') else file(path,'rt');on.exit(close(con),add=TRUE)
 out<-list();j<-0L;total<-0L
 repeat{
  lines<-readLines(con,n=CHUNK_SIZE,warn=FALSE);if(!length(lines))break
  total<-total+length(lines)
  lines<-lines[grepl('\t(exon|CDS|stop_codon)\t',lines,perl=TRUE)]
  if(!length(lines))next
  syms<-getattr(lines,'gene_name');lines<-lines[syms %in% genes]
  if(!length(lines))next
  spl<-strsplit(lines,'\t',fixed=TRUE);spl<-spl[lengths(spl)>=9L]
  if(!length(spl))next
  z<-data.table(chr=vapply(spl,`[`,character(1),1),feature=vapply(spl,`[`,character(1),3),
    start=as.integer(vapply(spl,`[`,character(1),4)),end=as.integer(vapply(spl,`[`,character(1),5)),
    strand=vapply(spl,`[`,character(1),7),attributes=vapply(spl,`[`,character(1),9))
  z[,`:=`(gene_name=getattr(attributes,'gene_name'),reference_transcript=getattr(attributes,'transcript_id'))]
  z[,attributes:=NULL];j<-j+1L;out[[j]]<-z
 }
 logit('Scanned ',total,' GENCODE lines')
 if(!length(out))stop('No reference features found')
 unique(rbindlist(out))
}
ref<-read_ref(GENCODE_GTF,GENES)
fa<-Rsamtools::FaFile(GENOME_FASTA)
# Build .fai once if possible. A pre-indexed reference is recommended.
if(!file.exists(paste0(GENOME_FASTA,'.fai'))) {
 logit('FASTA index missing: attempting Rsamtools::indexFa()')
 Rsamtools::indexFa(GENOME_FASTA)
}
fa_index <- Rsamtools::scanFaIndex(fa)
chr_available <- as.character(GenomeInfoDb::seqnames(fa_index))

# GTF exons are 1-based inclusive; join in transcriptional order, then reverse complement
# each exon individually for negative-strand genes.
extract_spliced <- function(e){
 e<-unique(e[,.(chr,start,end,strand)]);stopifnot(nrow(e)>0L)
 if(uniqueN(e$chr)!=1L || uniqueN(e$strand)!=1L)stop('Mixed chr/strand in transcript')
 st<-e$strand[1];if(!st %in% c('+','-'))stop('Unknown strand')
 if(!e$chr[1] %in% chr_available)stop('Chromosome absent from FASTA: ',e$chr[1],'; check chr naming')
 setorder(e,start);if(st=='-')e<-e[.N:1L]
 gr<-GenomicRanges::GRanges(seqnames=e$chr,ranges=IRanges::IRanges(e$start,e$end))
 parts<-as.character(Rsamtools::scanFa(fa,param=gr))
 if(st=='-')parts<-as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(parts)))
 paste0(parts,collapse='')
}
# 1-based spliced coordinate for an oriented genomic base; NA if not in exons.
genome_to_tx <- function(e,pos){
 e<-unique(e[,.(start,end,strand)]);st<-unique(e$strand)
 setorder(e,start);if(st=='-')e<-e[.N:1L]
 cum<-c(0L,head(cumsum(e$end-e$start+1L),-1L))
 i<-which(e$start<=pos & e$end>=pos)
 if(length(i)!=1L)return(NA_integer_)
 as.integer(cum[i]+if(st=='+')pos-e$start[i]+1L else e$end[i]-pos+1L)
}
# Complete AUG-initiated ORFs; optional partial ORF calls are intentionally excluded.
find_orfs <- function(seq){
 n<-nchar(seq);starts<-gregexpr('ATG',seq,fixed=TRUE)[[1]]
 if(starts[1]<0L)return(data.table())
 out<-list();k<-0L
 for(s in starts){
  if(s+2L>n)next
  # An AUG too close to the transcript end has no room for a downstream stop codon.
  if(s+3L > n-2L)next
  stops<-seq.int(s+3L,n-2L,by=3L)
  if(!length(stops))next
  trip<-substring(seq,stops,stops+2L)
  hit<-which(trip %in% c('TAA','TAG','TGA'))
  if(!length(hit))next
  stop_start<-stops[hit[1]];end<-stop_start+2L
  aa<-(end-s+1L)/3L-1L
  if(aa<MIN_ORF_AA)next
  k<-k+1L;out[[k]]<-data.table(orf_start=s,orf_end=end,stop_start=stop_start,
      cds_length_nt=end-s+1L,protein_length_aa=as.integer(aa))
 }
 if(!length(out))return(data.table())
 ans<-unique(rbindlist(out));setorder(ans,-protein_length_aa,orf_start)
 ans[,orf_rank:=seq_len(.N)];ans[seq_len(min(nrow(ans),MAX_ORFS_PER_TRANSCRIPT))]
}
translate_orf <- function(seq,start,end){
 dna<-Biostrings::DNAString(substring(seq,start,end))
 as.character(Biostrings::translate(dna,if.fuzzy.codon='X'))
}
# Transcript-oriented last exon-exon junction lies at the end of the penultimate exon.
last_junction <- function(e){
 e<-unique(e[,.(start,end,strand)]);if(nrow(e)<2L)return(NA_integer_)
 st<-unique(e$strand);setorder(e,start);if(st=='-')e<-e[.N:1L]
 as.integer(sum(head(e$end-e$start+1L,-1L)))
}
# Conservatively classify NMD: distance from stop codon end to final exon junction.
nmd_call <- function(stop_end,last_junction){
 if(is.na(last_junction))return('Single-exon / EJC-rule not applicable')
 if(stop_end < last_junction-NMD_DISTANCE_NT)return('Candidate NMD: PTC >55 nt upstream of last junction')
 'Not predicted by 50-55 nt exon-junction rule'
}
# Reference-guided CDS starts at annotated CDS start, ends at stop codon if present.
reference_cds <- function(ref_features,ref_exons){
 cds<-ref_features[feature=='CDS'];if(!nrow(cds))return(NULL)
 st<-unique(ref_exons$strand);if(length(st)!=1L)return(NULL)
 cds_seq<-extract_spliced(cds[,.(chr,start,end,strand)])
 # GENCODE GTF generally stores the stop codon separately from CDS.
 stop<-ref_features[feature=='stop_codon']
 stop_seq<-if(nrow(stop))extract_spliced(stop[,.(chr,start,end,strand)]) else ''
 complete<-paste0(cds_seq,stop_seq)
 if(nchar(complete)%%3L!=0L)return(list(seq=complete,protein=NA_character_,valid=FALSE))
 prot<-as.character(Biostrings::translate(Biostrings::DNAString(complete),if.fuzzy.codon='X'))
 list(seq=complete,protein=prot,valid=startsWith(complete,'ATG') && endsWith(prot,'*'))
}
# Read optional domain coordinates; no automatic online queries.
domains<-if(nzchar(DOMAIN_TSV))fread(DOMAIN_TSV) else data.table()
if(nrow(domains) && !all(c('gene_name','reference_transcript','domain_name','start_aa','end_aa') %in% names(domains)))
 stop('DOMAIN_TSV must have gene_name,reference_transcript,domain_name,start_aa,end_aa')

for(gene in GENES){
 gd<-file.path(ATLAS,gene);od<-file.path(gd,'protein_consequences')
 dir.create(od,recursive=TRUE,showWarnings=FALSE)
 logit('Starting ',gene)
 iso<-fread(file.path(gd,'selected_exon_coordinates.tsv'))
 sel<-fread(file.path(gd,'selected_transcripts.tsv'))
 dte<-fread(file.path(gd,'DTE_disease_vs_control.tsv'))
 iso<-unique(iso[,.(transcript_id,chr=as.character(seqnames),start=as.integer(start),end=as.integer(end),strand)])
 sig_ids<-unique(dte[!is.na(padj) & padj<0.05,transcript_id])
 ids<-unique(c(sig_ids,sel$transcript_id))
 ids<-intersect(ids,iso$transcript_id)
 re<-ref[gene_name==gene & feature=='exon']
 if(!length(ids)||!nrow(re)){logit('Skipping ',gene,': missing transcripts/reference');next}
 # Match reference by exact intron chain first, then shared junctions and exon overlap.
 junction_keys<-function(e){
  e<-unique(e[,.(start,end)]);setorder(e,start)
  if(nrow(e)<2L)return(character())
  paste(head(e$end,-1L),tail(e$start,-1L),sep=':')
 }
 ref_ids<-unique(re$reference_transcript)
 ref_cds_cache<-new.env(parent=emptyenv())
 get_ref_cds<-function(rid){
  if(!exists(rid,envir=ref_cds_cache,inherits=FALSE)){
   rr<-ref[gene_name==gene & reference_transcript==rid]
   assign(rid,tryCatch(reference_cds(rr,re[reference_transcript==rid]),error=function(e)NULL),envir=ref_cds_cache)
  }
  get(rid,envir=ref_cds_cache)
 }
 summaries<-list();all_orfs<-list();domain_rows<-list();seq_records<-character();prot_records<-character()
 for(id in ids){
  ie<-iso[transcript_id==id];if(!nrow(ie))next
  seq<-tryCatch(extract_spliced(ie),error=function(e){logit('Sequence error ',id,': ',conditionMessage(e));NA_character_})
  if(is.na(seq))next
  seq_records<-c(seq_records,paste0('>',id,'\n',seq))
  keys<-junction_keys(ie)
  scores<-rbindlist(lapply(ref_ids,function(rid){
   ee<-re[reference_transcript==rid]
   if(!nrow(ee)||uniqueN(ee$strand)!=1L||ee$strand[1]!=ie$strand[1]||ee$chr[1]!=ie$chr[1])return(NULL)
   rk<-junction_keys(ee)
   overlap<-sum(vapply(seq_len(nrow(ie)),function(i)sum(pmax(0L,pmin(ie$end[i],ee$end)-pmax(ie$start[i],ee$start)+1L)),numeric(1)))
   data.table(reference_transcript=rid,exact_chain=identical(keys,rk),shared_junctions=sum(keys %in% rk),overlap_bp=overlap)
  }),fill=TRUE)
  if(!nrow(scores))next
  setorder(scores,-exact_chain,-shared_junctions,-overlap_bp)
  # Prefer a coding reference among equally matched intron chains/junctions/overlap.
  top<-scores[1];tied<-scores[exact_chain==top$exact_chain & shared_junctions==top$shared_junctions & overlap_bp==top$overlap_bp]
  if(nrow(tied)>1L){tied[,has_cds:=vapply(reference_transcript,function(rid)!is.null(get_ref_cds(rid)),logical(1))];setorder(tied,-has_cds);top<-tied[1]}
  rid<-top$reference_transcript;rc<-get_ref_cds(rid)
  refseq<-if(is.null(rc))NA_character_ else rc$seq
  refprot<-if(is.null(rc))NA_character_ else rc$protein
  orfs<-find_orfs(seq)
  # Select exact reference CDS when present (even if another ORF is longer).
  exact_ref_pos<-if(!is.na(refseq)&&nchar(refseq)>0L)regexpr(refseq,seq,fixed=TRUE)[1] else -1L
  selection<-'No complete AUG-to-stop ORF above minimum length'
  chosen<-NULL
  if(exact_ref_pos>0L && !is.null(rc) && isTRUE(rc$valid)){
   chosen<-data.table(orf_start=exact_ref_pos,orf_end=exact_ref_pos+nchar(refseq)-1L,
     stop_start=exact_ref_pos+nchar(refseq)-3L,cds_length_nt=nchar(refseq),
     protein_length_aa=nchar(refprot)-1L,orf_rank=0L)
   selection<-'Exact GENCODE CDS sequence retained (reference-guided)'
  }else if(nrow(orfs)){
   chosen<-orfs[1];selection<-'Longest complete AUG-to-stop ORF (exploratory)'
  }
  if(nrow(orfs)){
   orfs[,`:=`(gene_name=gene,transcript_id=id,reference_transcript=rid,
                  predicted_protein=vapply(seq_len(.N),function(i)translate_orf(seq,orf_start[i],orf_end[i]),character(1)))]
   all_orfs[[length(all_orfs)+1L]]<-orfs
  }
  lastj<-last_junction(ie)
  if(is.null(chosen)){
   summaries[[length(summaries)+1L]]<-data.table(gene_name=gene,transcript_id=id,
    reference_transcript=rid,exact_reference_intron_chain=top$exact_chain,
    shared_junctions=top$shared_junctions,transcript_length_nt=nchar(seq),
    reference_CDS_exactly_retained=FALSE,orf_selection=selection,orf_start=NA_integer_,orf_end=NA_integer_,
    protein_length_aa=NA_integer_,reference_protein_length_aa=if(is.na(refprot))NA_integer_ else nchar(refprot)-1L,
    protein_identical_to_reference=NA,protein_difference='No complete candidate ORF',
    last_exon_junction_tx_position=lastj,stop_to_last_junction_nt=NA_integer_,
    nmd_rule_prediction='No candidate ORF to evaluate')
   next
  }
  chosen_prot<-translate_orf(seq,chosen$orf_start,chosen$orf_end)
  prot_records<-c(prot_records,paste0('>',id,'|',selection,'\n',chosen_prot))
  same<-if(is.na(refprot))NA else identical(chosen_prot,refprot)
  relation<-if(is.na(refprot))'Reference protein unavailable' else if(isTRUE(same))'Identical amino acid sequence' else if(grepl(sub('\\*$','',chosen_prot),refprot,fixed=TRUE))'Candidate is contiguous subsequence of reference' else 'Different predicted amino acid sequence; alignment needed'
  stop_end<-chosen$orf_end
  distance<-if(is.na(lastj))NA_integer_ else as.integer(lastj-stop_end)
  summaries[[length(summaries)+1L]]<-data.table(gene_name=gene,transcript_id=id,
    reference_transcript=rid,exact_reference_intron_chain=top$exact_chain,
    shared_junctions=top$shared_junctions,transcript_length_nt=nchar(seq),
    reference_CDS_exactly_retained=exact_ref_pos>0L,
    orf_selection=selection,orf_start=chosen$orf_start,orf_end=chosen$orf_end,
    protein_length_aa=chosen$protein_length_aa,
    reference_protein_length_aa=if(is.na(refprot))NA_integer_ else nchar(refprot)-1L,
    protein_identical_to_reference=same,protein_difference=relation,
    last_exon_junction_tx_position=lastj,stop_to_last_junction_nt=distance,
    nmd_rule_prediction=nmd_call(stop_end,lastj))
  # Domain status: only assert 'retained' when the entire predicted protein is identical.
  # For other proteins report 'requires protein alignment'; do not infer domain loss from length.
  if(nrow(domains)){
   dd<-domains[gene_name==gene & reference_transcript==rid]
   if(nrow(dd)){
    dd<-copy(dd);dd[,`:=`(transcript_id=id,
      domain_status=if(isTRUE(same))'Retained: exact reference protein' else 'Unresolved: align protein / rescan InterPro')]
    domain_rows[[length(domain_rows)+1L]]<-dd
   }
  }
 }
 if(!length(summaries)){logit('No interpretable sequences for ',gene);next}
 summary<-rbindlist(summaries,fill=TRUE)
 sig<-dte[!is.na(padj) & padj<0.05,.(significant_comparisons=paste(comparison,collapse=';'),
   max_abs_shrunken_LFC=if(all(is.na(log2FC_shrunken)))NA_real_ else max(abs(log2FC_shrunken),na.rm=TRUE)),by=transcript_id]
 summary<-merge(summary,sig,by='transcript_id',all.x=TRUE)
 summary[,candidate_interpretation:=fcase(
   protein_identical_to_reference==TRUE,'Reference protein compatible; prioritize UTR / RNA regulation',
   grepl('Longest complete',orf_selection),'Alternative ORF predicted; validate translation and domains',
   is.na(orf_start),'No qualifying complete ORF; coding potential unresolved',
   default='Protein differs or unresolved; experimental validation needed')]
 fwrite(summary,file.path(od,'01_ORF_protein_NMD_summary.tsv'),sep='\t')
 if(length(all_orfs))fwrite(rbindlist(all_orfs,fill=TRUE),file.path(od,'02_all_candidate_ORFs.tsv'),sep='\t')
 if(length(domain_rows))fwrite(rbindlist(domain_rows,fill=TRUE),file.path(od,'03_reference_domain_compatibility.tsv'),sep='\t')
 writeLines(seq_records,file.path(od,'04_spliced_transcript_sequences.fasta'))
 if(length(prot_records))writeLines(prot_records,file.path(od,'05_predicted_proteins.fasta'))
 pdat<-summary[!is.na(protein_length_aa)]
 if(nrow(pdat)){
  pdat[,transcript_id:=factor(transcript_id,levels=rev(transcript_id[order(protein_length_aa)]))]
  p<-ggplot(pdat,aes(x=transcript_id,y=protein_length_aa,fill=candidate_interpretation))+geom_col()+coord_flip()+
   # Reference-guided where exact CDS retained; otherwise exploratory longest ORF
   labs(title=paste(gene,'predicted ORF lengths'),x=NULL,y='Predicted amino acids',fill=NULL)+
   theme_cwow()
  save_plot(p,'06_predicted_ORF_lengths',width=3.6,height=0.12*nrow(pdat)+1.2,out_dir=od)
 }
 logit(gene,': wrote ',nrow(summary),' isoform summaries to ',od)
}
logit('DONE. Interpretation cautions: NMD is rule-based; domains require curated coordinates; toxicity and translation are NOT tested.')
