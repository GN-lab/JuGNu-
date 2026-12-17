#!/usr/bin/env Rscript
# Title: "Step 11d - Predict Retained-Intron Amino-Acid Sequences and Peptides"
# December 17, 2026 (documentation update) | Gaurav Raichand | The Institute of Cancer Research
#
# Purpose: Predict the amino-acid consequences of retaining one exact intron
#          in an annotated protein-coding transcript, using its native start
#          codon and reading frame. Generate 8-11mer peptides overlapping the
#          affected amino-acid region and absent from the matched WT protein.
#
# Input:   IR_candidates.tsv, IR_matrix.tsv and IR_measurements.tsv (Step 05e);
#          the corresponding reference GTF and indexed genomic FASTA.
# Output:  IR_AA.tsv, IR_CDS_map.tsv, IR_nmers.tsv, IR_sample_models.tsv,
#          IR_translation_QC.tsv, IR_proteins.fa and run provenance files.
#
# Sample support is taken from passing IR_matrix cells and verified against
# the same-sample IR depth and coverage measurements. Translation uses the
# reference genome. Normal-tissue specificity remains untested for IR events.
#
# Usage: Rscript 11d_IR_peptides.R [IR_dir annotation.gtf[.gz] genome.fa output_dir]

###########################################################################
#  Step 0: Load Packages --------------------------------------------------
###########################################################################

suppressPackageStartupMessages({library(data.table);library(Rsamtools);library(Biostrings)})

###########################################################################
#  Step 1: Standardize Chromosomes and Read Transcript Annotations --------
###########################################################################

ir_chr <- function(x) {x <- sub('^chr','',as.character(x));x[x=='M'] <- 'MT';x}
ir_attr <- function(x,key) {
  pattern <- paste0('(?:^|; *)',key,' "([^"]+)"')
  m <- regexec(pattern,x,perl=TRUE);v <- regmatches(x,m)
  vapply(v,function(z) if(length(z)>1L) z[2L] else NA_character_,character(1))
}
# Extract exons, CDS, start and stop codons for the requested transcripts.
read_IR_annotation <- function(path,ids) {
  targets <- tempfile();on.exit(unlink(targets))
  writeLines(unique(sub('\\.[0-9]+$','',ids)),targets)
  awk <- 'BEGIN {FS=OFS="\t"} NR==FNR {wanted[$1]=1;next}
  $3=="exon" || $3=="CDS" || $3=="start_codon" || $3=="stop_codon" {
    if(match($9,/transcript_id "[^"]+"/)) {
      tx=substr($9,RSTART+15,RLENGTH-16);sub(/\\.[0-9]+$/,"",tx);
      if(tx in wanted) print
    }
  }'
  reader <- if(grepl('\\.gz$',path)) 'gzip -dc' else 'cat'
  x <- fread(cmd=paste(reader,shQuote(path),'| awk',shQuote(awk),shQuote(targets),'-'),
    header=FALSE,sep='\t',quote='',na.strings='.',showProgress=FALSE)
  if(ncol(x)!=9L || !nrow(x)) stop('No requested transcript annotations in GTF')
  setnames(x,c('Chr','source','feature','start','end','score','Strand','phase','attributes'))
  x[,`:=`(Chr=ir_chr(Chr),ENST=ir_attr(attributes,'transcript_id'),
    Gene=ir_attr(attributes,'gene_name'),ensg=ir_attr(attributes,'gene_id'),
    biotype=ir_attr(attributes,'transcript_type'),exon_idx=as.integer(ir_attr(attributes,'exon_number')))]
  missing_type <- is.na(x$biotype)
  x[missing_type,biotype:=ir_attr(attributes,'transcript_biotype')]
  unique(x[,.(Chr,feature,start,end,Strand,phase,ENST,Gene,ensg,biotype,exon_idx)])
}

###########################################################################
#  Step 2: Map Coding Features to Spliced Transcript Coordinates ----------
###########################################################################

# Expected transcript-model failures are captured in the translation QC table.
ir_fail <- function(reason) {
  err <- simpleError(reason);class(err) <- c('IR_model_error',class(err));stop(err)
}
# Map GTF features to the SAME full spliced transcript, including split codons.
ir_tx_features <- function(features,exons) {
  ans <- lapply(seq_len(nrow(features)),function(i) {
    f <- features[i];hit <- which(exons$start<=f$start & exons$end>=f$end)
    if(length(hit)!=1L) ir_fail('feature_not_in_one_exon')
    e <- exons[hit]
    lo <- if(e$Strand=='+') e$tx_start+f$start-e$start else e$tx_start+e$end-f$end
    data.table(lo=lo,hi=lo+f$end-f$start,phase=as.integer(f$phase))
  })
  if(!length(ans)) ir_fail('missing_coding_features')
  x <- unique(rbindlist(ans));setorder(x,lo);x
}

###########################################################################
#  Step 3: Reconstruct WT and Retained-Intron Protein Models --------------
###########################################################################

build_IR_model <- function(event,annotation,get_sequence) {
  a <- annotation
  # Validate the transcript and locate the exact intron -------------------
  if(event$Chr=='MT') ir_fail('mitochondrial_translation_not_supported')
  ex <- unique(a[feature=='exon']);if(nrow(ex)<2L) ir_fail('not_multiexon')
  if(uniqueN(ex$Chr)!=1L || uniqueN(ex$Strand)!=1L || ex$Chr[1]!=event$Chr || ex$Strand[1]!=event$Strand)
    ir_fail('transcript_locus_mismatch')
  if(!all(ex$biotype=='protein_coding')) ir_fail('not_protein_coding')
  setorder(ex,start);if(any(head(ex$end,-1L)>=tail(ex$start,-1L))) ir_fail('overlapping_exons')
  left <- which(ex$end==event$Start);right <- which(ex$start==event$End+1L)
  if(length(left)!=1L || length(right)!=1L || right!=left+1L) ir_fail('intron_not_between_adjacent_exons')
  # Order exons 5-prime to 3-prime and construct the spliced WT sequence.
  if(event$Strand=='-') setorder(ex,-start)
  ex[,`:=`(width=end-start+1L,exon_idx=seq_len(.N))]
  ex[,tx_end:=cumsum(width)];ex[,tx_start:=tx_end-width+1L]
  ex[,seq:=vapply(seq_len(.N),function(i) get_sequence(Chr[i],start[i],end[i],Strand[i]),character(1))]
  if(any(nchar(ex$seq)!=ex$width)) ir_fail('reference_exon_length_mismatch')
  tx <- paste0(ex$seq,collapse='')

  # Validate the annotated reading frame and WT open reading frame --------
  cds <- ir_tx_features(a[feature=='CDS'],ex)
  start <- ir_tx_features(a[feature=='start_codon'],ex)
  stop <- ir_tx_features(a[feature=='stop_codon'],ex)
  start_pos <- unlist(Map(seq.int,start$lo,start$hi));stop_pos <- unlist(Map(seq.int,stop$lo,stop$hi))
  coding_start <- min(cds$lo);coding_stop <- max(stop$hi)
  if(!identical(as.integer(start_pos),as.integer(seq.int(coding_start,length.out=3L))) ||
     !identical(as.integer(stop_pos),as.integer(seq.int(coding_stop-2L,coding_stop)))) ir_fail('incomplete_start_or_stop_annotation')
  if(anyNA(cds$phase) || cds$phase[1]!=0L ||
     any(cds$phase!=c(0L,(3L-head(cumsum(cds$hi-cds$lo+1L),-1L)%%3L)%%3L))) ir_fail('CDS_phase_mismatch')
  if(nrow(cds)>1L && any(tail(cds$lo,-1L)!=head(cds$hi,-1L)+1L)) ir_fail('discontinuous_CDS')
  if(!(max(cds$hi) %in% c(coding_stop,coding_stop-3L)) || (coding_stop-coding_start+1L)%%3L!=0L)
    ir_fail('CDS_stop_coordinate_mismatch')
  wt_dna <- substr(tx,coding_start,coding_stop)
  if(grepl('[^ACGT]',wt_dna)) ir_fail('ambiguous_reference_CDS')
  wt_full <- as.character(translate(DNAString(wt_dna)))
  if(!startsWith(wt_full,'M') || !endsWith(wt_full,'*') || grepl('*',substr(wt_full,1,nchar(wt_full)-1),fixed=TRUE))
    ir_fail('invalid_reference_ORF')

  # Insert the retained intron and translate from the native ATG ----------
  up <- if(event$Strand=='+') which(ex$end==event$Start) else which(ex$start==event$End+1L)
  down <- up+1L;insertion <- ex$tx_end[up]
  # Only introns inside the translated coding region; UTR events remain audited.
  if(insertion<coding_start || insertion>=coding_stop-2L) ir_fail('intron_outside_CDS')
  intron <- get_sequence(event$Chr,event$Start+1L,event$End,event$Strand)
  if(nchar(intron)!=event$End-event$Start) ir_fail('reference_intron_length_mismatch')
  alt_tx <- paste0(substr(tx,1L,insertion),intron,substr(tx,insertion+1L,nchar(tx)))
  alt_tail <- substr(alt_tx,coding_start,nchar(alt_tx))
  if(substr(alt_tail,1L,3L)!='ATG') ir_fail('retention_disrupts_annotated_start')
  # Translate complete codons through the first in-frame stop codon.
  ncodons <- nchar(alt_tail)%/%3L
  alt_full <- as.character(translate(DNAString(substr(alt_tail,1L,ncodons*3L)),if.fuzzy.codon='solve'))
  first_stop <- regexpr('*',alt_full,fixed=TRUE)[1L]
  if(first_stop<1L) ir_fail('no_stop_before_transcript_end')
  alt_aa <- substr(alt_full,1L,first_stop-1L)
  alt_dna <- substr(alt_tail,1L,first_stop*3L)
  if(grepl('[^ACGT]',alt_dna)) ir_fail('ambiguous_reference_alt_ORF')

  # Identify the amino-acid region affected by intron retention -----------
  before <- insertion-coding_start+1L;intron_length <- nchar(intron)
  affected_start <- before%/%3L+1L
  affected_end <- min(nchar(alt_aa),if(intron_length%%3L==0L) ceiling((before+intron_length)/3L) else nchar(alt_aa))
  wt_aa <- substr(wt_full,1L,nchar(wt_full)-1L)
  # Store the WT/ALT sequences, reading frame and stop-codon consequences.
  junc <- paste0('IR|chr',event$Chr,':',event$Strand,':',event$Start,'-',event$End)
  model <- data.table(junc.id=junc,event_id=junc,event_type='IR',source_id=event$event_id,
    symbol=ex$Gene[1],ensg=ex$ensg[1],enst=ex$ENST[1],enst.model=ex$ENST[1],
    aa.change=if(nchar(alt_aa)<nchar(wt_aa)) 'loss' else if(nchar(alt_aa)>nchar(wt_aa)) 'gain' else 'same_length',
    aa.seq.wt=wt_aa,aa.seq.alt=alt_aa,cds.seq.wt=wt_dna,cds.seq.alt=alt_dna,
    ln.wt=nchar(wt_aa),ln.alt=nchar(alt_aa),ln.diff=nchar(alt_aa)-nchar(wt_aa),
    fs=if(intron_length%%3L==0L) 'in-frame' else 'fs',sc=if(first_stop*3L<before+intron_length) 'PTC_in_intron' else 'first_stop',
    type='IR',note=paste0('retained.I',up,';up.E',up,'-down.E',down),check='pass',coord_check='pass',
    Chr=event$Chr,Start=event$Start,End=event$End,Strand=event$Strand,
    intron_length=intron_length,CDS_bases_before_intron=before,frame_at_intron=before%%3L,
    IR_cds_start=before+1L,IR_cds_end=before+intron_length,
    affected_aa_start=affected_start,affected_aa_end=affected_end,
    stop_cds_start=first_stop*3L-2L,sequence_source='reference_genome',
    normal_filter_status='not_tested')

  # Map the altered CDS back to exon and retained-intron segments ---------
  # Exact ALT CDS -> genomic segments; exon and retained-intron bases stay
  # distinguishable, including codons crossing either exon/intron boundary.
  segments <- rbindlist(list(
    ex[seq_len(up),.(start,end,Strand,segment_type='exon',exon_idx)],
    data.table(start=event$Start+1L,end=event$End,Strand=event$Strand,segment_type='retained_intron',exon_idx=NA_integer_),
    ex[seq.int(down,nrow(ex)),.(start,end,Strand,segment_type='exon',exon_idx)]))
  segments[,raw_hi:=cumsum(end-start+1L)-coding_start+1L]
  segments[,raw_lo:=raw_hi-(end-start)]
  segments[,`:=`(cds_start=pmax(1L,raw_lo),cds_end=pmin(first_stop*3L,raw_hi))]
  segments <- segments[cds_start<=cds_end]
  segments[,`:=`(genomic_start=ifelse(Strand=='+',start+cds_start-raw_lo,end-(cds_end-raw_lo)),
    genomic_end=ifelse(Strand=='+',start+cds_end-raw_lo,end-(cds_start-raw_lo)))]
  segments[,`:=`(junc.id=junc,event_id=junc,enst.model=ex$ENST[1],Chr=event$Chr)]
  segments <- segments[,.(event_id,junc.id,enst.model,Chr,Strand,segment_type,exon_idx,
    genomic_start,genomic_end,cds_start,cds_end)]
  if(sum(segments$cds_end-segments$cds_start+1L)!=nchar(alt_dna)) ir_fail('ALT_CDS_map_length_mismatch')
  attr(model,'CDS_map') <- segments
  model
}

###########################################################################
#  Step 4: Generate Novel 8-11mers and Map Peptides to the Genome ---------
###########################################################################

IR_nmers <- function(model) {
  rows <- list();seq <- model$aa.seq.alt;wt <- model$aa.seq.wt
  # Tile the altered amino-acid sequence into 8-, 9-, 10- and 11-mers.
  for(h in 8:11) {
    if(nchar(seq)<h) next
    pos <- seq_len(nchar(seq)-h+1L)
    # Retain peptides intersecting the affected amino-acid interval.
    pos <- pos[pos<=model$affected_aa_end & pos+h-1L>=model$affected_aa_start]
    if(!length(pos)) next
    pep <- substring(seq,pos,pos+h-1L)
    # Exclude WT-matching peptides and require standard amino acids.
    keep <- !vapply(pep,grepl,logical(1),x=wt,fixed=TRUE) & grepl('^[ACDEFGHIKLMNPQRSTVWY]+$',pep)
    if(!any(keep)) next
    pos <- pos[keep];z <- model[rep(1L,length(pos))]
    # Record peptide start/end positions and up to 30 AA of sequence flank.
    z[,`:=`(n_mer=pep[keep],aa_start=pos,aa_end=pos+h-1L,
      n_flank=substring(seq,pmax(1L,pos-30L),pos-1L),
      c_flank=substring(seq,pos+h,pmin(nchar(seq),pos+h+29L)))]
    # Convert peptide coordinates to CDS bases and strand-aware genomic blocks.
    map <- attr(model,'CDS_map')
    z[,`:=`(alt_cds_nt_start=3L*aa_start-2L,alt_cds_nt_end=3L*aa_end)]
    z[,genomic_blocks:=vapply(seq_len(.N),function(i) {
      lo <- z$alt_cds_nt_start[i];hi <- z$alt_cds_nt_end[i]
      blocks <- copy(map[cds_start<=hi & cds_end>=lo])
      a <- pmax(lo,blocks$cds_start)-blocks$cds_start
      b <- pmin(hi,blocks$cds_end)-blocks$cds_start
      starts <- ifelse(blocks$Strand=='+',blocks$genomic_start+a,blocks$genomic_end-b)
      ends <- ifelse(blocks$Strand=='+',blocks$genomic_start+b,blocks$genomic_end-a)
      if(sum(ends-starts+1L)!=3L*h) ir_fail('peptide_genomic_map_length_mismatch')
      paste0('chr',blocks$Chr,':',starts,'-',ends,':',blocks$Strand,collapse=';')
    },character(1))]
    rows[[length(rows)+1L]] <- z
  }
  if(length(rows)) rbindlist(rows) else {
    z <- model[0L];z[,`:=`(n_mer=character(),aa_start=integer(),aa_end=integer(),n_flank=character(),c_flank=character(),alt_cds_nt_start=integer(),alt_cds_nt_end=integer(),genomic_blocks=character())];z
  }
}

###########################################################################
#  Step 5: Load IR Candidates, Translate Models and Export Results --------
###########################################################################

run_IR_peptides <- function(args) {
  # Resolve configured input and output paths -----------------------------
  if(!length(args)) {
    root <- Sys.getenv('OUTPUT_DIR','results');ir <- Sys.getenv('IR_OUTPUT_DIR',file.path(root,'IR'))
    args <- c(ir,Sys.getenv('IRFINDER_GTF_GZ'),Sys.getenv('IRFINDER_GENOME_FASTA'),
      Sys.getenv('IR_PEPTIDE_OUTPUT_DIR',file.path(root,'IR_peptides')))
  }
  if(length(args)!=4L) stop('Usage: 11d_IR_peptides.R IR_dir annotation.gtf[.gz] genome.fa output_dir')
  ir <- args[1];gtf <- args[2];genome <- args[3];out <- args[4]
  paths <- c(file.path(ir,'IR_candidates.tsv'),file.path(ir,'IR_matrix.tsv'),file.path(ir,'IR_measurements.tsv'),gtf,genome,paste0(genome,'.fai'))
  if(!all(file.exists(paths))) stop('Missing IR table, GTF or indexed reference FASTA: ',paste(paths[!file.exists(paths)],collapse=', '))

  # Validate IR event identities and sample support -----------------------
  e <- fread(paths[1]);m <- fread(paths[2]);meas <- fread(paths[3])
  if(!all(c('event_id','ENST') %chin% names(e)) || anyDuplicated(e$event_id) || anyDuplicated(m$event_id) ||
     !setequal(e$event_id,m$event_id)) stop('IR candidate/matrix identifiers disagree')
  e[,`:=`(event_id=as.character(event_id),ENST=as.character(ENST))]
  m[,event_id:=as.character(event_id)]
  if(anyNA(e[,.(event_id,ENST)])) stop('Missing IR event or transcript IDs')
  samples <- setdiff(names(m),'event_id')
  if(!length(samples) || any(!is.na(unlist(m[,..samples])) & !unlist(m[,..samples]) %in% c(0,1))) stop('Invalid IR binary matrix')
  # Accept event/sample pairs from positive matrix cells only.
  support <- melt(m,id.vars='event_id',variable.name='sample',value.name='detected')[detected==1L]
  support[,sample:=as.character(sample)]
  if(any(!e$event_id %chin% support$event_id)) stop('Candidate has no passing sample')
  # Verify each positive matrix entry against the Step 05e depth/coverage data.
  if(!all(c('event_id','sample','IR_depth_pct','IR_cov_pct','pass') %chin% names(meas))) stop('Missing IR measurement fields')
  qc <- meas[,.(event_id,sample,IR_depth=IR_depth_pct,IR_cov=IR_cov_pct,pass)]
  if(anyDuplicated(qc[,.(event_id,sample)])) stop('Duplicate IR measurements')
  support <- merge(support,qc,by=c('event_id','sample'),all.x=TRUE)
  if(anyNA(support[,.(IR_depth,IR_cov,pass)]) || any(!support$pass | support$IR_depth<=60 | support$IR_cov<=85))
    stop('IR matrix positives disagree with agreed sample filters')
  # Parse the 0-based, half-open intron coordinates from each source ID.
  parts <- tstrsplit(e$event_id,':',fixed=TRUE)
  if(nrow(e) && length(parts)!=4L) stop('Invalid IR event ID')
  if(nrow(e)) e[,`:=`(Chr=ir_chr(parts[[1L]]),Start=as.integer(parts[[2L]]),End=as.integer(parts[[3L]]),Strand=parts[[4L]])]
  if(nrow(e) && (anyNA(e[,.(Chr,Start,End,Strand)]) || any(e$Start<0 | e$Start>=e$End) || any(!e$Strand %chin% c('+','-')))) stop('Invalid IR coordinates')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  audit <- list();models <- list();peptides <- list();maps <- list()

  # Load transcript models and indexed reference sequences ----------------
  if(nrow(e)) {
    ids <- unique(unlist(strsplit(e$ENST,';',fixed=TRUE)))
    a <- read_IR_annotation(gtf,ids);setindex(a,ENST)
    index <- scanFaIndex(FaFile(genome));aliases <- ir_chr(as.character(seqnames(index)))
    if(anyDuplicated(aliases)) stop('Ambiguous FASTA chromosome aliases')
    fa <- FaFile(genome);open(fa);on.exit(close(fa),add=TRUE)
    # Cache strand-oriented FASTA sequences by their genomic interval.
    sequence_cache <- new.env(hash=TRUE,parent=emptyenv())
    get_sequence <- function(chr,start,end,strand) {
      key <- paste(chr,start,end,strand,sep=':')
      if(exists(key,envir=sequence_cache,inherits=FALSE)) return(get(key,envir=sequence_cache))
      name <- as.character(seqnames(index))[match(ir_chr(chr),aliases)]
      if(is.na(name)) ir_fail('chromosome_not_in_reference')
      seq <- toupper(as.character(scanFa(fa,GRanges(name,IRanges(start,end)))[[1L]]))
      if(strand=='-') seq <- as.character(reverseComplement(DNAString(seq)))
      assign(key,seq,envir=sequence_cache);seq
    }
    # Read each unique exon/intron once, in one indexed FASTA batch. This
    # avoids thousands of repeated remote-file requests for transcript models.
    regions <- unique(rbindlist(list(a[feature=='exon',.(Chr,start,end,Strand)],
      e[,.(Chr,start=Start+1L,end=End,Strand)])))
    regions[,fasta_name:=as.character(seqnames(index))[match(Chr,aliases)]]
    regions <- regions[!is.na(fasta_name)]
    if(nrow(regions)) {
      sequences <- scanFa(fa,GRanges(regions$fasta_name,IRanges(regions$start,regions$end)))
      negative <- which(regions$Strand=='-')
      if(length(negative)) sequences[negative] <- reverseComplement(sequences[negative])
      sequences <- toupper(as.character(sequences))
      if(any(nchar(sequences)!=regions$end-regions$start+1L)) stop('Reference interval length mismatch')
      keys <- paste(regions$Chr,regions$start,regions$end,regions$Strand,sep=':')
      list2env(setNames(as.list(sequences),keys),envir=sequence_cache)
    }

    # Predict each candidate transcript and collect translation QC --------
    for(i in seq_len(nrow(e))) {
      event <- e[i];message('IR ',i,'/',nrow(e),' ',event$event_id)
      requested <- unique(strsplit(event$ENST,';',fixed=TRUE)[[1L]])
      for(tx in requested) {
        # Versioned IDs must match exactly; only unversioned IDs may match a base ID.
        found <- if(grepl('\\.[0-9]+$',tx)) tx else unique(a[sub('\\.[0-9]+$','',ENST)==tx,ENST])
        if(!length(found)) found <- tx
        for(id in found) {
          annotation <- a[ENST==id]
          # Record supported model failures and stop on unexpected errors.
          result <- tryCatch({
            if(!nrow(annotation)) ir_fail('transcript_missing_in_annotation')
            build_IR_model(event,annotation,get_sequence)
          },error=function(err) {
            if(!inherits(err,'IR_model_error')) stop('IR model failed at ',event$event_id,' / ',id,': ',conditionMessage(err))
            list(reason=conditionMessage(err))
          })
          # Collect valid protein models, peptide sequences and genomic maps.
          if(is.data.table(result)) {
            p <- IR_nmers(result);maps[[length(maps)+1L]] <- attr(result,'CDS_map')
            models[[length(models)+1L]] <- result;peptides[[length(peptides)+1L]] <- p
            status <- if(nrow(p)) 'predicted' else 'no_novel_8_11mer'
            reason <- if(result$aa.seq.wt==result$aa.seq.alt) 'unchanged_protein' else 'native_frame_first_stop'
          } else {status <- 'not_predicted';reason <- result$reason}
          audit[[length(audit)+1L]] <- data.table(source_id=event$event_id,enst.model=id,status=status,reason=reason)
        }
      }
    }
  }

  # Assemble results and write sequence, peptide and audit files ----------
  # Typed empty outputs are valid and must not leave stale files from an older run.
  aa <- if(length(models)) unique(rbindlist(models)) else data.table(junc.id=character(),event_id=character(),event_type=character(),source_id=character(),symbol=character(),enst=character(),enst.model=character(),aa.change=character(),aa.seq.wt=character(),aa.seq.alt=character(),ln.wt=integer(),ln.alt=integer(),ln.diff=integer(),fs=character(),sc=character(),type=character())
  p <- if(length(peptides)) unique(rbindlist(peptides)) else copy(aa)[,`:=`(n_mer=character(),aa_start=integer(),aa_end=integer(),n_flank=character(),c_flank=character())]
  # DNA sequences live once per model in IR_AA.tsv, not once per peptide.
  dna_columns <- intersect(c('cds.seq.wt','cds.seq.alt'),names(p))
  if(length(dna_columns)) p[,(dna_columns):=NULL]
  # Link predicted transcript models to their passing samples and IR measurements.
  support[,source_id:=event_id]
  associations <- merge(unique(aa[,.(junc.id,event_id,source_id,enst.model)]),
    support[,.(source_id,sample,IR_depth,IR_cov)],by='source_id',allow.cartesian=TRUE)
  cds_map <- if(length(maps)) unique(rbindlist(maps)) else data.table(event_id=character(),junc.id=character(),enst.model=character(),Chr=character(),Strand=character(),segment_type=character(),exon_idx=integer(),genomic_start=integer(),genomic_end=integer(),cds_start=integer(),cds_end=integer())
  log <- if(length(audit)) rbindlist(audit) else data.table(source_id=character(),enst.model=character(),status=character(),reason=character())
  # Export model sequences, coordinates, peptide occurrences and validation status.
  for(item in list(c('IR_AA.tsv','aa'),c('IR_CDS_map.tsv','cds_map'),c('IR_nmers.tsv','p'),c('IR_sample_models.tsv','associations'),c('IR_translation_QC.tsv','log'))) fwrite(get(item[2]),file.path(out,item[1]),sep='\t',na='NA')
  seqs <- AAStringSet(aa$aa.seq.alt);names(seqs) <- paste(aa$event_id,aa$enst.model,sep='|')
  writeXStringSet(seqs,file.path(out,'IR_proteins.fa'))
  # Record reference paths, analysis assumptions and input provenance.
  writeLines(c(paste('GTF:',normalizePath(gtf)),paste('FASTA:',normalizePath(genome)),
    'Sequence: reference genome; no sample variant inference. One retained intron per model.',
    'Frame: annotated CDS ATG to first stop. No three-frame or intron-only translation.',
    'Support: same-sample IR_depth >60%, IR_cov >85% and IR_matrix ==1.',
    'IR normal-tissue specificity is not tested by this step.'),file.path(out,'IR_translation.txt'))
  info <- file.info(paths)
  fwrite(data.table(input=normalizePath(paths),bytes=info$size,mtime=as.character(info$mtime),
    md5=c(unname(tools::md5sum(paths[1:4])),NA_character_,unname(tools::md5sum(paths[6])))),
    file.path(out,'IR_translation_inputs.tsv'),sep='\t')
  print(log[,.N,by=.(status,reason)]);cat(nrow(aa),'IR models;',nrow(p),'novel peptide occurrences;',nrow(associations),'passing sample-model associations.\n')
  invisible(list(aa=aa,peptides=p,associations=associations,qc=log))
}
###########################################################################
#  Step 6: Execute Step 11d -----------------------------------------------
###########################################################################

if(sys.nframe()==0L) run_IR_peptides(commandArgs(TRUE))
