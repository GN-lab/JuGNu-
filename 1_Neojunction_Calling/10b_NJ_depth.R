#!/usr/bin/env Rscript
# Title: "Step 10b - Extract Neojunction Depth and Junction Fractions"
# December 09, 2026 | Gaurav Raichand | The Institute of Cancer Research
#
# Purpose: Measure coverage and junction fractions for the final Step 10
#          neojunctions (NJs), and cache their coverage and STAR SJ data for
#          the transcript-matched sashimi plots generated in Step 11c.
#
# Input:   Step 10 Judge/Count matrices, GTF annotation, sample BAMs and STAR SJ
#          tables; optional tumor purity and cancer subtype metadata.
# Output:  NJ_events.tsv, NJ_matrix.tsv, NJ_counts.tsv, NJ_measurements.tsv,
#          NJ_samples.tsv, NJ_run.txt and event-specific .depth/*.rds files.
#
# JF (depth) = NJ read count / selected exon median depth x 100.
# JF (SJ)    = NJ reads / (NJ reads + other shared-endpoint SJ reads) x 100.
# Purity-corrected fractions are also recorded when purity is available.
# The final event and sample judgements from Step 10 are carried forward.
#
# Usage: Rscript 10b_NJ_depth.R [Judge_Neojunctions.tsv Count_Neojunctions.tsv annotation.gtf[.gz] samples.tsv output_dir]
# samples.tsv requires sample,bam; sj,tumorPurity,cancerSubtype are optional.
# Default paths are obtained from the exported pipeline settings.

###########################################################################
#  Step 0: Load Packages --------------------------------------------------
###########################################################################

suppressPackageStartupMessages({
  library(Rsamtools)
  library(data.table)
})

###########################################################################
#  Step 1: Standardize Junction IDs and Load Input Matrices ---------------
###########################################################################

normal_chr <- function(x) {
  x <- sub('^chr','',as.character(x),ignore.case=TRUE);x[x=='M'] <- 'MT';x
}

# Parse NJ IDs as chromosome:strand:BED_start-BED_end.
parse_NJ <- function(ids) {
  p <- stringr::str_match(ids,'^(?:chr)?([^:]+):([+-]):([0-9]+)-([0-9]+)$')
  if(anyNA(p)) stop('Expected chr:strand:BED_start-BED_end junction IDs')
  z <- data.table(Chr=normal_chr(p[,2]),Strand=p[,3],Start=as.integer(p[,4]),End=as.integer(p[,5]))
  if(anyNA(z) || any(z$Start<0L | z$Start>=z$End)) stop('Invalid NJ coordinates')
  z[,event_id:=paste0(ifelse(Chr=='MT','chrM',paste0('chr',Chr)),':',Strand,':',Start,'-',End)]
  z
}

# Validate the binary Judge matrix and nonnegative Count matrix.
read_NJ_matrix <- function(path,binary) {
  x <- fread(path,na.strings=c('','NA'))
  key <- intersect(c('junc.id','event_id'),names(x))[1L]
  if(is.na(key)) stop('Missing junction ID column: ',path)
  setnames(x,key,'event_id')
  if(nrow(x)) x[,event_id:=parse_NJ(event_id)$event_id]
  if(anyDuplicated(x$event_id)) stop('Duplicate junction IDs: ',path)
  for(s in setdiff(names(x),'event_id')) {
    v <- x[[s]]
    if(!is.numeric(v) && !is.logical(v)) stop('Non-numeric sample column: ',s)
    if(any(!is.na(v) & (!is.finite(v) | v<0)) || (binary && any(!is.na(v) & !v %in% c(0,1))))
      stop('Invalid matrix value in ',path,' / ',s)
    if(binary) set(x,j=s,value=as.integer(v))
  }
  x
}

# Match sample names and restore the requested cohort column order.
match_sample_columns <- function(x,ids) {
  out <- copy(x);available <- setdiff(names(x),'event_id')
  for(sid in ids) {
    if(sid %chin% available) next
    hits <- available[sub('\\.+$','',available)==sid]
    if(length(hits)!=1L || hits %chin% ids) stop('Cannot unambiguously match sample ',sid)
    setnames(out,hits,sid);available[available==hits] <- sid
  }
  out[,c('event_id',ids),with=FALSE]
}

###########################################################################
#  Step 2: Prepare the Sample Manifest and Metadata -----------------------
###########################################################################

read_NJ_samples <- function(path,ids) {
  if(nzchar(path)) {
    x <- fread(path)
    if('sample_id' %in% names(x) && !'sample' %in% names(x)) setnames(x,'sample_id','sample')
    if(!all(c('sample','bam') %in% names(x))) stop('NJ manifest needs sample and bam')
    for(col in intersect(c('bam','sj'),names(x))) {
      relative <- !is.na(x[[col]]) & !grepl('^/',x[[col]])
      set(x,i=which(relative),j=col,value=file.path(dirname(normalizePath(path)),x[[col]][relative]))
    }
  } else {
    directory <- Sys.getenv('BAM_DIR',dirname(Sys.getenv('STAR_SJ_DIR','')))
    bams <- vapply(ids,function(sid) {
      paths <- file.path(directory,paste0(sid,c('.markdup.sorted.bam','.sorted.bam','.bam')))
      found <- paths[file.exists(paths)]
      if(!length(found)) stop('Missing BAM for ',sid)
      found[1L]
    },character(1))
    x <- data.table(sample=ids,bam=bams)
  }
  if(anyDuplicated(x$sample) || anyNA(x[,.(sample,bam)]) || !all(ids %chin% x$sample)) stop('Invalid or incomplete NJ sample manifest')
  x <- x[match(ids,sample)]
  if(!'sj' %in% names(x)) x[,sj:=file.path(Sys.getenv('STAR_SJ_DIR'),paste0(sample,'.SJ.out.tab'))]
  # Supplement the manifest with optional sample-level metadata.
  meta <- Sys.getenv('NJ_METADATA_FILE',Sys.getenv('METADATA_FILE',''))
  if(nzchar(meta) && file.exists(meta)) {
    m <- fread(meta)
    key <- intersect(c('sample','sample_id','sampleId'),names(m))[1L]
    if(is.na(key) || anyDuplicated(m[[key]])) stop('Metadata needs unique sample IDs')
    if(!'tumorPurity' %in% names(m) && 'purity' %in% names(m)) setnames(m,'purity','tumorPurity')
    for(col in setdiff(intersect(c('tumorPurity','cancerSubtype'),names(m)),names(x)))
      set(x,j=col,value=m[[col]][match(x$sample,m[[key]])])
  }
  if(!'tumorPurity' %in% names(x)) x[,tumorPurity:=NA_real_]
  if(!'cancerSubtype' %in% names(x)) x[,cancerSubtype:=NA_character_]
  x[,tumorPurity:=as.numeric(tumorPurity)]
  if(any(!is.na(x$tumorPurity) & (!is.finite(x$tumorPurity) | x$tumorPurity<=0 | x$tumorPurity>1))) stop('Purity must be a fraction in (0,1], or NA')
  if(!all(file.exists(c(x$bam,x$sj)))) stop('Missing NJ BAM or SJ file; missing data are not matrix zero')
  x
}

###########################################################################
#  Step 3: Load Exon Annotation and Select Display Transcripts ------------
###########################################################################

read_NJ_exons <- function(path) {
  reader <- if(grepl('\\.gz$',path)) 'gzip -dc' else 'cat'
  awk <- 'BEGIN {FS=OFS="\t"} $3=="exon" {
    gene=""; tx=""; name=""; type="";
    if(match($9,/gene_id "[^"]+"/)) gene=substr($9,RSTART+9,RLENGTH-10);
    if(match($9,/transcript_id "[^"]+"/)) tx=substr($9,RSTART+15,RLENGTH-16);
    if(match($9,/gene_name "[^"]+"/)) name=substr($9,RSTART+11,RLENGTH-12);
    if(match($9,/transcript_(type|biotype) "[^"]+"/)) type=substr($9,RSTART,RLENGTH);
    print $1,$4,$5,$7,gene,tx,name,type
  }'
  z <- fread(cmd=paste(reader,shQuote(path),'| awk',shQuote(awk)),header=FALSE,sep='\t',quote='')
  if(ncol(z)!=8L || !nrow(z)) stop('No GTF exon annotations')
  setnames(z,c('Chr','start','end','Strand','gene_id','ENST','Gene','biotype'))
  if(anyNA(z[,.(Chr,start,end,Strand,gene_id,ENST)])) stop('GTF lacks exon identifiers/coordinates')
  z[,`:=`(Chr=normal_chr(Chr),gene_base=sub('\\.[0-9]+$','',gene_id),tx_base=sub('\\.[0-9]+$','',ENST))]
  unique(z)
}

# Rank locus-compatible transcript models for the provisional Phase 1 display.
choose_NJ_models <- function(events,exons,expressed=NULL) {
  models <- exons[,.(lo=min(start),hi=max(end),exon_bp=sum(end-start+1L),n_exons=.N,
    coding=any(grepl('"protein_coding"',biotype))),by=.(Chr,Strand,gene_id,ENST,Gene,tx_base)]
  rows <- vector('list',nrow(events))
  for(i in seq_len(nrow(events))) {
    e <- events[i]
    candidates <- models[Chr==e$Chr & Strand==e$Strand & lo<=e$Start & hi>=e$End+1L]
    if(nrow(candidates)) {
      # Rank by matching junction edges, expression, coding status and exon length.
      candidates[,edge_matches:=vapply(ENST,function(tx) {
        z <- exons[ENST==tx]
        as.integer(any(z$end==e$Start))+as.integer(any(z$start==e$End+1L))
      },integer(1))]
      candidates[,expressed:=tx_base %chin% expressed]
      setorder(candidates,-edge_matches,-expressed,-coding,-exon_bp,ENST)
      best <- candidates[1L]
      rows[[i]] <- data.table(event_id=e$event_id,Gene=paste(sort(unique(candidates$Gene)),collapse=';'),
        ENST=paste(sort(unique(candidates$ENST)),collapse=';'),display_gene=best$Gene,display_ENST=best$ENST,
        model_status='annotation_model_for_display',edge_matches=best$edge_matches)
    } else {
      rows[[i]] <- data.table(event_id=e$event_id,Gene=NA_character_,ENST=NA_character_,
        display_gene='Unassigned',display_ENST=NA_character_,model_status='no_compatible_transcript',edge_matches=0L)
    }
  }
  merge(events,rbindlist(rows),by='event_id',all.x=TRUE,sort=FALSE)
}

###########################################################################
#  Step 4: Read STAR Junction Counts and Measure BAM Coverage -------------
###########################################################################

# STAR SJ coordinates are 1-based inclusive at intron start and end.
read_NJ_sj <- function(path) {
  x <- fread(path,header=FALSE,select=1:9)
  setnames(x,c('Chr','intron_start','intron_end','strand','motif','annotated','uniq_reads','multi_reads','overhang'))
  x[,Chr:=normal_chr(Chr)]
  if(anyNA(x) || any(x$uniq_reads<0) || any(x$intron_start<1 | x$intron_start>x$intron_end)) stop('Invalid STAR SJ table: ',path)
  if(anyDuplicated(x[,.(Chr,intron_start,intron_end,strand)])) stop('Duplicate STAR SJ coordinates: ',path)
  x
}

# Fill uncovered genomic positions with zero depth within the sampled window.
complete_depth <- function(x,chrom,start,end) {
  if(!nrow(x)) return(data.table(pos=seq.int(start,end),depth=0L))
  if(ncol(x)!=3L) stop('Expected samtools depth CHROM/POS/DEPTH')
  setnames(x,c('Chr','pos','depth'))
  x <- x[Chr==chrom & pos>=start & pos<=end]
  if(anyDuplicated(x$pos) || anyNA(x) || any(x$depth<0)) stop('Invalid samtools depth output')
  z <- data.table(pos=seq.int(start,end));z <- merge(z,x[,.(pos,depth)],by='pos',all.x=TRUE,sort=TRUE)
  z[is.na(depth),depth:=0L];z
}

# Use samtools depth with the established mapping-quality setting.
samtools_depth <- function(binary,bam,chrom,start,end,bed=NULL) {
  out <- tempfile('NJ_depth_');err <- tempfile('NJ_depth_error_')
  on.exit(unlink(c(out,err)),add=TRUE)
  args <- c('depth','-a','-Q','20') # Same settings as run_exon_counts.sh.
  if(is.null(bed)) args <- c(args,'-r',shQuote(paste0(chrom,':',start,'-',end)))
  else args <- c(args,'-b',shQuote(bed))
  code <- system2(binary,c(args,shQuote(bam)),stdout=out,stderr=err)
  if(code!=0L) stop('samtools depth failed: ',paste(readLines(err,warn=FALSE),collapse='\n'))
  if(file.info(out)$size==0L) return(data.table())
  fread(out,header=FALSE)
}

###########################################################################
#  Step 5: Calculate Junction Fractions and Purity Adjustments ------------
###########################################################################

# Find an exon close to either NJ endpoint (within the configured tolerance).
choose_JF_exon <- function(model,left_edge,right_edge,tol=5L) {
  if(!nrow(model)) return(NA_character_)
  z <- copy(model)
  z[,hit:=(start-tol<=left_edge & left_edge<=end+tol) | (start-tol<=right_edge & right_edge<=end+tol)]
  z[,distance:=pmin(abs(start-left_edge),abs(end-left_edge),abs(start-right_edge),abs(end-right_edge))]
  z <- z[hit==TRUE][order(distance)]
  if(nrow(z)) z$exon[1L] else NA_character_
}

# Obtain the exon median within the window, with a 100 bp left-flank fallback.
NJ_exon_denominator <- function(depth,model,left_edge,right_edge) {
  exon_label <- choose_JF_exon(model,left_edge,right_edge)
  selected <- if(nrow(model)) model[exon==exon_label] else data.table()
  if(nrow(selected)) {
    values <- depth[pos>=selected$start[1L] & pos<=selected$end[1L],depth]
    source <- 'junction_exon_within_plot_window'
  } else {
    values <- depth[pos>=left_edge-100L & pos<left_edge,depth]
    source <- 'fallback_left_100bp'
  }
  list(exon=exon_label,median=if(length(values)) median(values) else NA_real_,
       bp=length(values),source=source)
}

# Calculate the coverage-based and shared-endpoint SJ fractions for one sample.
junction_fractions <- function(e,sid,depth,model,sj,purity,judge,count) {
  denominator <- NJ_exon_denominator(depth,model,e$Start,e$End)
  # Sum exact NJ support and competing junctions sharing either endpoint.
  nj <- sj[intron_start==e$Start+1L & intron_end==e$End,sum(uniq_reads)]
  cj <- sj[(intron_start==e$Start+1L | intron_end==e$End) &
           !(intron_start==e$Start+1L & intron_end==e$End),sum(uniq_reads)]
  annotated <- sj[annotated==1L & (intron_start==e$Start+1L | intron_end==e$End) &
           !(intron_start==e$Start+1L & intron_end==e$End),sum(uniq_reads)]
  if(!is.na(count) && abs(count-nj)>1e-8) stop('Step 10 count disagrees with STAR SJ for ',e$event_id,' / ',sid)
  # Add depth-based and SJ-based JFs, plus optional purity corrections.
  jf <- if(is.finite(denominator$median) && denominator$median>0) count/denominator$median*100 else NA_real_
  sjf <- if(nj+cj>0) nj/(nj+cj)*100 else 0
  data.table(event_id=e$event_id,Gene=e$display_gene,ENST=e$display_ENST,sample=sid,judge=judge,
    tumorPurity=purity,junc_reads=count,nj_sj=nj,cj_sj=cj,CJ_annotated_reads=annotated,
    junction_exon=denominator$exon,denominator_source=denominator$source,denominator_bp=denominator$bp,cov_exon=denominator$median,
    junc_frac_pct=jf,junc_frac_sj=sjf,
    junc_frac_purity_corrected=if(is.finite(purity)) jf/purity else NA_real_,
    junc_frac_sj_corr=if(is.finite(purity)) sjf/purity else NA_real_)
}

###########################################################################
#  Step 6: Cache STAR Junctions and Measure Each NJ Event -----------------
###########################################################################

# Cache one STAR SJ subset per sample for all events on the same chromosome and strand.
event_SJ <- function(sid,path,events,window,cache) {
  if(exists(sid,envir=cache,inherits=FALSE)) return(get(sid,envir=cache))
  raw <- read_NJ_sj(path);result <- list()
  groups <- unique(events[,.(Chr,Strand)])
  for(g in seq_len(nrow(groups))) {
    group <- groups[g];code <- if(group$Strand=='+') 1L else 2L
    sj <- raw[Chr==group$Chr & strand==code]
    subset <- events[Chr==group$Chr & Strand==group$Strand]
    for(i in seq_len(nrow(subset))) {
      e <- subset[i]
      # Keep shared endpoints for JF calculations and up to seven local alternatives.
      shared <- sj[intron_start==e$Start+1L | intron_end==e$End]
      local <- sj[intron_start>=max(1L,e$Start-window) & intron_end<=e$End+window & uniq_reads>0]
      local <- local[!(intron_start==e$Start+1L & intron_end==e$End)][order(-uniq_reads)]
      result[[e$event_id]] <- unique(rbind(shared,head(local,7L)))
    }
  }
  assign(sid,result,envir=cache);result
}

# Measure the same genomic window in each sample and retain the plot data.
measure_NJ_event <- function(e,model,samples,judge,counts,headers,binary,window,events,sj_cache) {
  if(nrow(model)) {
    model <- copy(model)
    setorderv(model,'start',if(e$Strand=='+') 1L else -1L)
    model[,exon:=paste0('E',seq_len(.N))]
  }
  lo <- max(1L,e$Start-window);hi <- e$End+window
  chr <- vapply(headers,function(h) {
    ids <- names(h)[normal_chr(names(h))==e$Chr]
    if(length(ids)!=1L) stop('Chromosome missing/ambiguous in BAM: ',e$Chr)
    ids
  },character(1))
  hi <- min(hi,vapply(seq_along(headers),function(i) as.numeric(headers[[i]][[chr[i]]]),numeric(1)))
  # Save raw per-position depth, local arcs and sample-level metrics.
  all_depth <- list();all_sj <- list();metrics <- list()
  for(i in seq_len(nrow(samples))) {
    sid <- samples$sample[i]
    raw <- samtools_depth(binary,samples$bam[i],chr[i],lo,hi)
    d <- complete_depth(raw,chr[i],lo,hi);d[,sample:=sid]
    sj <- event_SJ(sid,samples$sj[i],events,window,sj_cache)[[e$event_id]]
    m <- junction_fractions(e,sid,d,model,sj,samples$tumorPurity[i],judge[[sid]],counts[[sid]])
    a <- sj[intron_start>=lo & intron_end<=hi & uniq_reads>0]
    target <- a[intron_start==e$Start+1L & intron_end==e$End]
    other <- a[!(intron_start==e$Start+1L & intron_end==e$End)][order(-uniq_reads)]
    all_sj[[sid]] <- rbind(target,head(other,7L))
    all_depth[[sid]] <- d;metrics[[sid]] <- m
    cat(e$event_id,sid,'NJ=',m$nj_sj,'CJ=',m$cj_sj,'JF_depth=',m$junc_frac_pct,'JF_SJ=',m$junc_frac_sj,'\n')
  }
  list(event=e,model=model,samples=samples,depth=rbindlist(all_depth),
       metrics=rbindlist(metrics),sj=all_sj,counts=counts)
}

###########################################################################
#  Step 7: Load Step 10 Data, Process Neojunctions and Export Results -----
###########################################################################

NJ_result_file <- function(directory,pattern) {
  paths <- sort(list.files(directory,pattern=pattern,full.names=TRUE),decreasing=TRUE)
  if(!length(paths)) stop('Final Step 10 input missing: ',pattern,' in ',directory)
  paths[1L]
}

run_NJ <- function(args,code_path) {
  # Resolve configured paths and input files ------------------------------
  if(!length(args)) {
    root <- Sys.getenv('STEP10_OUTPUT_DIR','results/phase1/neojunction')
    psr <- NJ_result_file(root,'^PSR_Neojunctions\\.tsv$')
    manifest <- Sys.getenv('NJ_SAMPLE_MANIFEST','')
    if(!nzchar(manifest)) {
      ir_manifest <- file.path(Sys.getenv('IR_OUTPUT_DIR',file.path(root,'IR')),'IR_samples.tsv')
      manifest <- if(file.exists(ir_manifest)) ir_manifest else ''
    }
    args <- c(file.path(root,paste0('Judge_Neojunctions','.tsv')),
              file.path(root,paste0('Count_Neojunctions','.tsv')),
              Sys.getenv('GTF_FILE',file.path(Sys.getenv('INPUT_DIR','0_Input_Files'),'genome.gtf')),
              manifest,Sys.getenv('NJ_OUTPUT_DIR',file.path(root,'NJ')))
  }
  if(length(args)!=5L || !all(file.exists(args[1:3])))
    stop('Usage: Rscript 10b_NJ_depth.R Judge_Neojunctions.tsv Count_Neojunctions.tsv annotation.gtf[.gz] samples.tsv output_dir')
  out <- args[5];dir.create(out,recursive=TRUE,showWarnings=FALSE)

  # Load and align the final Judge and Count matrices ---------------------
  judge <- read_NJ_matrix(args[1],TRUE);counts <- read_NJ_matrix(args[2],FALSE)
  raw_ids <- setdiff(names(judge),'event_id')
  known <- if(nzchar(args[4])) {
    m <- fread(args[4]);as.character(m[[intersect(c('sample','sample_id'),names(m))[1L]]])
  } else if(file.exists(Sys.getenv('SAMPLES_TXT',''))) trimws(readLines(Sys.getenv('SAMPLES_TXT'))) else raw_ids
  ids <- vapply(raw_ids,function(x) {
    if(x %chin% known) return(x)
    hit <- known[sub('\\.+$','',x)==known]
    if(length(hit)!=1L) stop('Cannot match NJ sample ',x,' to the BAM manifest')
    hit
  },character(1))
  if(anyDuplicated(ids)) stop('Sample-name normalization would merge distinct samples')
  setnames(judge,raw_ids,ids);counts <- match_sample_columns(counts,ids)
  if(!setequal(judge$event_id,counts$event_id)) stop('Final NJ Judge/Count rows differ; do not mix Step 10 batches')
  counts <- counts[match(judge$event_id,event_id)]
  if(!length(ids)) stop('Final NJ matrix has no sample columns')
  samples <- read_NJ_samples(args[4],ids)
  events <- if(nrow(judge)) parse_NJ(judge$event_id) else data.table(Chr=character(),Strand=character(),Start=integer(),End=integer(),event_id=character())
  window <- as.integer(Sys.getenv('NJ_JUNCTION_WINDOW','1000'))
  if(is.na(window) || window<100L) stop('NJ_JUNCTION_WINDOW must be >=100')
  binary <- Sys.getenv('NJ_SAMTOOLS_BIN','')
  if(!nzchar(binary)) binary <- unname(Sys.which('samtools'))
  if(nzchar(binary) && !grepl('/',binary,fixed=TRUE)) binary <- unname(Sys.which(binary))
  if(nrow(events) && (!nzchar(binary) || !file.exists(binary))) stop('samtools is required; load the SAMtools module')
  version <- if(nrow(events)) system2(binary,'--version',stdout=TRUE)[1L] else 'not_used_zero_events'

  # Select provisional transcript models ----------------------------------
  if(nrow(events)) {
    cat('Reading local exon annotation...\n')
    exons <- read_NJ_exons(args[3])
    expressed <- character()
    expression_path <- Sys.getenv('NJ_EXPRESSED_TRANSCRIPTS','')
    if(!nzchar(expression_path)) {
      paths <- sort(list.files(Sys.getenv('STEP03_OUTPUT_DIR'),pattern=paste0('^GTF_ProteinCoding_Filter',gsub('.', '\\.',Sys.getenv('MIN_TPM','10'),fixed=TRUE),'\\.tsv$'),full.names=TRUE),decreasing=TRUE)
      if(length(paths)) expression_path <- paths[1L]
    }
    if(nzchar(expression_path)) {
      xp <- fread(expression_path)
      if(!'enst' %in% names(xp)) stop('Expressed transcript table needs enst')
      expressed <- sub('\\.[0-9]+$','',xp$enst)
    }
    events <- choose_NJ_models(events,exons,expressed)
  } else {
    exons <- data.table();events[,`:=`(Gene=character(),ENST=character(),display_gene=character(),
      display_ENST=character(),model_status=character(),edge_matches=integer())]
  }

  # Export Step 10 events and sample-level matrices -----------------------
  # Preserve the existing final selection; depth/JF adds measurements, not a new gate.
  fwrite(events,file.path(out,'NJ_events.tsv'),sep='\t',na='NA')
  fwrite(judge,file.path(out,'NJ_matrix.tsv'),sep='\t',na='NA')
  fwrite(counts,file.path(out,'NJ_counts.tsv'),sep='\t',na='NA')

  # Build the measurement signature and resume saved event measurements ---
  signature <- list(files=unname(tools::md5sum(args[1:3])),
    logic=lapply(list(normal_chr,parse_NJ,read_NJ_exons,choose_NJ_models,read_NJ_sj,complete_depth,
      samtools_depth,choose_JF_exon,NJ_exon_denominator,junction_fractions,event_SJ,measure_NJ_event),body),
    manifest=if(nzchar(args[4])) unname(tools::md5sum(args[4])) else NULL,
    samples=as.data.frame(samples),models=as.data.frame(events),window=window,samtools=version,
    data_files=file.info(c(samples$bam,samples$sj))[,c('size','mtime')])
  cache <- file.path(out,'.depth');dir.create(cache,showWarnings=FALSE)
  headers <- if(nrow(events)) lapply(samples$bam,function(p) scanBamHeader(p)[[1L]]$targets) else list()
  sj_cache <- new.env(parent=emptyenv());measurements <- list()
  for(i in seq_len(nrow(events))) {
    e <- events[i];file <- file.path(cache,paste0(gsub('[^A-Za-z0-9_.-]','_',e$event_id),'.rds'))
    saved <- if(file.exists(file)) readRDS(file) else NULL
    if(!is.null(saved) && isTRUE(all.equal(saved$signature,signature,check.attributes=FALSE,tolerance=0))) d <- saved$data else {
      model <- if(!is.na(e$display_ENST)) copy(exons[ENST==e$display_ENST]) else data.table(start=integer(),end=integer())
      d <- measure_NJ_event(e,model,samples,judge[event_id==e$event_id],counts[event_id==e$event_id],headers,binary,window,events,sj_cache)
      saveRDS(list(signature=signature,data=d),paste0(file,'.tmp'))
      if(!file.rename(paste0(file,'.tmp'),file)) stop('Could not save NJ depth progress')
    }
    measurements[[i]] <- d$metrics
    cat('Completed NJ',i,'/',nrow(events),'\n');flush.console()
  }

  # Write junction fractions, sample metadata and run provenance ----------
  m <- if(length(measurements)) rbindlist(measurements) else data.table(event_id=character(),sample=character(),junc_reads=numeric(),cov_exon=numeric(),junc_frac_pct=numeric(),junc_frac_sj=numeric())
  fwrite(m,file.path(out,'NJ_measurements.tsv'),sep='\t',na='NA')
  fwrite(samples,file.path(out,'NJ_samples.tsv'),sep='\t',na='NA')
  writeLines(c(paste('script_md5:',unname(tools::md5sum(code_path))),paste('samtools:',version),'Command: samtools depth -a -Q 20 -r region BAM',
    'Depth uses the original unstranded samtools policy; SJ identities/competitors use the requested chromosome and strand.',
    'Local GTF exon intervals and samtools positions are 1-based inclusive; selected exon medians use the cached window.',
    'Gene/transcript selection is an annotation model for display, not proof of the expressed isoform.',
    'CJ in the original SJ fraction means all other same-strand junctions sharing either endpoint; annotated-only support is separate.',
    'No new JF, recurrence, purity or matched-normal selection is applied.'),file.path(out,'NJ_run.txt'))
  cat('Saved Phase 1 NJ depth measurements:',out,'\n')
}

###########################################################################
#  Step 8: Execute Step 10b -----------------------------------------------
###########################################################################

if(sys.nframe()==0L) {
  code_path <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1L])
  run_NJ(commandArgs(TRUE),code_path)
}
