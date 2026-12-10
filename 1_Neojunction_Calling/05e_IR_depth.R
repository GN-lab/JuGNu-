#!/usr/bin/env Rscript
# Step 05e: validated IR.R depth classification and IR_sashimi.R plots.
# Rscript 05e_IR_depth.R [IR_native.tsv annotation.gtf.gz ref-cover.bed IR_samples.tsv output_dir]
# With no arguments, read exported config.sh variables and outputs from 05d.
# Native QC AND IR_depth >60% AND IR_cov >85% must pass in the SAME sample.
# First keep every event passing in any sample. IR_MIN_PSR optionally applies
# the requested cohort PSR gate (default >=0.10); no group-name assumptions.
# IR_depth = min(masked intron median / each local exon median) x100.
# IR_cov = percent usable IRFinder reference-mask bases with aligned depth >0.
# Indexed BAM scan via Rsamtools, exactly as in the validated IR.R: MAPQ>=20,
# exclude flag3844, count M/=X bases; CIGAR N contributes no intronic coverage.
# Mates count separately for depth; boundary and CJ QC counts use fragments.
# The 0/1 matrix means passes/does-not-pass this filter, not proven absence.
# Measurements retain status/NA for unassessable sample-event combinations.
# IR_PLOT_LIMIT=0 plots every retained intron with all cohort sample panels.
# Set IR_MAKE_PLOTS=0 to skip plotting; neither setting changes candidate selection.
suppressPackageStartupMessages({
  library(data.table)
  library(Rsamtools)
  library(GenomicAlignments)
})

normal_chr <- function(x) {
  x <- sub('^chr','',as.character(x),ignore.case=TRUE)
  x[x=='M'] <- 'MT'
  x
}

depth_exons <- function(path) {
  reader <- if(grepl('\\.gz$',path)) 'gzip -dc' else 'cat'
  awk <- 'BEGIN {FS=OFS="\t"} $3=="exon" {
    gene=""; transcript="";
    if(match($9,/gene_id "[^"]+"/)) gene=substr($9,RSTART+9,RLENGTH-10);
    if(match($9,/transcript_id "[^"]+"/)) transcript=substr($9,RSTART+15,RLENGTH-16);
    print $1,$4,$5,$7,gene,transcript
  }'
  x <- fread(cmd=paste(reader,shQuote(path),'| awk',shQuote(awk)),
             header=FALSE,sep='\t',quote='')
  if(ncol(x)!=6L || !nrow(x)) stop('No usable GTF exon annotations')
  setnames(x,c('Chr','Start','End','Strand','gene_id','transcript'))
  if(anyNA(x$gene_id) || anyNA(x$transcript) ||
     any(!nzchar(x$gene_id)) || any(!nzchar(x$transcript))) stop('GTF needs gene_id and transcript_id')
  x[,`:=`(Chr=normal_chr(Chr),Start=Start-1L,gene_id=sub('\\.[0-9]+$','',gene_id))]
  unique(x)
}

depth_region <- function(bam,chrom,left,right,strand,library,intron_start,intron_end) {
  # Use a filename, not a persistent open BamFile: each region needs a new iterator.
  b <- scanBam(bam,param=ScanBamParam(
    which=GenomicRanges::GRanges(chrom,IRanges::IRanges(left+1L,right)),
    what=c('flag','pos','cigar','mapq','qname')))[[1]]
  f <- b$flag
  keep <- bitwAnd(f,3844L)==0L & b$mapq>=20
  if(library!='unstranded') {
    r1 <- bitwAnd(f,64L)!=0L; r2 <- bitwAnd(f,128L)!=0L
    r1[!r1 & !r2] <- TRUE
    reverse <- bitwAnd(f,16L)!=0L
    expected <- (strand=='+')==(library=='reverse')
    keep <- keep & ((r1 & reverse==expected)|(r2 & reverse!=expected))
  }
  blocks <- cigarRangesAlongReferenceSpace(b$cigar[keep],pos=b$pos[keep],
                                          ops=c('M','=','X'),drop.empty.ranges=TRUE)
  flat <- unlist(blocks,use.names=FALSE)
  a <- pmax(IRanges::start(flat),left+1L); z <- pmin(IRanges::end(flat),right)
  inside <- a<=z
  depth <- as.numeric(IRanges::coverage(IRanges::IRanges(a[inside]-left,z[inside]-left),width=right-left))
  # Adjacent aligned blocks may straddle a CIGAR operation; reduce per read.
  joined <- IRanges::reduce(blocks)
  joined_flat <- unlist(joined,use.names=FALSE)
  read_index <- rep(seq_along(joined),lengths(joined))
  boundary_count <- function(position) {
    hit <- which(IRanges::start(joined_flat)<=position-4L & IRanges::end(joined_flat)>=position+5L)
    uniqueN(b$qname[keep][read_index[hit]])
  }
  gaps <- cigarRangesAlongReferenceSpace(b$cigar[keep],pos=b$pos[keep],ops='N',drop.empty.ranges=TRUE)
  gaps_flat <- unlist(gaps,use.names=FALSE)
  gap_read <- rep(seq_along(gaps),lengths(gaps))
  exact <- which(IRanges::start(gaps_flat)==intron_start+1L & IRanges::end(gaps_flat)==intron_end)
  list(depth=depth,boundary_left=boundary_count(intron_start),boundary_right=boundary_count(intron_end),
       CJ_fragments=uniqueN(b$qname[keep][gap_read[exact]]))
}

measure_IR <- function(args,code_path) {
  if(length(args)!=5L) stop('Usage: Rscript IR.R measurements_long.tsv annotation.gtf.gz ref-cover.bed samples.tsv output_dir')
  if(!all(file.exists(args[1:4]))) stop('Missing input file')
  out <- args[5]
  samples <- fread(args[4])
  if(!all(c('sample','bam','library') %in% names(samples)) || !nrow(samples) ||
     anyNA(samples[,.(sample,bam,library)]) || anyDuplicated(samples$sample) ||
     any(!nzchar(samples$sample)) || any(!samples$library %in% c('reverse','forward','unstranded')))
    stop('Invalid samples.tsv; need sample, bam, library')
  if(!all(file.exists(samples$bam))) stop('Missing BAM file')
  # Keep every distinct intron passing in ANY sample. A single observation is
  # enough, including at this native prefilter before any BAM measurement.
  # group/min_pass columns, if present, never influence candidate selection.
  keep_events <- function(rows) unique(rows$event_id)
  input_paths <- normalizePath(c(args[1:4],code_path))
  signature <- data.table(path=input_paths,stamp=unname(tools::md5sum(input_paths)))
  for(bam in samples$bam) {
    info <- file.info(bam)
    signature <- rbind(signature,data.table(path=normalizePath(bam),stamp=paste(info$size,as.numeric(info$mtime),sep=':')))
  }
  checkpoint <- file.path(out,'.IR_depth.rds')
  saved <- if(file.exists(checkpoint)) readRDS(checkpoint) else NULL
  if(!is.null(saved) && !isTRUE(all.equal(saved$signature,signature,check.attributes=FALSE))) {
    cat('Depth inputs changed; recomputing in the same output directory.\n')
    saved <- NULL
  }

  cat('Reading native IRFinder measurements...\n')
  columns <- c('event_id','sample','Chr','Start','End','Strand','Gene','EnsemblID','IR_class',
    'IRratio','IntronDepth','Warnings','SpliceLeft','SpliceRight','ExonToIntronReadsLeft','ExonToIntronReadsRight')
  x <- fread(args[1],select=columns)
  empty <- data.table(event_id=character(),Gene=character(),sample=character(),native_pass=logical(),
    IRratio=numeric(),Warnings=character(),native_IntronDepth=numeric(),status=character(),
    left_exon_bp=integer(),right_exon_bp=integer(),left_exon_median_depth=numeric(),right_exon_median_depth=numeric(),
    usable_intron_bp=integer(),intron_median_depth=numeric(),intron_covered_fraction=numeric(),
    intron_over_left_exon=numeric(),intron_over_right_exon=numeric(),IRFinder_boundary_reads_left=numeric(),
    IRFinder_boundary_reads_right=numeric(),QC_boundary_fragments_left=integer(),QC_boundary_fragments_right=integer(),QC_CJ_fragments=integer())
  if(!nrow(x)) {
    return(list(q=empty,events=unique(x[,.(event_id,Chr,Start,End,Strand,Gene,EnsemblID)]),
      introns=data.table(Chr=character(),Strand=character(),gene_id=character(),transcript=character(),Start=integer(),End=integer())))
  }
  if(!all(columns %in% names(x))) stop('Missing native measurement columns')
  x <- x[IR_class=='clean' & sample %in% samples$sample]
  if(!nrow(x) || anyNA(x) || anyDuplicated(x[,.(event_id,sample)]) ||
     !setequal(x$sample,samples$sample) || nrow(x)!=uniqueN(x$event_id)*nrow(samples))
    stop('Need one complete clean measurement per event/sample; missing values are not zero')
  numeric_columns <- c('Start','End','IRratio','IntronDepth','SpliceLeft','SpliceRight',
                       'ExonToIntronReadsLeft','ExonToIntronReadsRight')
  if(any(!vapply(x[,..numeric_columns],function(v) is.numeric(v) && all(is.finite(v)&v>=0),logical(1))) ||
     any(x$IRratio>1 | x$Start>=x$End) || any(!x$Strand %in% c('+','-')))
    stop('Invalid native measurements or coordinates')
  x[,Chr:=normal_chr(Chr)]
  if(any(x$event_id!=paste(x$Chr,x$Start,x$End,x$Strand,sep=':'))) stop('event_id must match BED-style coordinates and strand')
  x[,native_pass:=Warnings %chin% c('-','NonUniformIntronCover') & IRratio>=.10 &
      IntronDepth>=3 & pmax(SpliceLeft,SpliceRight)>=4]
  shortlist <- keep_events(x[native_pass==TRUE])
  meta <- c('event_id','Chr','Start','End','Strand','Gene','EnsemblID')
  events <- unique(x[event_id %in% shortlist,..meta])
  if(anyDuplicated(events$event_id)) stop('Conflicting event annotations')
  setorder(events,Chr,Start,End,Strand)
  events[,gene_id:=sub('\\.[0-9]+$','',EnsemblID)]
  cat('Native technical pass:',uniqueN(x[native_pass==TRUE,event_id]),'events; selected for BAM depth:',nrow(events),'\n')
  native_count <- data.table(metric='native_filter',cutoff=NA_real_,
    passing_event_sample_pairs=sum(x$native_pass),events_any_sample=uniqueN(x[native_pass==TRUE,event_id]),
    events_selected=length(shortlist))
  x <- x[event_id %in% shortlist]

  # Make the schema explicit even for an empty shortlist or missing exon pairs.
  blank <- function(e,sid) {
    m <- x[event_id==e$event_id & sample==sid]
    data.table(event_id=e$event_id,Gene=e$Gene,sample=sid,native_pass=m$native_pass,
      IRratio=m$IRratio,Warnings=m$Warnings,native_IntronDepth=m$IntronDepth,
      status='no_exact_flanking_exon_pair',left_exon_bp=NA_integer_,right_exon_bp=NA_integer_,
      left_exon_median_depth=NA_real_,right_exon_median_depth=NA_real_,usable_intron_bp=NA_integer_,
      intron_median_depth=NA_real_,intron_covered_fraction=NA_real_,
      intron_over_left_exon=NA_real_,intron_over_right_exon=NA_real_,
      IRFinder_boundary_reads_left=m$ExonToIntronReadsLeft,IRFinder_boundary_reads_right=m$ExonToIntronReadsRight,
      QC_boundary_fragments_left=NA_integer_,QC_boundary_fragments_right=NA_integer_,QC_CJ_fragments=NA_integer_)
  }

  measured <- if(is.null(saved)) list() else saved$measured
  if(nrow(events)) {
    cat('Reading reference exon annotations...\n')
    exons <- depth_exons(args[2])[gene_id %in% events$gene_id]
    setorder(exons,Chr,Strand,gene_id,transcript,Start,End)
    introns <- exons[,.(Start=End,End=data.table::shift(Start,type='lead'),
      left_exon_start=Start,right_exon_end=data.table::shift(End,type='lead')),by=.(Chr,Strand,gene_id,transcript)]
    introns <- introns[!is.na(End) & Start<End]
    ref <- fread(args[3],header=FALSE,select=c(1,2,4,6,10,11,12))
    setnames(ref,c('Chr','Start','name','Strand','nblocks','lengths','offsets'))
    parts <- tstrsplit(ref$name,'/',fixed=TRUE)
    if(length(parts)<7L) stop('Expected legacy IRFinder ref-cover.bed names')
    if(any(samples$library=='unstranded') && any(samples$library!='unstranded')) stop('Separate stranded and unstranded reference-mask runs')
    mode <- if(all(samples$library=='unstranded')) 'nd/' else 'dir/'
    ref[,event_id:=paste(normal_chr(Chr),parts[[6]],parts[[7]],Strand,sep=':')]
    ref <- ref[startsWith(name,mode) & event_id %in% events$event_id]
    if(anyDuplicated(ref$event_id) || !setequal(ref$event_id,events$event_id)) stop('Each candidate needs an exact caller-reference mask')
    for(s in seq_len(nrow(samples))) {
      sid <- samples$sample[s]
      if(sid %in% names(measured)) {
        done <- measured[[sid]]
        if(nrow(done)!=nrow(events) || anyDuplicated(done$event_id) ||
           !setequal(done$event_id,events$event_id) || !all(done$sample==sid)) stop('Invalid checkpoint for ',sid)
        cat('Reused completed sample:',sid,'\n'); next
      }
      cat('Sample:',sid,'\n')
      targets <- scanBamHeader(samples$bam[s])[[1]]$targets
      rows <- vector('list',nrow(events))
      for(i in seq_len(nrow(events))) {
        e <- events[i]; row <- blank(e,sid)
        pair <- introns[Chr==e$Chr & Strand==e$Strand & gene_id==e$gene_id & Start==e$Start & End==e$End]
        if(nrow(pair)) {
          chrom <- names(targets)[normal_chr(names(targets))==e$Chr]
          if(length(chrom)!=1L) stop('BAM chromosome mismatch: ',sid,' ',e$Chr)
          left <- max(0L,e$Start-1000L); right <- min(e$End+1000L,targets[[chrom]])
          z <- depth_region(samples$bam[s],chrom,left,right,e$Strand,samples$library[s],e$Start,e$End)
          positions <- seq.int(left+1L,right)
          left_depth <- z$depth[positions>max(max(pair$left_exon_start),e$Start-100L) & positions<=e$Start]
          right_depth <- z$depth[positions>e$End & positions<=min(min(pair$right_exon_end),e$End+100L)]
          r <- ref[event_id==e$event_id]
          offsets <- as.integer(strsplit(as.character(r$offsets),',',fixed=TRUE)[[1]])
          sizes <- as.integer(strsplit(as.character(r$lengths),',',fixed=TRUE)[[1]])
          if(length(offsets)!=r$nblocks || length(sizes)!=r$nblocks || anyNA(c(offsets,sizes)) ||
             any(offsets<0 | sizes<=0)) stop('Invalid reference BED12 blocks')
          usable <- rep(FALSE,length(positions))
          for(k in seq_along(offsets)) usable[positions>r$Start+offsets[k] & positions<=r$Start+offsets[k]+sizes[k]] <- TRUE
          if(any(positions[usable]<=e$Start | positions[usable]>e$End)) stop('Reference mask extends outside intron')
          body <- z$depth[usable]
          ld <- if(length(left_depth)) median(left_depth) else NA_real_
          rd <- if(length(right_depth)) median(right_depth) else NA_real_
          bd <- if(length(body)) median(body) else NA_real_
          row[,`:=`(status=if(length(body) && is.finite(ld) && is.finite(rd) && ld>0 && rd>0) 'measured' else 'insufficient_exon_or_body_coverage',
            left_exon_bp=length(left_depth),right_exon_bp=length(right_depth),
            left_exon_median_depth=ld,right_exon_median_depth=rd,usable_intron_bp=length(body),
            intron_median_depth=bd,intron_covered_fraction=if(length(body)) mean(body>0) else NA_real_,
            intron_over_left_exon=if(is.finite(ld) && ld>0) bd/ld else NA_real_,
            intron_over_right_exon=if(is.finite(rd) && rd>0) bd/rd else NA_real_,
            QC_boundary_fragments_left=z$boundary_left,QC_boundary_fragments_right=z$boundary_right,QC_CJ_fragments=z$CJ_fragments)]
        }
        rows[[i]] <- row
        if(i%%100L==0L || i==nrow(events)) cat(sid,i,'/',nrow(events),'\n')
      }
      measured[[sid]] <- rbindlist(rows)
      dir.create(out,recursive=TRUE,showWarnings=FALSE)
      saveRDS(list(signature=signature,measured=measured),paste0(checkpoint,'.tmp'))
      if(!file.rename(paste0(checkpoint,'.tmp'),checkpoint)) stop('Could not save progress')
    }
  }
  q <- if(length(measured)) rbindlist(measured) else empty
  if(nrow(q)!=nrow(events)*nrow(samples) || anyDuplicated(q[,.(event_id,sample)])) stop('Incomplete BAM measurements')
  q[,depth_ratio:=pmin(intron_over_left_exon,intron_over_right_exon)]
  q[,`:=`(IR_cov_pct=100*intron_covered_fraction,IR_depth_pct=100*depth_ratio)]
  q[,JF_depth_left_pct:=100*IRFinder_boundary_reads_left/left_exon_median_depth]
  q[,JF_depth_right_pct:=100*IRFinder_boundary_reads_right/right_exon_median_depth]
  q[!is.finite(JF_depth_left_pct),JF_depth_left_pct:=NA_real_]
  q[!is.finite(JF_depth_right_pct),JF_depth_right_pct:=NA_real_]
  list(q=q,events=events,introns=if(nrow(events)) introns else data.table())
}

plot_exons <- function(path,genes) {
  reader <- if(grepl('\\.gz$',path)) 'gzip -dc' else 'cat'
  awk <- 'BEGIN {FS=OFS="\t"} $3=="exon" {
    gene=""; tx=""; name="";
    if(match($9,/gene_id "[^"]+"/)) gene=substr($9,RSTART+9,RLENGTH-10);
    if(match($9,/transcript_id "[^"]+"/)) tx=substr($9,RSTART+15,RLENGTH-16);
    if(match($9,/gene_name "[^"]+"/)) name=substr($9,RSTART+11,RLENGTH-12);
    retained=($9 ~ /transcript_(type|biotype) "retained_intron"/);
    print $1,$4,$5,$7,gene,tx,name,retained
  }'
  x <- fread(cmd=paste(reader,shQuote(path),'| awk',shQuote(awk)),
             header=FALSE,sep='\t',quote='')
  if(ncol(x)!=8L || !nrow(x)) stop('Expected GTF exons with gene_id, transcript_id and gene_name')
  setnames(x,c('Chr','Start','End','Strand','gene_id','transcript','Gene','retained_intron'))
  x <- x[Gene %in% genes]
  if(!nrow(x) || anyNA(x[,.(Gene,gene_id,transcript)])) stop('Selected genes are absent from the GTF')
  x[,`:=`(Chr=normal_chr(Chr),Start=Start-1L,retained_intron=as.logical(retained_intron))]
  unique(x)
}

plot_region <- function(bam,chrom,left,right,strand,library) {
  # A filename gives every indexed region a fresh iterator.
  b <- scanBam(bam,param=ScanBamParam(
    which=GenomicRanges::GRanges(chrom,IRanges::IRanges(left+1L,right)),
    what=c('flag','pos','cigar','mapq','qname')))[[1]]
  f <- b$flag
  keep <- bitwAnd(f,3844L)==0L & b$mapq>=20
  if(library!='unstranded') {
    r1 <- bitwAnd(f,64L)!=0L; r2 <- bitwAnd(f,128L)!=0L
    r1[!r1 & !r2] <- TRUE
    reverse <- bitwAnd(f,16L)!=0L
    expected <- (strand=='+')==(library=='reverse')
    keep <- keep & ((r1 & reverse==expected)|(r2 & reverse!=expected))
  }
  blocks <- cigarRangesAlongReferenceSpace(b$cigar[keep],pos=b$pos[keep],
                                          ops=c('M','=','X'),drop.empty.ranges=TRUE)
  flat <- unlist(blocks,use.names=FALSE)
  a <- pmax(IRanges::start(flat),left+1L); z <- pmin(IRanges::end(flat),right)
  inside <- a<=z
  depth <- as.numeric(IRanges::coverage(IRanges::IRanges(a[inside]-left,z[inside]-left),width=right-left))
  joined <- IRanges::reduce(blocks)
  joined_flat <- unlist(joined,use.names=FALSE)
  block_read <- rep(seq_along(joined),lengths(joined))
  boundary_count <- function(position) {
    hit <- which(IRanges::start(joined_flat)<=position-4L & IRanges::end(joined_flat)>=position+5L)
    uniqueN(b$qname[keep][block_read[hit]])
  }
  gaps <- cigarRangesAlongReferenceSpace(b$cigar[keep],pos=b$pos[keep],ops='N',drop.empty.ranges=TRUE)
  flat <- unlist(gaps,use.names=FALSE)
  gap_read <- rep(seq_along(gaps),lengths(gaps))
  arcs <- data.table(Start=IRanges::start(flat)-1L,End=IRanges::end(flat),qname=b$qname[keep][gap_read])
  arcs <- arcs[,.(fragments=uniqueN(qname)),by=.(Start,End)]
  list(depth=depth,arcs=arcs,boundary_count=boundary_count)
}

fmt <- function(x,digits=1L) ifelse(is.finite(x),formatC(x,format='f',digits=digits),'NA')

run_sashimi <- function(args) {
  if(length(args)!=6L) stop('Internal sashimi arguments must include results, samples, annotation, mask, output and limit')
  results <- args[1]; samples <- fread(args[2]); out <- args[5]
  limit <- as.integer(args[6]); mode <- 'cov85'
  q <- fread(file.path(results,'IR_measurements.tsv'))
  required <- c('event_id','Gene','sample','native_pass','status','IRratio','Warnings',
    'left_exon_bp','right_exon_bp','left_exon_median_depth','right_exon_median_depth','usable_intron_bp',
    'intron_median_depth','intron_covered_fraction','depth_ratio','IRFinder_boundary_reads_left',
    'IRFinder_boundary_reads_right','QC_boundary_fragments_left','QC_boundary_fragments_right','QC_CJ_fragments',
    'JF_depth_left_pct','JF_depth_right_pct','pass')
  if(!all(required %in% names(q)) || !all(c('sample','bam','library') %in% names(samples))) stop('Missing result or sample columns')
  if(anyDuplicated(samples$sample) || anyNA(samples[,.(sample,bam,library)]) ||
     any(!samples$library %in% c('reverse','forward','unstranded')) ||
     anyDuplicated(q[,.(event_id,sample)]) ||
     (nrow(q)>0L && !setequal(q$sample,samples$sample))) stop('Invalid samples or duplicated result rows')
  if(!all(file.exists(c(samples$bam,args[3:4])))) stop('Missing BAM, annotation or reference file')
  if(any(samples$library=='unstranded') && any(samples$library!='unstranded')) stop('Separate stranded and unstranded reference-mask runs')
  # Group labels affect colours only. min_pass, if present, is ignored.
  if(!'group' %in% names(samples)) samples[,group:='samples']
  samples[is.na(group) | !nzchar(group),group:='unlabelled']
  select_ids <- function(rows) unique(rows$event_id)
  q[,plot_pass:=pass]
  flag <- 'plot_pass'
  ids <- select_ids(q[get(flag)==TRUE])
  if(!length(ids)) {
    dir.create(out,recursive=TRUE,showWarnings=FALSE)
    pdf(file.path(out,'IR_sashimi.pdf'),width=10,height=6,useDingbats=FALSE)
    plot.new(); text(.5,.5,'No IR candidates pass the native, depth and coverage filters.')
    dev.off()
    fwrite(q,file.path(out,'IR_values.tsv'),sep='\t',na='NA')
    return(invisible(NULL))
  }
  events <- unique(q[event_id %in% ids,.(event_id,Gene)])
  if(anyDuplicated(events$event_id)) stop('Conflicting event gene labels')
  coords <- tstrsplit(events$event_id,':',fixed=TRUE)
  if(length(coords)!=4L) stop('Expected Chr:Start:End:Strand event identifiers')
  events[,`:=`(Chr=normal_chr(coords[[1]]),Start=as.integer(coords[[2]]),
                End=as.integer(coords[[3]]),Strand=coords[[4]])]
  if(anyNA(events[,.(event_id,Gene,Chr,Start,End,Strand)]) ||
     any(events$Start>=events$End) || any(!events$Strand %in% c('+','-'))) stop('Invalid event coordinates')
  setorder(events,Chr,Start,End,Strand)
  total <- nrow(events)
  if(limit>0L) events <- head(events,limit)
  q <- q[event_id %in% events$event_id]
  if(nrow(q)!=nrow(events)*nrow(samples)) stop('Need every selected event in every sample')
  cat('Selection:',mode,';',total,'events;',nrow(events),'to plot with',nrow(samples),'samples each.\n')

  cat('Reading exon annotations...\n')
  exons <- plot_exons(args[3],events$Gene)
  setorder(exons,Chr,Strand,gene_id,transcript,Start,End)
  introns <- exons[,.(Start=End,End=data.table::shift(Start,type='lead')),
                    by=.(Chr,Strand,gene_id,transcript,Gene,retained_intron)]
  introns <- introns[!is.na(End) & Start<End]
  ref <- fread(args[4],header=FALSE,select=c(1,2,4,6,10,11,12))
  setnames(ref,c('Chr','Start','name','Strand','nblocks','lengths','offsets'))
  parts <- tstrsplit(ref$name,'/',fixed=TRUE)
  if(length(parts)<7L) stop('Expected legacy IRFinder ref-cover.bed names')
  ref_mode <- if(all(samples$library=='unstranded')) 'nd/' else 'dir/'
  ref[,event_id:=paste(normal_chr(Chr),parts[[6]],parts[[7]],Strand,sep=':')]
  ref <- ref[startsWith(name,ref_mode) & event_id %in% events$event_id]
  if(anyDuplicated(ref$event_id) || !setequal(ref$event_id,events$event_id)) stop('Every event needs its exact caller-reference mask')
  annotated <- unique(introns[,.(Chr,Start,End,Strand,Gene)])
  matched <- merge(events,annotated,by=c('Chr','Start','End','Strand','Gene'))
  missing <- setdiff(events$event_id,matched$event_id)
  if(length(missing)) stop('No exact annotated intron for: ',paste(head(missing,10L),collapse=', '),'; check GTF release/gene names')
  heads <- lapply(samples$bam,function(b) scanBamHeader(b)[[1]]$targets)
  groups <- unique(samples$group)
  colours <- if(length(groups)<=2L) c('#2166AC','#B2182B')[seq_along(groups)] else grDevices::hcl.colors(length(groups),'Dark 3')
  colours <- setNames(colours,groups)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  pdf_file <- file.path(out,'IR_sashimi.pdf')
  # The base vector PDF device needs no X11 display or Cairo installation.
  grDevices::pdf(pdf_file,width=13.6,height=max(8,3.3+1.9*nrow(samples)),
                 onefile=TRUE,family='Helvetica',useDingbats=FALSE)
  on.exit(dev.off(),add=TRUE)
  values <- list()
  for(i in seq_len(nrow(events))) {
    e <- events[i]
    eq <- q[event_id==e$event_id][match(samples$sample,sample)]
    pair <- introns[Chr==e$Chr & Strand==e$Strand & Gene==e$Gene & Start==e$Start & End==e$End]
    if(!nrow(pair)) stop('No exact annotation intron for ',e$event_id,'; check GTF release')
    # Choose one annotated spliced transcript for display; never merge isoforms
    # into fictitious exon numbers. Prefer a non-retained-intron transcript.
    available <- pair$transcript
    choices <- exons[transcript %in% available,
      .(n_exons=.N,retained=any(retained_intron)),by=.(gene_id,transcript)]
    setorder(choices,retained,-n_exons,transcript)
    tx <- choices$transcript[1]
    model <- copy(exons[transcript==tx])
    setorder(model,Start,End)
    model[,exon_label:=paste0('E',if(e$Strand=='+') seq_len(.N) else rev(seq_len(.N)))]
    flank <- max(150L,min(500L,ceiling((e$End-e$Start)*.3)))
    lo <- max(0L,e$Start-flank)
    hi <- e$End+flank
    chroms <- vapply(heads,function(h) {
      chrom <- names(h)[normal_chr(names(h))==e$Chr]
      if(length(chrom)!=1L) stop('BAM chromosome naming mismatch for ',e$event_id)
      chrom
    },character(1))
    hi <- min(hi,vapply(seq_along(heads),function(j) as.numeric(heads[[j]][[chroms[j]]]),numeric(1)))
    pos <- seq.int(lo+1L,hi)
    r <- ref[event_id==e$event_id]
    offsets <- as.integer(strsplit(as.character(r$offsets),',',fixed=TRUE)[[1]])
    sizes <- as.integer(strsplit(as.character(r$lengths),',',fixed=TRUE)[[1]])
    if(length(offsets)!=r$nblocks || length(sizes)!=r$nblocks || anyNA(c(offsets,sizes))) stop('Invalid reference mask')
    mask_segments <- data.table(Start=r$Start+offsets,End=r$Start+offsets+sizes)
    mask <- rep(FALSE,length(pos))
    for(k in seq_along(offsets)) mask[pos>mask_segments$Start[k] & pos<=mask_segments$End[k]] <- TRUE
    if(any(pos[mask]<=e$Start | pos[mask]>e$End)) stop('Reference mask outside intron')
    canonical <- unique(introns[Chr==e$Chr & Strand==e$Strand & Gene==e$Gene &
                                  Start>=lo & End<=hi,.(Start,End)])
    visible <- model[Start<hi & End>lo]
    visible[,`:=`(x=pmax(Start+1L,lo+1L),xend=pmin(End,hi))]
    tracks <- vector('list',nrow(samples))
    data <- vector('list',nrow(samples))
    arcs <- vector('list',nrow(samples))
    for(j in seq_len(nrow(samples))) {
      z <- plot_region(samples$bam[j],chroms[j],lo,hi,e$Strand,samples$library[j])
      v <- eq[j]
      body <- if(any(mask)) median(z$depth[mask]) else NA_real_
      breadth <- if(any(mask)) mean(z$depth[mask]>0) else NA_real_
      left_depth <- if(is.finite(v$left_exon_bp) && v$left_exon_bp>0)
        median(z$depth[pos>e$Start-v$left_exon_bp & pos<=e$Start]) else NA_real_
      right_depth <- if(is.finite(v$right_exon_bp) && v$right_exon_bp>0)
        median(z$depth[pos>e$End & pos<=e$End+v$right_exon_bp]) else NA_real_
      cj <- z$arcs[Start==e$Start & End==e$End,sum(fragments)]
      # Refuse to present a figure whose raw BAM measurements differ from the run.
      got <- c(left_depth,right_depth,body,breadth,z$boundary_count(e$Start),z$boundary_count(e$End),cj)
      saved <- as.numeric(v[,.(left_exon_median_depth,right_exon_median_depth,intron_median_depth,
        intron_covered_fraction,QC_boundary_fragments_left,QC_boundary_fragments_right,QC_CJ_fragments)])
      if(!isTRUE(all.equal(got,saved,tolerance=1e-10))) stop('BAM/measurement mismatch: ',e$event_id,' ',samples$sample[j])
      d <- data.table(pos=pos,depth=z$depth)
      d[,depth_s:=data.table::frollmean(depth,n=min(15L,nrow(d)),align='center')]
      d[!is.finite(depth_s),depth_s:=depth]
      data[[j]] <- d
      a <- merge(z$arcs,canonical,by=c('Start','End'))
      a[,target:=Start==e$Start & End==e$End]
      setorder(a,-fragments,Start,End)
      arcs[[j]] <- rbind(a[target==TRUE],head(a[target==FALSE],7L))
      v[,`:=`(page=i,Chr=e$Chr,Start=e$Start,End=e$End,Strand=e$Strand,group=samples$group[j],
        display_transcript=tx,selection=mode,
        IR_cov_pct=100*breadth,IR_depth_pct=100*depth_ratio,
        JF_IRFinder_left_pct=JF_depth_left_pct,JF_IRFinder_right_pct=JF_depth_right_pct,
        JF_Q20_left_pct=if(left_depth>0) 100*QC_boundary_fragments_left/left_depth else NA_real_,
        JF_Q20_right_pct=if(right_depth>0) 100*QC_boundary_fragments_right/right_depth else NA_real_,
        whole_intron_cov_pct=100*mean(z$depth[pos>e$Start & pos<=e$End]>0))]
      values[[length(values)+1L]] <- v
    }
    top <- max(1,unlist(lapply(data,function(d) max(d$depth))))
    for(j in seq_len(nrow(samples))) {
      v <- values[[length(values)-nrow(samples)+j]]
      a <- arcs[[j]]
      a[,height:=top*ifelse(target,.36,.12+.035*(seq_len(.N)%%4))]
      a[,`:=`(label_x=(Start+1L+End)/2,label_y=top*1.08+height+top*.025)]
      curves <- if(nrow(a)) rbindlist(lapply(seq_len(nrow(a)),function(k) {
        t <- seq(0,1,length.out=120L)
        data.table(x=a$Start[k]+1L+(a$End[k]-a$Start[k]-1L)*t,
          y=top*1.08+a$height[k]*sin(pi*t),arc=k,target=a$target[k])
      })) else data.table(x=numeric(),y=numeric(),arc=integer(),target=logical())
      col <- colours[[samples$group[j]]]
      title <- paste0(samples$sample[j],' [',samples$group[j],']  |  IR L/R (Q20): ',
        v$QC_boundary_fragments_left,' / ',v$QC_boundary_fragments_right,
        '; IRFinder: ',v$IRFinder_boundary_reads_left,' / ',v$IRFinder_boundary_reads_right,'  |  CJ (Q20): ',v$QC_CJ_fragments)
      subtitle <- paste0('JF (Q20) L/R: ',fmt(v$JF_Q20_left_pct),'% / ',fmt(v$JF_Q20_right_pct),
        '%  |  JF (IRFinder) L/R: ',fmt(v$JF_depth_left_pct),'% / ',fmt(v$JF_depth_right_pct),
        '%\nIR depth: ',fmt(v$IR_depth_pct),'%  |  IR_cov: ',fmt(v$IR_cov_pct),
        '%  |  IRFinder ratio: ',fmt(100*v$IRratio),'%  |  median intron/exons L/R: ',
        fmt(v$intron_median_depth),' / ',fmt(v$left_exon_median_depth),' / ',fmt(v$right_exon_median_depth),
        '  |  pass rule: ',if(v[[flag]]) 'yes' else 'no')
      p <- ggplot()+
        annotate('rect',xmin=e$Start+.5,xmax=e$End+.5,ymin=0,ymax=top*1.52,fill='#F5C4B3',alpha=.28)+
        geom_area(data=data[[j]],aes(pos,depth_s),fill=col,alpha=.5)+
        geom_line(data=data[[j]],aes(pos,depth),colour=col,linewidth=.2,alpha=.55)+
        geom_vline(xintercept=c(e$Start+.5,e$End+.5),colour='#B05A48',linetype='dashed',linewidth=.4)+
        geom_segment(data=mask_segments,aes(x=Start+1L,xend=End,y=-top*.035,yend=-top*.035),
                     colour='#D88727',linewidth=2)+
        geom_line(data=curves[target==FALSE],aes(x,y,group=arc),colour='grey60',linewidth=.6)+
        geom_line(data=curves[target==TRUE],aes(x,y,group=arc),colour='#17365D',linewidth=1.1)+
        geom_text(data=a[target==FALSE],aes(label_x,label_y,label=fragments),colour='grey45',size=2.4,check_overlap=TRUE)+
        geom_label(data=a[target==TRUE],aes(label_x,label_y,label=paste0('CJ = ',fragments)),
                   colour='#17365D',fill='white',size=2.8,label.size=0,label.padding=grid::unit(.05,'lines'))+
        scale_x_continuous(breaks=pretty(c(lo,hi),n=5),labels=function(x) format(x,scientific=FALSE,big.mark=',',trim=TRUE),expand=c(0,0))+
        scale_y_continuous(breaks=pretty(c(0,top),n=3)[pretty(c(0,top),n=3)<=top],expand=c(0,0))+
        coord_cartesian(xlim=c(lo+1L,hi),ylim=c(-top*.07,top*1.55))+
        labs(title=title,subtitle=subtitle,x=NULL,y='Depth')+
        theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
          plot.title=element_text(size=10,face='bold',colour=col),plot.subtitle=element_text(size=8.5),
          axis.text.x=element_blank(),axis.ticks.x=element_blank(),plot.margin=margin(4,8,2,8))
      if(v$QC_CJ_fragments==0L) p <- p+annotate('text',x=(e$Start+e$End)/2,y=top*1.44,label='CJ = 0',colour='#17365D',size=2.8)
      tracks[[j]] <- p
    }
    gene <- ggplot()+
      annotate('rect',xmin=e$Start+.5,xmax=e$End+.5,ymin=.05,ymax=.85,fill='#F5C4B3',alpha=.35)+
      annotate('segment',x=lo+1L,xend=hi,y=.4,yend=.4,colour='grey45',linewidth=.5)+
      geom_rect(data=visible,aes(xmin=x,xmax=xend,ymin=.2,ymax=.65),fill='grey30')+
      geom_text(data=visible,aes(x=(x+xend)/2,y=.94,label=exon_label),size=2.7,check_overlap=TRUE)+
      geom_segment(data=mask_segments,aes(x=Start+1L,xend=End,y=.08,yend=.08),colour='#D88727',linewidth=2)+
      annotate('segment',x=if(e$Strand=='+') e$Start+(e$End-e$Start)*.42 else e$Start+(e$End-e$Start)*.58,
        xend=if(e$Strand=='+') e$Start+(e$End-e$Start)*.58 else e$Start+(e$End-e$Start)*.42,
        y=.4,yend=.4,colour='grey35',arrow=grid::arrow(length=grid::unit(.1,'inches')))+
      scale_x_continuous(breaks=pretty(c(lo,hi),n=5),labels=function(x) format(x,scientific=FALSE,big.mark=',',trim=TRUE),expand=c(0,0))+
      coord_cartesian(xlim=c(lo+1L,hi),ylim=c(-.05,1.1))+
      labs(x=paste0('Genomic position (chr',e$Chr,'); strand ',e$Strand),y=NULL)+
      theme_bw(base_size=10)+theme(panel.grid=element_blank(),axis.text.y=element_blank(),axis.ticks.y=element_blank(),plot.margin=margin(0,8,0,8))
    rule <- 'IR depth >60% and IR_cov >85%'
    description <- paste0('Selection: native QC + ',rule,' in the same sample; cohort PSR >=',100*as.numeric(Sys.getenv('IR_MIN_PSR','0.10')),'%')
    caption <- paste0('JF L/R = boundary counts / local exon median depth x100. Q20 uses filtered fragments; IRFinder uses native boundary counts with a different read policy.\n',
      'Local exon medians use up to 100 bp common flank segments; the original script used one selected exon.\n',
      'IR depth = min(intron/left exon, intron/right exon) x100. IR_cov = covered usable intron bases / usable bases x100. These are different measures.\n',
      'BAM: MAPQ >=20; duplicate-marked/non-primary/QC-failed reads excluded; mates count separately. Navy arc = target CJ; grey = other annotated splices; arc heights are schematic.\n',
      'Fill: 15-base mean; thin line: raw depth. Orange strips: caller mask (',sum(sizes),'/',e$End-e$Start,' bp usable). Same depth scale in all samples.\n',
      'Display transcript: ',tx,'. Exon numbers follow its 5\' to 3\' order. No purity correction; JF/IR depth can exceed 100% and are not calibrated RNA fractions.')
    page <- wrap_plots(c(tracks,list(gene)),ncol=1,heights=c(rep(1.9,nrow(samples)),.75))+
      plot_annotation(title=paste0(e$Gene,'  |  IR candidate  |  chr',e$Chr,':',e$Start+1L,'-',e$End,' (',e$Strand,')  |  ',i,'/',nrow(events)),
        subtitle=description,caption=caption,
        theme=theme(plot.title=element_text(size=15,face='bold'),plot.subtitle=element_text(size=10),
                    plot.caption=element_text(size=8,hjust=0),plot.margin=margin(10,10,10,10)))
    print(page)
    cat('Plotted',i,'/',nrow(events),e$Gene,e$event_id,'\n')
    flush.console()
  }
  fwrite(rbindlist(values),file.path(out,'IR_values.tsv'),sep='\t',na='NA')
  cat('Completed:',normalizePath(out),'\n')
}



classify_IR <- function(q,min_psr=as.numeric(Sys.getenv('IR_MIN_PSR','0.10'))) {
  if(length(min_psr)!=1L || !is.finite(min_psr) || min_psr<0 || min_psr>1) stop('IR_MIN_PSR must be between 0 and 1')
  q <- copy(q)
  q[,JF_depth_left_pct:=100*IRFinder_boundary_reads_left/left_exon_median_depth]
  q[,JF_depth_right_pct:=100*IRFinder_boundary_reads_right/right_exon_median_depth]
  q[!is.finite(JF_depth_left_pct),JF_depth_left_pct:=NA_real_]
  q[!is.finite(JF_depth_right_pct),JF_depth_right_pct:=NA_real_]
  q[,depth_ratio:=pmin(intron_over_left_exon,intron_over_right_exon)]
  q[,`:=`(IR_cov_pct=100*intron_covered_fraction,IR_depth_pct=100*depth_ratio)]
  q[,depth_pass:=native_pass & status=='measured' & is.finite(depth_ratio) &
      is.finite(intron_covered_fraction) & depth_ratio>.60 & intron_covered_fraction>.85]
  q[is.na(depth_pass),depth_pass:=FALSE]
  if(!nrow(q)) {
    q[,`:=`(positive_samples=integer(),total_samples=integer(),PSR=numeric(),PSR_pass=logical(),pass=logical())]
    return(q)
  }
  psr <- q[,.(positive_samples=sum(depth_pass),total_samples=.N,PSR=mean(depth_pass)),by=event_id]
  if(uniqueN(psr$total_samples)!=1L) stop('Incomplete cohort sample denominator for PSR')
  q <- merge(q,psr,by='event_id',all.x=TRUE,sort=FALSE)
  q[,PSR_pass:=PSR>=min_psr]
  q[,pass:=depth_pass & PSR_pass]
  q
}

export_IR <- function(result,samples,out) {
  q <- classify_IR(result$q)
  events <- copy(result$events)
  passing <- q[pass==TRUE]
  psr <- unique(q[event_id %chin% q[depth_pass==TRUE,event_id],.(event_id,Gene,positive_samples,total_samples,PSR,PSR_pass)])
  chosen <- events[event_id %chin% passing$event_id]
  setorder(chosen,Chr,Start,End,Strand)
  tx <- data.table(event_id=character(),ENST=character())
  if(nrow(chosen)) {
    chosen[,gene_id:=sub('\\.[0-9]+$','',EnsemblID)]
    matched <- merge(chosen,result$introns,by=c('Chr','Strand','gene_id','Start','End'),allow.cartesian=TRUE)
    tx <- matched[,.(ENST=paste(sort(unique(transcript)),collapse=';')),by=event_id]
    if(!setequal(tx$event_id,chosen$event_id)) stop('A passing IR lacks its exact exon pair')
  }
  pairs <- passing[order(match(sample,samples$sample)),.(samples=paste(sample,collapse=','),
    IR_depth=paste(formatC(IR_depth_pct,format='f',digits=2),collapse=','),
    IR_cov=paste(formatC(IR_cov_pct,format='f',digits=2),collapse=',')),by=event_id]
  candidates <- merge(chosen[,.(event_id,Gene)],tx,by='event_id',all.x=TRUE)
  candidates <- merge(candidates,pairs,by='event_id',all.x=TRUE)
  candidates <- candidates[match(chosen$event_id,event_id),.(event_id,Gene,ENST,samples,IR_depth,IR_cov)]
  matrix <- data.table(event_id=chosen$event_id)
  for(sid in samples$sample) {
    rows <- q[sample==sid]
    values <- as.integer(rows$pass[match(matrix$event_id,rows$event_id)])
    if(anyNA(values)) stop('Incomplete matrix for ',sid)
    set(matrix,j=sid,value=values)
  }
  bed <- chosen[,.(chrom=ifelse(Chr=='MT','chrM',paste0('chr',Chr)),start=Start,end=End,
                   name=paste(Gene,event_id,sep='|'),score=0L,strand=Strand)]
  counts <- data.table(stage=c('native_filter','depth_evaluable','depth_coverage_filter','PSR_filter'),
    events=c(nrow(events),uniqueN(q[status=='measured',event_id]),uniqueN(q[depth_pass==TRUE,event_id]),nrow(chosen)),
    event_sample_pairs=c(sum(q$native_pass),sum(q$status=='measured'),sum(q$depth_pass),nrow(passing)))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  fwrite(q,file.path(out,'IR_measurements.tsv'),sep='\t',na='NA')
  fwrite(candidates,file.path(out,'IR_candidates.tsv'),sep='\t',na='NA')
  fwrite(bed,file.path(out,'IR_candidates.bed'),sep='\t',col.names=FALSE)
  fwrite(matrix,file.path(out,'IR_matrix.tsv'),sep='\t')
  fwrite(psr,file.path(out,'IR_PSR.tsv'),sep='\t')
  fwrite(counts,file.path(out,'IR_counts.tsv'),sep='\t')
  print(counts)
  cat('Final matrix:',nrow(matrix),'introns x',nrow(samples),'samples; ',nrow(passing),'positive cells.\n')
  invisible(q)
}

run_step <- function(args,code_path) {
  if(!length(args)) {
    out <- Sys.getenv('IR_OUTPUT_DIR',file.path(Sys.getenv('OUTPUT_DIR','results'),'IR'))
    gtf <- Sys.getenv('IRFINDER_GTF_GZ',file.path(Sys.getenv('INPUT_DIR','0_Input_Files'),
                   paste0('gencode.v',Sys.getenv('GENCODE_RELEASE','50'),'.annotation.gtf.gz')))
    ref <- file.path(Sys.getenv('IRFINDER_REF_DIR',file.path(Sys.getenv('INPUT_DIR','0_Input_Files'),
                     paste0('irfinder_reference_',Sys.getenv('IRFINDER_RUN_TAG','gencode_v50')))),
                     'IRFinder','ref-cover.bed')
    args <- c(file.path(out,'IR_native.tsv'),gtf,ref,file.path(out,'IR_samples.tsv'),out)
  }
  if(length(args)!=5L) stop('Usage: Rscript 05e_IR_depth.R IR_native.tsv annotation.gtf.gz ref-cover.bed IR_samples.tsv output_dir')
  plots <- Sys.getenv('IR_MAKE_PLOTS','1')
  limit <- suppressWarnings(as.integer(Sys.getenv('IR_PLOT_LIMIT','0')))
  if(!plots %chin% c('0','1') || is.na(limit) || limit<0L) stop('Invalid IR_MAKE_PLOTS or IR_PLOT_LIMIT')
  if(plots=='1') {
    if(!requireNamespace('ggplot2',quietly=TRUE) || !requireNamespace('patchwork',quietly=TRUE))
      stop('Sashimi plots need ggplot2 and patchwork')
    suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
  }
  result <- measure_IR(args,code_path)
  samples <- fread(args[4])
  export_IR(result,samples,args[5])
  if(plots=='1') run_sashimi(c(args[5],args[4],args[2],args[3],file.path(args[5],'sashimi'),as.character(limit)))
}
if(sys.nframe()==0L) {
  code_path <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1L])
  run_step(commandArgs(TRUE),code_path)
}
