#!/usr/bin/env Rscript
# Title: "Step 05d - Aggregate IRFinder Results and Filter Native IR Candidates"
# December 17, 2026 (documentation update) | Gaurav Raichand | The Institute of Cancer Research
#
# Purpose: Aggregate the native IRFinder measurements produced by Step 05c
#          and identify introns with technical support in at least one sample.
#
# Input:   IRFinder-IR-dir.txt or IRFinder-IR-nondir.txt per selected sample.
#          Sample manifest or selected sample list and BAM paths from settings.
# Output:  IR_native.tsv and IR_samples.tsv for Step 05e (IR depth analysis).
#          IR_native_counts.tsv and IR_inputs.tsv for QC and reproducibility.
#
# Native filter (all conditions must pass in the same sample):
#   1. IRFinder class = clean and IRratio >= 0.10.
#   2. IntronDepth >= 3 and max(SpliceLeft, SpliceRight) >= 4.
#   3. Warning = "-" or "NonUniformIntronCover".
# Each candidate retains measurements for every selected sample. Cohort PSR
# and additional BAM depth/coverage filtering are applied in Step 05e.

###########################################################################
#  Step 0: Load Packages --------------------------------------------------
###########################################################################

suppressPackageStartupMessages(library(data.table))

###########################################################################
#  Step 1: Standardize Chromosome Names -----------------------------------
###########################################################################

normal_chr <- function(x) {
  x <- sub('^chr','',as.character(x),ignore.case=TRUE)
  x[x=='M'] <- 'MT'
  x
}

###########################################################################
#  Step 2: Prepare and Validate the Sample Manifest -----------------------
###########################################################################

ir_samples <- function() {
  path <- Sys.getenv('IR_SAMPLE_MANIFEST','')
  # Resolve relative BAM paths against the supplied manifest directory.
  if(nzchar(path)) {
    x <- fread(path)
    if('sample_id' %in% names(x) && !'sample' %in% names(x)) setnames(x,'sample_id','sample')
    if(!all(c('sample','bam','library') %in% names(x))) stop('IR_SAMPLE_MANIFEST needs sample, bam, library')
    relative <- !grepl('^/',x$bam)
    x[relative,bam:=file.path(dirname(normalizePath(path)),bam)]
    samples_file <- Sys.getenv('SELECTED_SAMPLES_TXT','')
    if(nzchar(samples_file)) {
      ids <- trimws(readLines(samples_file,warn=FALSE)); ids <- ids[nzchar(ids)]
      x <- x[sample %chin% ids]
      if(anyDuplicated(ids) || !setequal(ids,x$sample))
        stop('IR_SAMPLE_MANIFEST must contain every retained sample')
    }
  } else {
    # Locate BAMs for the samples selected upstream.
    samples_file <- Sys.getenv('SELECTED_SAMPLES_TXT')
    ids <- trimws(readLines(samples_file,warn=FALSE)); ids <- ids[nzchar(ids)]
    directory <- Sys.getenv('BAM_DIR',dirname(Sys.getenv('STAR_SJ_DIR','')))
    if(!nzchar(directory) || directory=='.') stop('Set BAM_DIR or IR_SAMPLE_MANIFEST')
    bams <- vapply(ids,function(id) {
      paths <- file.path(directory,paste0(id,c('.markdup.sorted.bam','.sorted.bam','.bam')))
      found <- paths[file.exists(paths)]
      if(!length(found)) stop('Missing BAM for ',id)
      found[1L]
    },character(1))
    x <- data.table(sample=ids,bam=bams,library=Sys.getenv('IR_LIBRARY','reverse'))
  }
  # Require one valid manifest record per sample and consistent library mode.
  if(!nrow(x) || anyNA(x[,.(sample,bam,library)]) || anyDuplicated(x$sample) ||
     any(!nzchar(x$sample)) || any(grepl('[/\\\\\t\r\n]',x$sample)) ||
     any(!x$library %chin% c('reverse','forward','unstranded'))) stop('Invalid IR sample manifest')
  if(!all(file.exists(x$bam))) stop('Missing BAM in IR sample manifest')
  x[,bam:=normalizePath(bam)]
  if(any(x$library=='unstranded') && any(x$library!='unstranded'))
    stop('Run stranded and unstranded samples separately: their reference masks differ')
  x
}

###########################################################################
#  Step 3: Aggregate IRFinder Measurements and Apply Native QC ------------
###########################################################################

run_native <- function() {
  samples <- ir_samples()
  # Select stranded or unstranded IRFinder results ------------------------
  direction <- Sys.getenv('IRFINDER_DIRECTION','auto')
  expected <- if(all(samples$library=='unstranded')) 'nondir' else 'dir'
  if(direction=='auto') direction <- expected
  if(!direction %chin% c('dir','nondir') || direction!=expected)
    stop('IRFINDER_DIRECTION disagrees with the library orientation in the sample manifest')
  output <- Sys.getenv('IR_OUTPUT_DIR',file.path(Sys.getenv('OUTPUT_DIR','results'),'IR'))
  tag <- Sys.getenv('IRFINDER_RUN_TAG','gencode_v50')
  directory <- Sys.getenv('IRFINDER_RESULTS_DIR',file.path(Sys.getenv('OUTPUT_DIR','results'),paste0('irfinder_results_',tag)))
  # Define the native 21-column IRFinder format ---------------------------
  columns <- c('Chr','Start','End','GeneIntronDetails','Score','Strand','ExcludedBases',
    'Coverage','IntronDepth','Intron25','Intron50','Intron75','ExonToIntronReadsLeft',
    'ExonToIntronReadsRight','IntronDepthFirst50','IntronDepthLast50','SpliceLeft',
    'SpliceRight','SpliceExact','IRratio','Warnings')
  raw_paths <- file.path(directory,samples$sample,paste0('IRFinder-IR-',direction,'.txt'))
  if(!all(file.exists(raw_paths)) || any(file.info(raw_paths)$size==0)) stop('Missing/empty IRFinder result: ',paste(raw_paths[!file.exists(raw_paths) | file.info(raw_paths)$size==0],collapse=', '))
  counts <- list()
  # Read individual sample results ----------------------------------------
  rows <- lapply(seq_len(nrow(samples)),function(i) {
    z <- fread(raw_paths[i],header=FALSE,sep='\t',fill=FALSE,quote='')
    z <- z[!startsWith(as.character(z[[1L]]),'#')]
    if(ncol(z)!=21L || !nrow(z)) stop('Expected the 21-column IRFinder format: ',raw_paths[i])
    setnames(z,columns)
    n_raw <- nrow(z)
    # Extract the gene symbol, Ensembl gene ID and IRFinder intron class.
    z[,`:=`(sample=samples$sample[i],Chr=normal_chr(Chr),
      Gene=sub('/.*$','',GeneIntronDetails),
      EnsemblID=sub('^[^/]+/([^/]+)/.*$','\\1',GeneIntronDetails),
      IR_class=sub('^.*/','',GeneIntronDetails))]
    z <- z[IR_class=='clean']
    # Validate the clean intron measurements and BED-style event coordinates.
    fields <- c('Start','End','IRratio','IntronDepth','SpliceLeft','SpliceRight',
                'ExonToIntronReadsLeft','ExonToIntronReadsRight')
    for(col in fields) set(z,j=col,value=as.numeric(z[[col]]))
    if(!nrow(z) || anyNA(z[,c(fields,'Warnings','Chr','Strand','Gene','EnsemblID'),with=FALSE]) ||
       any(!vapply(z[,..fields],function(v) all(is.finite(v) & v>=0),logical(1))) ||
       any(z$Start>=z$End | z$IRratio>1) || any(z$Start!=floor(z$Start) | z$End!=floor(z$End)) ||
       any(z$End>.Machine$integer.max) ||
       any(!z$Strand %chin% c('+','-'))) stop('Invalid clean IR measurements: ',raw_paths[i])
    z[,`:=`(Start=as.integer(Start),End=as.integer(End))]
    z[,event_id:=paste(Chr,Start,End,Strand,sep=':')]
    if(anyDuplicated(z$event_id)) stop('Duplicate clean event in ',samples$sample[i])
    # Record the native technical pass independently for each sample.
    z[,native_pass:=IRratio>=.10 & IntronDepth>=3 & pmax(SpliceLeft,SpliceRight)>=4 &
      Warnings %chin% c('-','NonUniformIntronCover')]
    counts[[i]] <<- data.table(sample=samples$sample[i],raw_events=n_raw,
                               clean_events=nrow(z),native_pass_events=sum(z$native_pass))
    z[,c('event_id','sample','Chr','Start','End','Strand','Gene','EnsemblID','IR_class',
          setdiff(columns,c('Chr','Start','End','Strand')),'native_pass'),with=FALSE]
  })

  # Check cohort completeness and shortlist candidates --------------------
  x <- rbindlist(rows)
  if(nrow(x)!=uniqueN(x$event_id)*nrow(samples)) stop('Samples have different clean-intron universes')
  meta <- unique(x[,.(event_id,Chr,Start,End,Strand,Gene,EnsemblID)])
  if(anyDuplicated(meta$event_id)) stop('Conflicting annotation between IRFinder samples')
  # Keep every sample measurement for each intron with at least one pass.
  ids <- unique(x[native_pass==TRUE,event_id])
  x <- x[event_id %chin% ids]

  # Write candidate measurements, sample manifest and QC files ------------
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  fwrite(x,file.path(output,'IR_native.tsv'),sep='\t',na='NA')
  fwrite(samples,file.path(output,'IR_samples.tsv'),sep='\t',na='NA')
  fwrite(rbindlist(counts),file.path(output,'IR_native_counts.tsv'),sep='\t')
  fwrite(data.table(sample=samples$sample,direction=direction,input=normalizePath(raw_paths),
    md5=unname(tools::md5sum(raw_paths)),run_tag=tag),file.path(output,'IR_inputs.tsv'),sep='\t')
  cat('Native filter: clean; IRratio >=0.10; IntronDepth >=3; max(SpliceLeft,SpliceRight) >=4;\n',
      'warning - or NonUniformIntronCover, all in the same sample.\n',sep='')
  print(rbindlist(counts))
  cat('Candidates for depth classification:',length(ids),'distinct introns; ',
      sum(x$native_pass),'passing event/sample pairs. No recurrence filter.\n',sep='')
  cat('Outputs:',normalizePath(output),'\n')
}
###########################################################################
#  Step 4: Execute Step 05d -----------------------------------------------
###########################################################################

if(sys.nframe()==0L) run_native()
