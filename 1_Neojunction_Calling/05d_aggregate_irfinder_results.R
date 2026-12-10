#!/usr/bin/env Rscript
# Step 05d: native IRFinder QC only. No groups, delta ratio or recurrence gate.
# Run from the project with its config exported, or set the paths below.
# Output IR_native.tsv keeps ALL sample measurements for every intron with
# >=1 native pass. native_pass is evaluated independently in each sample.
suppressPackageStartupMessages(library(data.table))

normal_chr <- function(x) {
  x <- sub('^chr','',as.character(x),ignore.case=TRUE)
  x[x=='M'] <- 'MT'
  x
}

ir_samples <- function() {
  path <- Sys.getenv('IR_SAMPLE_MANIFEST','')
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
  if(!nrow(x) || anyNA(x[,.(sample,bam,library)]) || anyDuplicated(x$sample) ||
     any(!nzchar(x$sample)) || any(grepl('[/\\\\\t\r\n]',x$sample)) ||
     any(!x$library %chin% c('reverse','forward','unstranded'))) stop('Invalid IR sample manifest')
  if(!all(file.exists(x$bam))) stop('Missing BAM in IR sample manifest')
  x[,bam:=normalizePath(bam)]
  if(any(x$library=='unstranded') && any(x$library!='unstranded'))
    stop('Run stranded and unstranded samples separately: their reference masks differ')
  x
}

run_native <- function() {
  samples <- ir_samples()
  direction <- Sys.getenv('IRFINDER_DIRECTION','auto')
  expected <- if(all(samples$library=='unstranded')) 'nondir' else 'dir'
  if(direction=='auto') direction <- expected
  if(!direction %chin% c('dir','nondir') || direction!=expected)
    stop('IRFINDER_DIRECTION disagrees with the library orientation in the sample manifest')
  output <- Sys.getenv('IR_OUTPUT_DIR',file.path(Sys.getenv('OUTPUT_DIR','results'),'IR'))
  tag <- Sys.getenv('IRFINDER_RUN_TAG','gencode_v50')
  directory <- Sys.getenv('IRFINDER_RESULTS_DIR',file.path(Sys.getenv('OUTPUT_DIR','results'),paste0('irfinder_results_',tag)))
  columns <- c('Chr','Start','End','GeneIntronDetails','Score','Strand','ExcludedBases',
    'Coverage','IntronDepth','Intron25','Intron50','Intron75','ExonToIntronReadsLeft',
    'ExonToIntronReadsRight','IntronDepthFirst50','IntronDepthLast50','SpliceLeft',
    'SpliceRight','SpliceExact','IRratio','Warnings')
  raw_paths <- file.path(directory,samples$sample,paste0('IRFinder-IR-',direction,'.txt'))
  if(!all(file.exists(raw_paths)) || any(file.info(raw_paths)$size==0)) stop('Missing/empty IRFinder result: ',paste(raw_paths[!file.exists(raw_paths) | file.info(raw_paths)$size==0],collapse=', '))
  counts <- list()
  rows <- lapply(seq_len(nrow(samples)),function(i) {
    z <- fread(raw_paths[i],header=FALSE,sep='\t',fill=FALSE,quote='')
    z <- z[!startsWith(as.character(z[[1L]]),'#')]
    if(ncol(z)!=21L || !nrow(z)) stop('Expected the 21-column IRFinder format: ',raw_paths[i])
    setnames(z,columns)
    n_raw <- nrow(z)
    z[,`:=`(sample=samples$sample[i],Chr=normal_chr(Chr),
      Gene=sub('/.*$','',GeneIntronDetails),
      EnsemblID=sub('^[^/]+/([^/]+)/.*$','\\1',GeneIntronDetails),
      IR_class=sub('^.*/','',GeneIntronDetails))]
    z <- z[IR_class=='clean']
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
    z[,native_pass:=IRratio>=.10 & IntronDepth>=3 & pmax(SpliceLeft,SpliceRight)>=4 &
      Warnings %chin% c('-','NonUniformIntronCover')]
    counts[[i]] <<- data.table(sample=samples$sample[i],raw_events=n_raw,
                               clean_events=nrow(z),native_pass_events=sum(z$native_pass))
    z[,c('event_id','sample','Chr','Start','End','Strand','Gene','EnsemblID','IR_class',
          setdiff(columns,c('Chr','Start','End','Strand')),'native_pass'),with=FALSE]
  })
  x <- rbindlist(rows)
  if(nrow(x)!=uniqueN(x$event_id)*nrow(samples)) stop('Samples have different clean-intron universes')
  meta <- unique(x[,.(event_id,Chr,Start,End,Strand,Gene,EnsemblID)])
  if(anyDuplicated(meta$event_id)) stop('Conflicting annotation between IRFinder samples')
  ids <- unique(x[native_pass==TRUE,event_id])
  x <- x[event_id %chin% ids]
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
if(sys.nframe()==0L) run_native()
