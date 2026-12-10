#!/usr/bin/env Rscript
# Title: "Step 10c combine NJ+IR to generate list of ALL NEO-JUNCTIONS"
# December 09, 2026 | Gaurav Raichand | The Institute of Cancer Research
#
# A candidate catalogue for the future type-aware Phase 2; not a Step 11 input yet.
# Rscript 10c_combine_NJ_IR.R [NJ_events.tsv NJ_matrix.tsv IR_candidates.tsv IR_matrix.tsv output.tsv]
# Rows are type-specific events; columns preserve explicit sample 0/1/NA values.
suppressPackageStartupMessages(library(data.table))

normal_chr <- function(x) {
  x <- sub('^chr','',as.character(x),ignore.case=TRUE);x[x=='M'] <- 'MT';x
}

read_matrix <- function(path) {
  x <- fread(path,na.strings=c('','NA'))
  key <- intersect(c('event_id','junc.id'),names(x))[1L]
  if(is.na(key)) stop('Matrix needs event_id or junc.id: ',path)
  setnames(x,key,'source_id')
  if(anyNA(x$source_id) || anyDuplicated(x$source_id)) stop('Missing/duplicated matrix event: ',path)
  samples <- setdiff(names(x),'source_id')
  if(!length(samples)) stop('Matrix has no sample columns: ',path)
  for(s in samples) {
    values <- x[[s]]
    if(any(!is.na(values) & !values %in% c(0,1))) stop('Non-binary matrix column: ',s)
    set(x,j=s,value=as.integer(values))
  }
  x
}

normal_events <- function(path,type) {
  x <- fread(path,na.strings=c('','NA'))
  key <- intersect(c('event_id','junc.id'),names(x))[1L]
  if(is.na(key)) stop('Event table needs event_id or junc.id: ',path)
  setnames(x,key,'source_id')
  if(anyNA(x$source_id) || anyDuplicated(x$source_id)) stop('Missing/duplicated event in ',path)
  if(type=='IR') {
    parts <- tstrsplit(x$source_id,':',fixed=TRUE)
    if(nrow(x) && length(parts)!=4L) stop('IR identifiers must be Chr:Start:End:Strand')
    if(nrow(x)) x[,`:=`(Chr=normal_chr(parts[[1]]),Start=as.integer(parts[[2]]),
                         End=as.integer(parts[[3]]),Strand=parts[[4]])]
  } else {
    parts <- tstrsplit(x$source_id,':',fixed=TRUE)
    if(nrow(x) && length(parts)!=3L) stop('NJ identifiers must be chr:strand:start-end')
    if(nrow(x)) {
      ends <- tstrsplit(parts[[3]],'-',fixed=TRUE)
      if(length(ends)!=2L) stop('Invalid NJ coordinates')
      x[,`:=`(Chr=normal_chr(parts[[1]]),Strand=parts[[2]],
               Start=as.integer(ends[[1]]),End=as.integer(ends[[2]]))]
    }
  }
  if(!nrow(x)) {
    for(col in c('Chr','Strand','Gene','ENST')) if(!col %in% names(x)) x[,(col):=character()]
    for(col in c('Start','End')) if(!col %in% names(x)) x[,(col):=integer()]
  }
  if(!'Gene' %in% names(x)) {
    if('symbol' %in% names(x)) setnames(x,'symbol','Gene') else x[,Gene:=NA_character_]
  }
  if(!'ENST' %in% names(x)) {
    if('enst' %in% names(x)) setnames(x,'enst','ENST') else x[,ENST:=NA_character_]
  }
  if(anyNA(x[,.(Chr,Start,End,Strand)]) || any(x$Start<0 | x$Start>=x$End) ||
     any(!x$Strand %chin% c('+','-'))) stop('Invalid coordinates in ',path)
  x[,`:=`(event_type=type,coordinate_system='0-based-half-open',
    normal_filter_status=if(type=='NJ') 'passed_Step10_GTEx_filter' else 'not_tested')]
  x[,junc.id:=paste0('chr',Chr,':',Strand,':',Start,'-',End)]
  x[,event_id:=paste(event_type,junc.id,sep='|')]
  x[,.(event_id,event_type,junc.id,source_id,Chr,Start,End,Strand,Gene,ENST,
        coordinate_system,normal_filter_status)]
}

combine_events <- function(nj_events,nj_matrix,ir_events,ir_matrix,output) {
  tables <- list();matrices <- list()
  for(type in c('NJ','IR')) {
    ep <- if(type=='NJ') nj_events else ir_events
    mp <- if(type=='NJ') nj_matrix else ir_matrix
    if(!nzchar(ep) && !nzchar(mp)) next
    if(!file.exists(ep) || !file.exists(mp)) stop('Missing ',type,' event table or matrix')
    e <- normal_events(ep,type);m <- read_matrix(mp)
    if(!setequal(e$source_id,m$source_id)) stop(type,' event and matrix rows differ')
    tables[[type]] <- e;matrices[[type]] <- m
  }
  if(!length(tables)) stop('No input event tables')
  samples <- unique(unlist(lapply(matrices,function(m) setdiff(names(m),'source_id')),use.names=FALSE))
  reserved <- names(tables[[1]])
  if(any(samples %chin% reserved)) stop('Sample identifier conflicts with a metadata column')
  for(type in names(tables)) {
    z <- merge(tables[[type]],matrices[[type]],by='source_id',all.x=TRUE,sort=FALSE)
    # Missing sample columns indicate unassessed samples, not zero evidence.
    for(s in setdiff(samples,names(z))) set(z,j=s,value=rep(NA_integer_,nrow(z)))
    setcolorder(z,c(reserved,samples));tables[[type]] <- z
  }
  result <- rbindlist(tables,use.names=TRUE)
  if(anyDuplicated(result$event_id)) stop('Duplicate type-specific event after merge')
  setorder(result,event_type,Chr,Start,End,Strand)
  dir.create(dirname(output),recursive=TRUE,showWarnings=FALSE)
  fwrite(result,output,sep='\t',na='NA')
  print(result[,.(events=.N),by=event_type])
  cat('Saved',nrow(result),'events with',length(samples),'sample columns:',output,'\n')
  invisible(result)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if(!length(args)) {
    root <- Sys.getenv('STEP10_OUTPUT_DIR','results/phase1/neojunction');nj <- Sys.getenv('NJ_OUTPUT_DIR',file.path(root,'NJ'))
    ir <- Sys.getenv('IR_OUTPUT_DIR',file.path(root,'IR'))
    args <- c(file.path(nj,'NJ_events.tsv'),file.path(nj,'NJ_matrix.tsv'),
              file.path(ir,'IR_candidates.tsv'),file.path(ir,'IR_matrix.tsv'),file.path(root,'All_Neojunctions.tsv'))
    if(Sys.getenv('ENABLE_IRFINDER','1')=='0') args[3:4] <- ''
  }
  if(length(args)!=5L) stop('Usage: Rscript 10c_combine_NJ_IR.R NJ_events.tsv NJ_matrix.tsv IR_candidates.tsv IR_matrix.tsv output.tsv')
  do.call(combine_events,as.list(args))
}
