#!/usr/bin/env Rscript
# Title: "Step 11c - Generate Transcript-Matched Neojunction Sashimi Plots"
# December 17, 2026 (documentation update) | Gaurav Raichand | The Institute of Cancer Research
#
# Purpose: Visualize neojunctions using the exact WT transcript model selected
#          from the Step 11 amino-acid prediction results, including junction
#          type, frameshift, stop-codon status and model notes.
#
# Input:   Cached NJ window coverage and STAR junction data from Step 10b;
#          confirmed Step 11 amino-acid predictions and WT_Exon_Map.tsv.
# Output:  NJ_sashimi.pdf and NJ_sashimi_values.tsv for the plotted samples.
#
# Coverage and STAR junction counts are loaded from the Phase 1 cache.
# The exon median and depth-based JF are recalculated for the matched WT model.
# Sample Judge values and STAR junction fractions are carried forward.
# Each sample panel displays the target NJ, up to seven other local
# junction arcs, coverage and exon labels. Sample judgements determine colour.
#
# Usage: Rscript 11c_NJ_sashimi.R [NJ_output_dir Res_AA_Prediction.tsv WT_Exon_Map.tsv output_dir]

###########################################################################
#  Step 0: Load Packages and Step 10b Helper Functions --------------------
###########################################################################

helper <- file.path(Sys.getenv('NEOJUNCTION_DIR',file.path(Sys.getenv('WORKDIR',getwd()),'1_Neojunction_Calling')),'10b_NJ_depth.R')
if(!file.exists(helper)) stop('Cannot find the pipeline NJ depth helpers: ',helper)
source(helper) # Defines helpers only; run_NJ is not executed when sourced.
suppressPackageStartupMessages({library(tidyverse);library(scales);library(patchwork);library(zoo)})

###########################################################################
#  Step 1: Load Step 11 Amino-Acid Annotations and WT Exon Models ---------
###########################################################################

read_NJ_annotations <- function(path) {
  columns <- names(fread(path,nrows=0L))
  required <- c('junc.id','enst.model','type','fs','sc','note')
  if(!all(required %chin% columns)) stop('Step 11 result lacks NJ annotation columns')
  x <- fread(path,select=intersect(c(required,'symbol','check','coord_check','ln.wt','event_type'),columns))
  if('event_type' %chin% names(x)) x <- x[event_type=='NJ']
  if(nrow(x)) x[,event_id:=parse_NJ(junc.id)$event_id] else x[,event_id:=character()]
  for(col in c('symbol','check','coord_check')) if(!col %chin% names(x)) x[,(col):=NA_character_]
  if(!'ln.wt' %chin% names(x)) x[,ln.wt:=NA_real_]
  unique(x)
}

# Load the WT exon coordinates for each event/transcript model.
read_WT_models <- function(path) {
  w <- fread(path)
  required <- c('junc.id','enst.model','exon_idx','seqnames','start','end','strand')
  if(!all(required %chin% names(w))) stop('WT exon map lacks required coordinates; rerun the updated Step 11')
  if('event_type' %chin% names(w)) w <- w[event_type=='NJ']
  if(nrow(w)) w[,event_id:=parse_NJ(junc.id)$event_id] else w[,event_id:=character()]
  if(anyNA(w[,..required]) || any(w$start<1 | w$start>w$end) || any(!w$strand %chin% c('+','-')))
    stop('Invalid WT exon coordinates')
  w[,Chr:=normal_chr(seqnames)]
  unique(w)
}

###########################################################################
#  Step 2: Select the Matching Step 11 Transcript Model -------------------
###########################################################################

choose_NJ_annotation <- function(e,annotations,models) {
  rows <- annotations[event_id==e$event_id]
  if(!nrow(rows)) return(list(status='no_Step11_annotation'))
  available <- unique(models[event_id==e$event_id,enst.model])
  rows <- rows[enst.model %chin% available]
  if(!nrow(rows)) return(list(status='no_matching_Step11_WT_model'))
  # Exclude models with conflicting type, frameshift or stop-codon annotations.
  conflicts <- rows[,.(n=uniqueN(paste(type,fs,sc,note,sep='|'))),by=enst.model][n>1L,enst.model]
  rows <- rows[!enst.model %chin% conflicts]
  if(!nrow(rows)) return(list(status='ambiguous_Step11_annotation'))
  # Rank by WT and coordinate checks, cached model match and WT protein length.
  rows[,`:=`(valid_WT=check %chin% 'pass',valid_coords=coord_check %chin% 'pass',
    cached_model=sub('\\.[0-9]+$','',enst.model)==sub('\\.[0-9]+$','',e$display_ENST),
    protein_length=ifelse(is.finite(ln.wt),ln.wt,-1))]
  rows[is.na(cached_model),cached_model:=FALSE]
  setorder(rows,-valid_WT,-valid_coords,-cached_model,-protein_length,enst.model)
  # Validate chromosome, strand, locus span and exon ordering before use.
  for(i in seq_len(nrow(rows))) {
    a <- rows[i]
    m <- models[event_id==e$event_id & enst.model==a$enst.model]
    if(uniqueN(m$Chr)!=1L || uniqueN(m$strand)!=1L || m$Chr[1L]!=e$Chr || m$strand[1L]!=e$Strand ||
       min(m$start)>e$Start || max(m$end)<e$End+1L || anyDuplicated(m$exon_idx)) next
    setorder(m,exon_idx)
    if((e$Strand=='+' && any(diff(m$start)<0)) || (e$Strand=='-' && any(diff(m$start)>0))) next
    m[,exon:=paste0('E',exon_idx)]
    return(list(status='matched_Step11_model',annotation=a,model=m))
  }
  list(status='Step11_model_locus_mismatch')
}

###########################################################################
#  Step 3: Attach Annotations and Recalculate Coverage-Based JFs ----------
###########################################################################

prepare_NJ_sashimi <- function(d,selection) {
  # Use the matched WT model when available and retain annotation status.
  a <- if(selection$status=='matched_Step11_model') selection$annotation else NULL
  if(!is.null(a)) {
    d$model <- selection$model
    d$event$display_ENST <- a$enst.model
    if(!is.na(a$symbol) && nzchar(a$symbol)) d$event$display_gene <- a$symbol
  }
  m <- copy(d$metrics)
  m[,`:=`(Phase1_ENST=ENST,ENST=d$event$display_ENST,Gene=d$event$display_gene,
    annotation_status=selection$status,
    type=if(is.null(a)) 'NJ unclassified' else as.character(a$type),
    fs=if(is.null(a)) 'not assessed' else as.character(a$fs),
    sc=if(is.null(a)) 'not assessed' else as.character(a$sc),
    note=if(is.null(a)) selection$status else as.character(a$note),
    WT_check=if(is.null(a)) 'not assessed' else as.character(a$check))]
  # Recalculate the exon denominator from SAVED window coverage if Step 11
  # selected a different model. SJ counts/fractions and sample Judge stay unchanged.
  for(i in seq_len(nrow(m))) {
    sid <- m$sample[i];z <- NJ_exon_denominator(d$depth[sample==sid],d$model,d$event$Start,d$event$End)
    value <- if(is.finite(z$median) && z$median>0) m$junc_reads[i]/z$median*100 else NA_real_
    set(m,i,'junction_exon',z$exon);set(m,i,'denominator_source',z$source)
    set(m,i,'denominator_bp',z$bp);set(m,i,'cov_exon',z$median);set(m,i,'junc_frac_pct',value)
    set(m,i,'junc_frac_purity_corrected',if(is.finite(m$tumorPurity[i])) value/m$tumorPurity[i] else NA_real_)
  }
  d$metrics <- m;d
}

###########################################################################
#  Step 4: Load Cached Coverage and Generate Sashimi Report ---------------
###########################################################################

run_NJ_sashimi <- function(args) {
  # Resolve input and output paths ----------------------------------------
  if(!length(args)) {
    root <- Sys.getenv('STEP11_OUTPUT_DIR','results/phase1/sequence_prediction/NJ');nj <- Sys.getenv('NJ_OUTPUT_DIR',file.path(root,'NJ'))
    aa_dir <- Sys.getenv('STEP11_OUTPUT_DIR',root)
    aa <- NJ_result_file(aa_dir,'^Res_AA_Prediction_Confirmed\\.tsv$')
    args <- c(nj,aa,file.path(aa_dir,paste0('WT_Exon_Map.tsv')),file.path(nj,'sashimi'))
  }
  if(length(args)!=4L) stop('Usage: Rscript 11c_NJ_sashimi.R NJ_dir Res_AA_Prediction.tsv WT_Exon_Map.tsv output_dir')
  if(!all(file.exists(args[2:3]))) stop('Matching Step 11 AA results and WT exon map are required')
  events <- fread(file.path(args[1],'NJ_events.tsv'));matrix <- read_NJ_matrix(file.path(args[1],'NJ_matrix.tsv'),TRUE)
  if(!setequal(events$event_id,matrix$event_id)) stop('NJ event/matrix rows differ')
  annotations <- read_NJ_annotations(args[2]);models <- read_WT_models(args[3])
  # Configure the number of events and samples per PDF page ---------------
  limit <- as.integer(Sys.getenv('NJ_PLOT_LIMIT','0'));per_page <- as.integer(Sys.getenv('NJ_SAMPLES_PER_PAGE','12'))
  if(anyNA(c(limit,per_page)) || limit<0L || per_page<1L) stop('Invalid NJ plot limit/page size')
  if(limit>0L) events <- head(events,limit)
  n_samples <- ncol(matrix)-1L;dir.create(args[4],recursive=TRUE,showWarnings=FALSE)
  pdf(file.path(args[4],'NJ_sashimi.pdf'),width=12,height=3+min(n_samples,per_page)*2.5,onefile=TRUE,useDingbats=FALSE)
  on.exit(dev.off(),add=TRUE)
  if(!nrow(events)) {plot.new();text(.5,.5,'No final NJ events to plot.')}
  values <- list();page_number <- 0L
  for(i in seq_len(nrow(events))) {
    # Confirm that cached coverage and sample judgements match the final matrix.
    e <- events[i];cache <- file.path(args[1],'.depth',paste0(gsub('[^A-Za-z0-9_.-]','_',e$event_id),'.rds'))
    if(!file.exists(cache)) stop('Phase 1 coverage cache missing; run 10b first: ',e$event_id)
    d <- readRDS(cache)$data
    if(!identical(d$event$event_id,e$event_id)) stop('Wrong NJ coverage cache')
    if(!setequal(d$metrics$sample,setdiff(names(matrix),'event_id'))) stop('NJ sample set changed; rerun 10b')
    for(sid in d$metrics$sample) {
      if(!isTRUE(all.equal(d$metrics[sample==sid,judge],matrix[event_id==e$event_id][[sid]],check.attributes=FALSE,tolerance=0)))
        stop('NJ sample judgement changed; rerun 10b')
    }
    # Match the Step 11 transcript and plot passing samples first.
    choice <- choose_NJ_annotation(e,annotations,models);d <- prepare_NJ_sashimi(d,choice)
    ordered <- d$metrics[order(is.na(judge),-replace(judge,is.na(judge),-1)),sample]
    pages <- split(ordered,ceiling(seq_along(ordered)/per_page))
    for(ids in pages) {
      page_number <- page_number+1L;print(plot_NJ_sashimi(d,ids))
      v <- copy(d$metrics[sample %chin% ids]);v[,page:=page_number];values[[length(values)+1L]] <- v
    }
    cat('Plotted',i,'/',nrow(events),e$event_id,'model',d$event$display_ENST,'status',choice$status,'\n')
  }
  # Export the sample-level values used in the figures --------------------
  v <- if(length(values)) rbindlist(values) else data.table(event_id=character(),sample=character(),annotation_status=character())
  fwrite(v,file.path(args[4],'NJ_sashimi_values.tsv'),sep='\t',na='NA')
  cat('Saved annotated NJ sashimi only:',args[4],'\n')
}

###########################################################################
#  Step 5: Construct the IGV-Style Sashimi Plot ---------------------------
###########################################################################

# Sashimi drawing layers copied from the generic first Rmd chunk. No bars,
# cohort histograms, fraction plots or combined panels are built.
plot_NJ_sashimi <- function(d,selected_samples=d$samples$sample) {
  GENE <- d$event$display_gene;JUNCTION_ID <- d$event$event_id
  STRAND <- d$event$Strand;JUNC_LEFT <- d$event$Start;JUNC_RIGHT <- d$event$End
  sj_junc_start <- JUNC_LEFT+1L;sj_junc_end <- JUNC_RIGHT
  # Use final sample judgements for panel ordering and colour assignment.
  metrics <- d$metrics[match(selected_samples,sample)]
  groups <- ifelse(is.na(metrics$judge),'unassessed',ifelse(metrics$judge==1L,'affected','unaffected'))
  SAMPLES <- setNames(as.list(groups),selected_samples)
  aff_ids <- selected_samples[groups=='affected'];unaff_ids <- selected_samples[groups=='unaffected']
  unknown_ids <- selected_samples[groups=='unassessed'];sample_ids <- c(aff_ids,unaff_ids,unknown_ids)
  meta <- as_tibble(d$samples[,.(sampleId=sample,tumorPurity,cancerSubtype)]) %>%
    mutate(subtype_short=case_when(
      str_detect(cancerSubtype,'ER-positive.*Her2-negative|ER-positive.*HER2-negative') ~ 'ER+/HER2-',
      str_detect(cancerSubtype,'ER-positive.*Her2-positive|ER-positive.*HER2-positive') ~ 'ER+/HER2+',
      str_detect(cancerSubtype,'triple negative|Triple negative') ~ 'TNBC',
      str_detect(cancerSubtype,'ER-negative.*Her2-positive|ER-negative.*HER2-positive') ~ 'ER-/HER2+',
      is.na(cancerSubtype) ~ 'Unknown',TRUE ~ cancerSubtype))
  # Prepare transcript exon labels and 15-base rolling-mean coverage.
  model <- if(nrow(d$model)) as_tibble(d$model[,.(exon,start,end)]) else tibble(exon=character(),start=integer(),end=integer())
  exon_df <- tidyr::crossing(sample=sample_ids,model)
  depth_df <- as_tibble(d$depth[sample %chin% selected_samples]) %>%
    group_by(sample) %>% arrange(pos,.by_group=TRUE) %>%
    mutate(depth_s=if(n()>=15L) zoo::rollmean(depth,k=15,fill=NA,align='center') else as.numeric(depth)) %>% ungroup()
  junc_frac <- as_tibble(metrics)
  a <- metrics[1L]
  sub_line <- paste0(JUNCTION_ID,'  |  ',gsub('\\.',' ',a$type),' . ',a$fs,' . sc=',a$sc,
    '  |  note: ',a$note,'  |  ENST: ',a$ENST,'  |  WT check: ',a$WT_check)
  read_sj_file <- function(sid,x_lo=-Inf,x_hi=Inf) {
    as_tibble(d$sj[[sid]]) %>% filter(intron_start>=x_lo,intron_end<=x_hi)
  }
# Set the genomic orientation and plot window -----------------------------
# Genomic coordinates increase from left to right on both strands.
x_lo <- min(depth_df$pos); x_hi <- max(depth_df$pos)

# Exons that overlap the actual coverage window. These labels are drawn
# directly over the coverage peaks, so no separate gene-model track is needed.
sashimi_exons <- exon_df %>%
  filter(sample==sample_ids[1]) %>%
  distinct(exon,start,end) %>%
  filter(end >= x_lo, start <= x_hi) %>%
  mutate(visible_start=pmax(start,x_lo),
         visible_end=pmin(end,x_hi),
         label_x=(visible_start+visible_end)/2) %>%
  arrange(start) %>%
  mutate(label_rank=row_number(),
         label_y_mult=if_else(label_rank %% 2L == 0L,1.11,1.02))

exon_label_size  <- ifelse(nrow(sashimi_exons)>12,2.0,2.8)
exon_label_angle <- ifelse(nrow(sashimi_exons)>12,45,0)

# Build individual sample coverage panels ---------------------------------
build_sashimi <- function(sid, show_x=FALSE) {
  d   <- filter(depth_df, sample==sid)
  pur <- meta$tumorPurity[meta$sampleId==sid]
  grp <- SAMPLES[[sid]]
  # Plotting-only group colours; analytical values and arc data are unchanged.
  col <- ifelse(grp=="affected", "#B2182B", ifelse(grp=="unaffected","#2166AC","grey50"))
  d <- d %>% mutate(sample_group=factor(grp,levels=c("affected","unaffected","unassessed")))
  jfrac_sj <- filter(junc_frac, sample==sid)$junc_frac_sj
  
  sc_max <- max(d$depth_s, na.rm=TRUE)
  if (!is.finite(sc_max)||sc_max==0) sc_max <- max(d$depth, na.rm=TRUE)
  if (!is.finite(sc_max)||sc_max==0) sc_max <- 1
  
  # Build junction arcs ---------------------------------------------------
  # Select the target junction and up to seven local junctions by read count.
  arcs <- tibble()
  sj_win <- read_sj_file(sid, x_lo=x_lo, x_hi=x_hi)
  
  if (!is.null(sj_win) && nrow(sj_win)>0) {
    sj_nj <- sj_win %>%
      filter(intron_start==sj_junc_start, intron_end==sj_junc_end, uniq_reads>0)
    sj_cj <- sj_win %>%
      filter(!(intron_start==sj_junc_start & intron_end==sj_junc_end), uniq_reads>0) %>%
      arrange(desc(uniq_reads)) %>% slice_head(n=7)
    
    sj_plot <- bind_rows(sj_nj, sj_cj)
    max_cj_reads <- if (nrow(sj_cj)>0) max(sj_cj$uniq_reads) else 1L
    
    if (nrow(sj_plot)>0) {
      arcs <- map_dfr(seq_len(nrow(sj_plot)), function(i) {
        row   <- sj_plot[i,]
        x_l   <- row$intron_start
        x_r   <- row$intron_end
        reads <- row$uniq_reads
        is_nj <- (x_l==sj_junc_start & x_r==sj_junc_end)
        arc_h <- if (is_nj) sc_max*0.65 else sc_max*0.50*sqrt(reads/max_cj_reads)
        t_seq <- seq(0,1,length.out=120)
        tibble(x=seq(x_l,x_r,length.out=120), y=arc_h*sin(pi*t_seq),
               reads=reads, is_nj=is_nj, junc=paste0(x_l,"-",x_r),
               mid_x=(x_l+x_r)/2, lab_y=arc_h*1.08)
      }) %>% filter(is.finite(y), y>=0)
    }
  }
  
  # Draw the coverage track and highlight the candidate junction interval.
  p <- ggplot() +
    annotate("rect", xmin=JUNC_LEFT, xmax=JUNC_RIGHT,
             ymin=0, ymax=Inf, fill="#F5C4B3", alpha=0.20) +
    geom_area(data=d, aes(x=pos,y=depth_s,fill=sample_group),
              alpha=0.55, colour=NA, na.rm=TRUE, show.legend=TRUE) +
    geom_line(data=d, aes(x=pos,y=depth_s), colour=col, linewidth=0.35, na.rm=TRUE)
  
  if (nrow(arcs)>0) {
    cj_a <- filter(arcs,!is_nj); nj_a <- filter(arcs,is_nj)
    if (nrow(cj_a)>0) {
      p <- p +
        geom_line(data=cj_a, aes(x=x,y=y,group=junc),
                  colour="grey55", linewidth=0.9, alpha=0.75, lineend="round") +
        geom_text(data=distinct(cj_a,junc,mid_x,lab_y,reads),
                  aes(x=mid_x,y=lab_y,label=paste0(reads,"r")),
                  size=2.2, colour="grey40")
    }
    if (nrow(nj_a)>0) {
      p <- p +
        geom_line(data=nj_a, aes(x=x,y=y,group=junc),
                  colour="white", linewidth=3.5, alpha=1.0, lineend="round") +
        geom_line(data=nj_a, aes(x=x,y=y,group=junc),
                  colour=col, linewidth=2.0, alpha=1.0, lineend="round") +
        geom_text(data=distinct(nj_a,junc,mid_x,lab_y,reads),
                  aes(x=mid_x,y=lab_y,
                      label=paste0(reads,"r (",round(jfrac_sj,1),"%) NJ")),
                  size=2.8, colour=col, fontface="bold")
    }
  }
  
  p +
    # Label every exon peak directly in the coverage panel.
    geom_label(data=sashimi_exons,
               aes(x=label_x,y=sc_max*label_y_mult,label=exon),
               inherit.aes=FALSE, size=exon_label_size, angle=exon_label_angle,
               fontface="bold", colour="grey20", fill="white",
               label.size=0.20, label.padding=unit(0.10,"lines")) +
    geom_vline(xintercept=c(JUNC_LEFT,JUNC_RIGHT),
               colour="#E24B4A", linetype="dashed", linewidth=0.5, alpha=0.75) +
    annotate("text",
             x=x_lo+(x_hi-x_lo)*0.02, y=sc_max*0.88,
             label=paste0(sid,"  p=",pur,"  ",
                          meta$subtype_short[match(sid,meta$sampleId)],
                          "  [",ifelse(grp=="unassessed","not assessed",ifelse(grp=="affected","junction+","junction-")),"]"),
             hjust=0, size=2.8, colour=col) +
    # Standard genomic orientation: low coord LEFT, high coord RIGHT for all strands
    scale_x_continuous(limits=c(x_lo,x_hi),
                       labels=label_number(big.mark=","),
                       breaks=pretty_breaks(5)) +
    scale_fill_manual(
      name=NULL,
      values=c("affected"="#B2182B","unaffected"="#2166AC","unassessed"="grey50"),
      labels=function(x) c("affected"="Affected samples",
               "unaffected"="Unaffected samples","unassessed"="Not assessed")[x],
      breaks=c("affected","unaffected",if(length(unknown_ids)) "unassessed"),
      drop=FALSE,
      guide=guide_legend(override.aes=list(alpha=0.75,colour=NA),nrow=1)
    ) +
    scale_y_continuous(labels=label_number(scale_cut=cut_short_scale()),
                       expand=expansion(mult=c(0,0.40))) +
    labs(x=if(show_x) paste0("Genomic position (chr",
                              str_extract(JUNCTION_ID,"(?<=chr)[^:]+"),")") else NULL,
         y=paste0("Depth\n",sid)) +
    theme_bw(base_size=10) +
    theme(panel.grid.minor=element_blank(),
          axis.text.x=if(show_x) element_text(size=8) else element_blank(),
          axis.ticks.x=if(show_x) element_line() else element_blank(),
          legend.position="top", legend.justification="left",
          legend.direction="horizontal",
          legend.text=element_text(size=8),
          legend.key.width=unit(0.55,"cm"),
          legend.key.height=unit(0.35,"cm"),
          plot.margin=margin(2,6,1,6))
}

# Combine sample panels and add matched transcript annotations ------------
sashimi_panels <- map2(sample_ids,seq_along(sample_ids),
                       ~build_sashimi(.x,show_x=.y==length(sample_ids)))
p_sashimi <- (wrap_plots(
  sashimi_panels,
  ncol=1, heights=rep(1.8,length(sample_ids))) +
  plot_layout(guides="collect") +
  plot_annotation(
    title    = paste(GENE,"-- IGV-style sashimi (coverage + junction arcs)"),
    subtitle = paste0(sub_line,
                      "\nColoured arc = NJ (novel)  |  Grey arcs = top 7 canonical/other junctions"),
    theme=theme(plot.title=element_text(face="bold",size=12),
                plot.subtitle=element_text(colour="grey40",size=8)))) &
  theme(legend.position="top",legend.justification="left")


  p_sashimi
}

###########################################################################
#  Step 6: Execute Step 11c -----------------------------------------------
###########################################################################

if(sys.nframe()==0L) run_NJ_sashimi(commandArgs(TRUE))
