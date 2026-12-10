#!/usr/bin/env Rscript
# Title: "Step 8: SJ Overlap Table GTEx"
# Gaurav Raichand | The Institute of Cancer Research
# Match cohort junctions to the GTEx GCT and filter by normal-tissue prevalence.

suppressPackageStartupMessages(library(data.table))

#--------------------
# Step 0: Environment variables
#--------------------

directory_05 <- Sys.getenv("STEP05_OUTPUT_DIR")
directory_out <- Sys.getenv("STEP08_OUTPUT_DIR")
gct_file <- Sys.getenv("GTEX_JUNCTION_FILE")
gct_reader <- file.path(Sys.getenv("WORKDIR"), "scripts", "read_gtex_junctions.py")
cutoff <- as.numeric(Sys.getenv("MAX_GTEX_FREQUENCY", "0.01"))
if (!is.finite(cutoff) || cutoff <= 0 || cutoff > 1) stop("Invalid MAX_GTEX_FREQUENCY")

#--------------------
# Step 1: Load Step 5 junction lists
#--------------------

read_junctions <- function(path) {
  junctions <- unique(fread(path, select = "junc.id", colClasses = "character"))
  if (anyNA(junctions$junc.id) ||
      any(!grepl("^[^:]+:[+-]:[0-9]+-[0-9]+$", junctions$junc.id))) {
    stop("Invalid junction IDs in ", path)
  }
  junctions[, c("chr", "strand", "span") := tstrsplit(junc.id, ":", fixed = TRUE)]
  junctions[, c("start", "end") := tstrsplit(span, "-", fixed = TRUE, type.convert = TRUE)]
  junctions
}

path_annot <- file.path(directory_05, "SJ_List_Filtered_by_GTF_ProteinCoding_ExpressedTranscripts.tsv")
path_nonannot <- file.path(directory_05, "SJ_List_NonAnnotated_Candidates_Protein_Coding.tsv")
dataframe_sj.annot <- read_junctions(path_annot)
dataframe_sj.nonannot <- read_junctions(path_nonannot)
if (!nrow(dataframe_sj.nonannot)) stop("Step 08 has no candidate junctions to screen")

#--------------------
# Step 2: Build overlap table
#--------------------

# Keep the first overlapping annotated junction per candidate, as before.
junc.id.overlap <- rep(NA_character_, nrow(dataframe_sj.nonannot))
for (i in seq_len(nrow(dataframe_sj.nonannot))) {
  overlaps <- dataframe_sj.annot$chr == dataframe_sj.nonannot$chr[i] &
              dataframe_sj.annot$strand == dataframe_sj.nonannot$strand[i] &
              dataframe_sj.annot$start < dataframe_sj.nonannot$end[i] &
              dataframe_sj.nonannot$start[i] < dataframe_sj.annot$end
  junc.id.overlap[i] <- dataframe_sj.annot$junc.id[which(overlaps)[1L]]
}
dataframe_overlap.table <- data.table(junc.id = dataframe_sj.nonannot$junc.id,
                                     junc.id.overlap = junc.id.overlap)

#--------------------
# Steps 3–5: Read GTEx counts, filter and export
#--------------------

# Stage the outputs together so a failed GCT read cannot publish a partial table.
stage <- tempfile(".gtex08-", tmpdir = directory_out)
dir.create(stage)
tryCatch({
  # Step 3: Stream measured counts and convert GCT IDs to JuGNu coordinates.
  pair_file <- file.path(stage, "pairs.tsv")
  fwrite(dataframe_overlap.table, pair_file, sep = "\t", na = "NA")
  if (system2("python3", shQuote(c(gct_reader, gct_file, pair_file, stage))) != 0L) {
    stop("GTEx read count extraction failed")
  }
  support_file <- "GTEx_Junction_Support.tsv"
  support <- fread(file.path(stage, support_file), na.strings = "NA")

  # Step 4: Remove candidates or their comparators above the prevalence cutoff.
  common <- support[!is.na(read_prevalence) & read_prevalence > cutoff, junc.id]
  dataframe_overlap.table[, candidate_common := junc.id %chin% common]
  dataframe_overlap.table[, comparator_common := junc.id.overlap %chin% common]
  retained <- dataframe_overlap.table[!candidate_common & !comparator_common,
                                       .(junc.id, junc.id.overlap)]
  audit <- merge(dataframe_overlap.table,
                 support[, .(junc.id, gtex_id, gtex_status, gtex_samples,
                             samples_with_reads, read_prevalence)],
                 by = "junc.id", sort = FALSE)
  comparator <- match(audit$junc.id.overlap, support$junc.id)
  audit[, comparator_gtex_status := support$gtex_status[comparator]]
  audit[, comparator_read_prevalence := support$read_prevalence[comparator]]
  audit[, retained_step08 := !candidate_common & !comparator_common]

  # Step 5: Export the overlap table, real read counts and match audit.
  fwrite(audit, file.path(stage, "GTEx_Step08_Audit.tsv"), sep = "\t", na = "NA")
  fwrite(retained, file.path(stage, "GTEx_SJ_Overlap_Table.tsv"), sep = "\t", na = "NA")
  for (filename in c("GTEx_Junction_Read_Counts.tsv", support_file, "GTEx_Step08_Audit.tsv",
                     "GTEx_SJ_Overlap_Table.tsv")) {
    if (!file.rename(file.path(stage, filename), file.path(directory_out, filename))) {
      stop("Could not write Step 08 output: ", filename)
    }
  }

  message("[GTEx] Step 08 retained ", nrow(retained), " / ", nrow(dataframe_overlap.table),
          " unique candidates. Direct common matches: ", sum(audit$candidate_common),
          "; common comparator matches: ", sum(audit$comparator_common),
          "; candidate IDs absent from matrix: ", sum(audit$gtex_status == "not_in_matrix"))
}, finally = unlink(stage, recursive = TRUE))
