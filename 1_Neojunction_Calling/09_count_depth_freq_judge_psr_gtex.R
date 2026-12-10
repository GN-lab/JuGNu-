#!/usr/bin/env Rscript
# Title: "Step 9: Count, Depth, Frequency, and Judgement for GTEx"
# Gaurav Raichand | The Institute of Cancer Research
# Calculate the positive sample rate (PSR) from the measured GTEx counts.

###########################################################################
# Step 0: Load packages and data
###########################################################################

suppressPackageStartupMessages(library(data.table))

directory_07 <- Sys.getenv("STEP07_OUTPUT_DIR")
directory_08 <- Sys.getenv("STEP08_OUTPUT_DIR")
directory_out <- Sys.getenv("STEP09_OUTPUT_DIR")
cutoff <- as.numeric(Sys.getenv("MAX_GTEX_FREQUENCY", "0.01"))
if (!is.finite(cutoff) || cutoff <= 0 || cutoff > 1) stop("Invalid MAX_GTEX_FREQUENCY")

read_table <- function(directory, filename) {
  fread(file.path(directory, filename),
        colClasses = list(character = "junc.id"), na.strings = "NA")
}

cohort_psr <- read_table(directory_07, "PSR_Table.tsv")
overlap_table <- read_table(directory_08, "GTEx_SJ_Overlap_Table.tsv")
gtex_support <- read_table(directory_08, "GTEx_Junction_Support.tsv")
gtex_counts <- read_table(directory_08, "GTEx_Junction_Read_Counts.tsv")
if (anyDuplicated(cohort_psr$junc.id) || anyDuplicated(overlap_table$junc.id) ||
    anyDuplicated(gtex_support$junc.id) || anyDuplicated(gtex_counts$junc.id)) {
  stop("Unexpected duplicate GTEx or cohort junction IDs")
}

###########################################################################
# Step 1: Select the candidates that passed the cohort filter
###########################################################################

overlap_table <- overlap_table[junc.id %chin% cohort_psr$junc.id]
n_samples <- ncol(gtex_counts) - 1L
observed <- gtex_support[gtex_status == "observed", junc.id]
if (n_samples < 1L || anyNA(gtex_support$gtex_samples) ||
    any(gtex_support$gtex_samples != n_samples) ||
    any(!gtex_support$gtex_status %chin% c("observed", "not_in_matrix")) ||
    !setequal(observed, gtex_counts$junc.id) ||
    !all(na.omit(c(overlap_table$junc.id, overlap_table$junc.id.overlap)) %chin% gtex_support$junc.id)) {
  stop("Inconsistent Step 08 GTEx counts and support files; rerun Step 08")
}

###########################################################################
# Step 2: Calculate count, depth, frequency and judgement
###########################################################################

read_counts <- as.matrix(gtex_counts[, -"junc.id"])
if (!is.numeric(read_counts) || anyNA(read_counts) ||
    any(read_counts < 0) || any(read_counts != trunc(read_counts))) {
  stop("Invalid GTEx read counts")
}

candidate_row <- match(overlap_table$junc.id, gtex_counts$junc.id)
comparator_row <- match(overlap_table$junc.id.overlap, gtex_counts$junc.id)
positive_samples <- rep(NA_integer_, nrow(overlap_table))

for (i in seq_len(nrow(overlap_table))) {
  if (is.na(candidate_row[i])) next

  count <- read_counts[candidate_row[i], ]
  depth <- count
  if (!is.na(comparator_row[i])) {
    depth <- count + read_counts[comparator_row[i], ]
  }
  has_support <- count >= 2L & depth >= 10L
  freq <- round(count[has_support] / depth[has_support], 4)
  positive_samples[i] <- sum(freq >= 0.01)
}

###########################################################################
# Step 3: Calculate PSR and apply the GTEx filter
###########################################################################

# Keep missing records eligible and report their PSR as NA.
judge.all <- data.table(
  junc.id = overlap_table$junc.id,
  gtex_samples = rep.int(n_samples, nrow(overlap_table)),
  gtex_positive_samples = positive_samples,
  min = round(positive_samples / n_samples, 4),
  gtex_status = ifelse(is.na(candidate_row), "not_in_matrix", "observed"),
  comparator_gtex_status = ifelse(is.na(overlap_table$junc.id.overlap), "no_comparator",
                                 ifelse(is.na(comparator_row), "not_in_matrix", "observed"))
)
judge.pass <- judge.all[is.na(min) | min < cutoff]

###########################################################################
# Step 4: Write outputs for Step 10
###########################################################################

fwrite(judge.all, file.path(directory_out, "PSR_ALL_GTEx.tsv"), sep = "\t", na = "NA")
fwrite(judge.pass, file.path(directory_out, "PSR_Retained_Passed_GTEx.tsv"), sep = "\t", na = "NA")
fwrite(overlap_table[junc.id %chin% judge.pass$junc.id],
       file.path(directory_out, "OverlapTable_Retained_Passed_GTEx.tsv"), sep = "\t", na = "NA")
message("[GTEx] Step 09 retained ", nrow(judge.pass), " / ", nrow(overlap_table),
        " Step 07 candidates surviving Step 08.",
        " Retained with no GTEx matrix record: ", sum(judge.pass$gtex_status == "not_in_matrix"))
