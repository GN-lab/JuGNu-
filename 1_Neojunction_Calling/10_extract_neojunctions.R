#!/usr/bin/env Rscript
# Title: "Step 10 Extract Neojunctions"
# September 27, 2025 | Gaurav Raichand | The Institute of Cancer Research

# Purpose: Extract Neojunctions by filtering with GTEx junctions that have a PSR 
#          of < 0.01 (list derived from Step 09)

###########################################################################
#  Step 0: Load Packages and Data -----------------------------------------
###########################################################################

rm(list = ls(all.names = TRUE))

library(dplyr)
library(tidyverse)
library(readxl)
library(ggsci)
library(data.table)  # For faster reading

# Establish Directories ---------------------------------------------------

directory_external   <- Sys.getenv("META_FILES_PATH")
directory_out.step07 <- Sys.getenv("STEP07_OUTPUT_DIR")
directory_out.step09 <- Sys.getenv("STEP09_OUTPUT_DIR")
directory_out.step10 <- Sys.getenv("STEP10_OUTPUT_DIR")

###########################################################################
#  Step 1: Load Files from Configured Result Directories -----------------
###########################################################################

print("Loading input files...")

# Step 7 PSR Table
# Keep junction IDs as text even when no junction meets the cohort minimum.
id_class <- list(character = "junc.id")
setwd(directory_out.step07)
psr_files_cohort <- list.files(pattern = "^PSR_Table\\.tsv$")
if (length(psr_files_cohort) == 0) stop("No PSR_Table_*.tsv found in STEP07_OUTPUT_DIR")
latest_psr_cohort <- sort(psr_files_cohort)[length(psr_files_cohort)]
dataframe_psr.cohort <- fread(latest_psr_cohort, na = c("", "NA"), colClasses = id_class)

# Step 9 GTEx PSR Table
setwd(directory_out.step09)
psr_files_gtex <- list.files(pattern = "^PSR_Retained_Passed_GTEx\\.tsv$")
if (length(psr_files_gtex) == 0) stop("No PSR_Retained_Passed_GTEx_*.tsv found in STEP09_OUTPUT_DIR")
latest_psr_gtex <- sort(psr_files_gtex)[length(psr_files_gtex)]
dataframe_psr.gtex <- fread(latest_psr_gtex, na = c("", "NA"),
                           colClasses = list(character = "junc.id", numeric = "min"))

# Step 7 Count/Depth/Freq/Judge Tables
setwd(directory_out.step07)
# Read the fixed-name matrices belonging to these configured results.
matching_matrix <- function(prefix) {
  path <- file.path(directory_out.step07,paste0(prefix,".tsv"))
  if(!file.exists(path)) stop("Missing matching Step 07 matrix: ",path)
  path
}
count_file <- matching_matrix("Count_Table_Retained_and_Passed_Junctions")
depth_file <- matching_matrix("Depth_Table_Retained_and_Passed_Junctions")
freq_file <- matching_matrix("Freq_Table_Retained_and_Passed_Junctions")
judge_file <- matching_matrix("Judgement_Table_Retained_and_Passed_Junctions")

dataframe_count <- fread(count_file, na = c("", "NA"), colClasses = id_class)
dataframe_depth <- fread(depth_file, na = c("", "NA"), colClasses = id_class)
dataframe_freq  <- fread(freq_file,  na = c("", "NA"), colClasses = id_class)
dataframe_judge <- fread(judge_file, na = c("", "NA"), colClasses = id_class)

###########################################################################
#  Step 2: Filter for Neojunctions: PSR -----------------------------------
###########################################################################

print("Filtering for Neojunctions based on PSR criteria...")

dataframe_psr.neo <- right_join(
  dataframe_psr.cohort %>% rename(max.cohort = max),
  dataframe_psr.gtex %>% rename(min.gtex = min),
  by = "junc.id"
)

setwd(directory_out.step10)

filename_psr.p1 <- "PSR_Neojunctions.tsv"
fwrite(dataframe_psr.neo, filename_psr.p1, sep = "\t", na = "NA", col.names = TRUE, quote = FALSE)

###########################################################################
#  Step 3: Filter for Neojunctions: Count, Depth, Freq, Judge -------------
###########################################################################

print("Extracting Neojunctions from Count, Depth, Freq, and Judge tables...")

list_tables <- list(
  dataframe_count,
  dataframe_depth,
  dataframe_freq,
  dataframe_judge
)
list_filenames <- list(
  "Count_Neojunctions.tsv",
  "Depth_Neojunctions.tsv",
  "Freq_Neojunctions.tsv",
  "Judge_Neojunctions.tsv"
)

for (i in seq_along(list_tables)) {
  df_i <- list_tables[[i]] %>% semi_join(dataframe_psr.neo, by = "junc.id")
  fwrite(df_i, list_filenames[[i]], sep = "\t", na = "NA", col.names = TRUE, quote = FALSE)
}

print("Neojunction extraction complete.")
