#!/usr/bin/env Rscript
# Title: "Step 12: Generate AA n-mers from Predicted AA Sequences"
# December 04, 2025 | Gaurav Raichand | The Institute of Cancer Research

# Purpose: The previous step generated all of the predicted amino acid sequences that would be generated
#          from the neojunctions. This step will generate all of the predicted n-mers (from 8-mers to 11-mers),
#          and return only the n-mers that cannot be generated in the respective WT amino acid sequence.

###########################################################################
#  Step 0: Load Packages and Data -----------------------------------------
###########################################################################

rm(list = ls(all.names = TRUE))
library(tidyverse)
library(foreach)
library(doParallel)
library(data.table)
library(stringr)  # For str_pad in flank padding (if needed elsewhere; otherwise optional)
library(tibble)

# Establish Directories ---------------------------------------------------
directory_00 <- Sys.getenv("META_FILES_PATH")
directory_01 <- Sys.getenv("STEP01_OUTPUT_DIR")
directory_11 <- Sys.getenv("STEP11_OUTPUT_DIR")
directory_12 <- Sys.getenv("STEP12_OUTPUT_DIR")

# Load Files --------------------------------------------------------------

# From External: TPM Values (cohort transcript TPM matrix)
setwd(directory_00)
filename_tpm = Sys.getenv("TPM_FILE")
# Specify col_types to suppress parsing warnings (adjust based on your data; this assumes 'tx' is character and others are double)
tpm = read_tsv(filename_tpm, na = c("", "NA"), col_types = cols(tx = col_character(), gene_id = col_character(), .default = col_double()))

# Inspect for initial duplicates (for debugging; remove once fixed)
duplicated_cols <- colnames(tpm)[duplicated(colnames(tpm))]
if (length(duplicated_cols) > 0) {
  print("Initial duplicates found:")
  print(duplicated_cols)
}

# Ensure unique column names to avoid filter error
colnames(tpm) <- make.unique(colnames(tpm))

# Rename 'tx' to 'enst' (original expects 'enst')—check if 'tx' exists first
if ("tx" %in% colnames(tpm)) {
  tpm <- tpm %>% rename(enst = tx)
} else {
  warning("'tx' column not found—check your TPM file headers.")
}

# From TPM header: Get ACTUAL sample names
tpm_colnames <- setdiff(colnames(tpm), c("enst", "gene_id"))  # Skip 'tx' and 'gene_id' columns
message("[INFO] Found ", length(tpm_colnames), " samples in TPM matrix")
message("[INFO] First 5 samples: ", paste(head(tpm_colnames, 5), collapse = ", "))

# Create cohort dataframe from TPM samples
cohort <- data.frame(case = tpm_colnames)
message("[INFO] Using ", nrow(cohort), " samples from TPM file")
  
# From Step 11: List of Predicted AA Sequences
setwd(directory_11)
filename_aa = list.files(pattern = "^Res_AA_Prediction_Confirmed\\.tsv$") %>% sort(decreasing = TRUE) %>% .[1]
aa = read_tsv(filename_aa, na = c("", "NA"), col_types=cols(
  ln.wt=col_double(),ln.alt=col_double(),ln.diff=col_double(),.default=col_character()))
read_nmers <- function(path, ...) read_tsv(path, ..., col_types=cols(
  ln.wt=col_double(),ln.alt=col_double(),ln.diff=col_double(),.default=col_guess()))

###########################################################################
#  Step 1: Edit the TPM dataframe -----------------------------------------
###########################################################################

# The following steps are taken from Step 3 (03_tpm_filter_10.R)
# For greater detail on each step, refer to that step.

# Numeric sample columns only; keep full sample names and match by ENST base.
# No expression threshold is applied here. Step 3 owns the expression filter.
tpm_values <- as.matrix(tpm[, tpm_colnames, drop=FALSE])
storage.mode(tpm_values) <- "double"
tpm.edit <- tibble(enst.1=sub("\\.[0-9]+$","",tpm$enst),
  TPM=apply(tpm_values,1L,median,na.rm=TRUE)) %>%
  group_by(enst.1) %>% summarise(TPM=max(TPM,na.rm=TRUE),.groups="drop")

###########################################################################
#  Step 2: Edit and Filter AA Sequences -----------------------------------
###########################################################################

# Remove NA sequences or any sequences that do not start with a start codon (M)

aa_valid = aa %>% 
  dplyr::select(junc.id, symbol, enst, enst.model, aa.change, aa.seq.wt, aa.seq.alt, ln.wt, ln.alt, ln.diff, fs, sc, type) %>% 
  dplyr::filter(!is.na(aa.seq.wt) & !is.na(aa.seq.alt)) %>%              # Remove any sequences with NA in either the WT or Mut variants
  dplyr::filter(aa.seq.wt != aa.seq.alt) %>%                             # Ensure that the WT and Mut variants are not the same
  dplyr::filter(grepl("^M", aa.seq.wt) & grepl("^M", aa.seq.alt)) %>%    # Ensure that both AA sequences start with M
  mutate(aa.seq.alt = gsub("\\*.*", "*", aa.seq.alt))                    # Remove the first stop codon (*) and any amino acids following it


# aa %>% dim() %>% print()       --> 467  17
# aa_valid %>% dim() %>% print() --> 390  12

aa_valid <- aa_valid %>% mutate(event_type = "NJ", event_id = paste0("NJ|", junc.id), normal_filter_status="passed_Step10_GTEx_filter")

# Add the TPM values as the final column
aa_valid = aa_valid %>% 
  mutate(enst_lookup=sub("\\.[0-9]+$","",enst.model)) %>%
  left_join(tpm.edit, by = c("enst_lookup" = "enst.1")) %>% select(-enst_lookup)

# Turn all NA values under TPM into blanks
aa_valid$TPM[is.na(aa_valid$TPM)] = ""

# Preserve every event/model association, even when two proteins are identical.
aa_valid.1 <- distinct(aa_valid)
 
# ###########################################################################
# #  Step 3: Edit the AA sequences to only Include 8-11 mers ----------------
# ###########################################################################
# # Generate list of n-mers for MUTANT peptides (aa.seq.alt)
# setwd(directory_12)
# for (h in 8:11){
#   summary_nmer_h = NULL
#   for (i in 1:nrow(aa_valid.1)){
#     aa_i = aa_valid.1 %>% dplyr::slice(i)
#     aa_sequence = aa_valid.1 %>% dplyr::slice(i) %>% pull(aa.seq.alt)
#     
#     # Iterate through the entire length of the peptide
#     for (j in 1:nchar(aa_sequence)){
#       print(paste(h, round((i/nrow(aa_valid.1)*100), digits = 2), round((j/nchar(aa_sequence)*100), digits = 2)))
#       
#       # Generate the n-mer and their flanks
#       nmer_h = substr(aa_sequence, start = j, stop = j+h-1)
#       flank_10n = substr(aa_sequence, start = j-10, stop = j-1)
#       flank_10c = substr(aa_sequence, start = j+h, stop = j+h+10-1)
#       flank_30n = substr(aa_sequence, start = j-30, stop = j-1)
#       flank_30c = substr(aa_sequence, start = j+h, stop = j+h+30-1)
#       
#       append_row = aa_i %>% 
#         mutate(n_flank = flank_30n) %>%
#         mutate(n_mer = nmer_h) %>%
#         mutate(c_flank = flank_30c)
#       
#       if(nchar(nmer_h) == h){summary_nmer_h = rbind(summary_nmer_h, append_row)}
#     }
#   }
#   if (h == 8){nmer_8_mut = summary_nmer_h ; write_tsv(nmer_8_mut, file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_alt_list_08mers.tsv"), na = "NA", col_names = T, quote_escape = "double")}
#   if (h == 9){nmer_9_mut = summary_nmer_h ; write_tsv(nmer_9_mut, file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_alt_list_09mers.tsv"), na = "NA", col_names = T, quote_escape = "double")}
#   if (h == 10){nmer_10_mut = summary_nmer_h ; write_tsv(nmer_10_mut, file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_alt_list_10mers.tsv"), na = "NA", col_names = T, quote_escape = "double")}
#   if (h == 11){nmer_11_mut = summary_nmer_h ; write_tsv(nmer_11_mut, file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_alt_list_11mers.tsv"), na = "NA", col_names = T, quote_escape = "double")}
# }

# Use SLURM cores if provided; leave one free
num_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores() - 1))
num_cores <- max(1, num_cores - 1)
cl <- makeCluster(num_cores)
registerDoParallel(cl)

generate_nmers <- function(aa_i, aa_sequence, h) {
  seq_len <- nchar(aa_sequence)
  if (is.na(seq_len) || seq_len < h) return(NULL)
  starts <- 1:(seq_len - h + 1)
  ends <- starts + h - 1L
  nmer_h    <- substring(aa_sequence, starts, ends)
  flank_30n <- substring(aa_sequence, pmax(starts - 30, 1), starts - 1)
  flank_30c <- substring(aa_sequence, starts + h, pmin(starts + h + 29, seq_len))
  dt <- data.table(aa_i)[rep(1, length(nmer_h)), ]
  dt[, `:=`(n_flank = flank_30n, n_mer = nmer_h, c_flank = flank_30c,
           aa_start = starts, aa_end = ends)]
  dt
}

setwd(directory_12)
for (type in c("alt", "wt")) {
  for (h in 8:11) {
    # Return a list() per task, and use rbindlist on the driver
    chunks <- foreach(
      i = seq_len(nrow(aa_valid.1)),
      .combine = "c",
      .packages = c("data.table")
    ) %dopar% {
      aa_i <- aa_valid.1[i, ]
      aa_sequence <- aa_i[[paste0("aa.seq.", type)]]
      out <- generate_nmers(aa_i, aa_sequence, h)
      list(out)  # IMPORTANT: list() so the combiner gets a plain list
    }
    # Stack safely on the driver
    summary_nmer_h <- rbindlist(chunks, use.names = TRUE, fill = FALSE)
    if (!nrow(summary_nmer_h)) summary_nmer_h <- data.table(aa_valid.1[0, ])[, `:=`(
      n_flank=character(), n_mer=character(), c_flank=character(),
      aa_start=integer(), aa_end=integer())]
    if (type == "wt") summary_nmer_h[, c("aa_start", "aa_end") := NULL]
    # Ensure a data.frame/tibble for write_tsv
    summary_nmer_h <- as_tibble(summary_nmer_h)
    # Write exact filenames as in the original
    if (h == 8)  write_tsv(summary_nmer_h, paste0(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_"), ifelse(type=="alt","alt","wt"), "_list_08mers.tsv"), na="NA", col_names=TRUE, quote_escape="double")
    if (h == 9)  write_tsv(summary_nmer_h, paste0(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_"), ifelse(type=="alt","alt","wt"), "_list_09mers.tsv"), na="NA", col_names=TRUE, quote_escape="double")
    if (h == 10) write_tsv(summary_nmer_h, paste0(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_"), ifelse(type=="alt","alt","wt"), "_list_10mers.tsv"), na="NA", col_names=TRUE, quote_escape="double")
    if (h == 11) write_tsv(summary_nmer_h, paste0(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_"), ifelse(type=="alt","alt","wt"), "_list_11mers.tsv"), na="NA", col_names=TRUE, quote_escape="double")
  }
}
stopCluster(cl)

###########################################################################
#  Step 4: Remove aa.seq.alt n-mers plus flanks found in aa.seq.wt --------
###########################################################################
setwd(directory_12)
nmer08_mut = read_nmers(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_alt_list_08mers.tsv"), col_names = T)
nmer09_mut = read_nmers(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_alt_list_09mers.tsv"), col_names = T)
nmer10_mut = read_nmers(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_alt_list_10mers.tsv"), col_names = T)
nmer11_mut = read_nmers(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_alt_list_11mers.tsv"), col_names = T)

nmer08_wt = read_nmers(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_wt_list_08mers.tsv"), col_names = T)
nmer09_wt = read_nmers(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_wt_list_09mers.tsv"), col_names = T)
nmer10_wt = read_nmers(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_wt_list_10mers.tsv"), col_names = T)
nmer11_wt = read_nmers(file.path(Sys.getenv("NMER_INTERMEDIATE_DIR"), "all_iterations_wt_list_11mers.tsv"), col_names = T)

nmer_08_neo <- anti_join(nmer08_mut, nmer08_wt, by = c("n_flank", "n_mer", "c_flank")) # 50563 neoantigens
nmer_09_neo <- anti_join(nmer09_mut, nmer09_wt, by = c("n_flank", "n_mer", "c_flank")) # 50801 neoantigens
nmer_10_neo <- anti_join(nmer10_mut, nmer10_wt, by = c("n_flank", "n_mer", "c_flank")) # 51039 neoantigens
nmer_11_neo <- anti_join(nmer11_mut, nmer11_wt, by = c("n_flank", "n_mer", "c_flank")) # 51275 neoantigens

# IR has already been translated in its native CDS frame and restricted to
# windows overlapping the affected region, absent from its corresponding WT.
# Append BEFORE the existing reference-proteome filter and binding input export.
if (Sys.getenv("ENABLE_IRFINDER", "1") == "1" && Sys.getenv("IR_PREDICT_PEPTIDES", "1") == "1") {
  ir_path <- file.path(Sys.getenv("IR_PEPTIDE_OUTPUT_DIR", file.path(directory_12, "IR_peptides")), "IR_nmers.tsv")
  if (!file.exists(ir_path)) stop("Run 11d_IR_peptides.R before Step 12: ", ir_path)
  ir_mers <- as_tibble(fread(ir_path))
  if (nrow(ir_mers)) for (h in 8:11) {
    name <- paste0("nmer_", sprintf("%02d", h), "_neo")
    assign(name, bind_rows(get(name), ir_mers[nchar(ir_mers$n_mer) == h, ]))
  }
}
nmer_all <- bind_rows(nmer_08_neo, nmer_09_neo, nmer_10_neo, nmer_11_neo)

###########################################################################
#  Step 5: Export Complete Files ------------------------------------------
###########################################################################
setwd(directory_12)
# Export the Complete n-mer files
filename_8mer  = file.path(Sys.getenv("NMER_COMPLETE_DIR"), "complete_list_08mers.tsv")
filename_9mer  = file.path(Sys.getenv("NMER_COMPLETE_DIR"), "complete_list_09mers.tsv")
filename_10mer = file.path(Sys.getenv("NMER_COMPLETE_DIR"), "complete_list_10mers.tsv")
filename_11mer = file.path(Sys.getenv("NMER_COMPLETE_DIR"), "complete_list_11mers.tsv")
filename_all   = file.path(Sys.getenv("NMER_COMPLETE_DIR"), "complete_list_all_mers.tsv")

write_tsv(nmer_08_neo, filename_8mer, na = "NA", col_names = T, quote_escape = "double") ;
write_tsv(nmer_09_neo, filename_9mer, na = "NA", col_names = T, quote_escape = "double") ;
write_tsv(nmer_10_neo, filename_10mer, na = "NA", col_names = T, quote_escape = "double") ;
write_tsv(nmer_11_neo, filename_11mer, na = "NA", col_names = T, quote_escape = "double") ;
write_tsv(nmer_all, filename_all, na = "NA", col_names = T, quote_escape = "double") ;

###########################################################################
#  Step 6: Filter for cancer-specific n-mers ------------------------------
###########################################################################

library(Biostrings)  # For readAAStringSet

setwd(directory_12)
nmer_8  <- read_nmers(filename_8mer, na = c("", "NA"))
nmer_9  <- read_nmers(filename_9mer, na = c("", "NA"))
nmer_10 <- read_nmers(filename_10mer, na = c("", "NA"))
nmer_11 <- read_nmers(filename_11mer, na = c("", "NA"))

# Load FASTA (already in your script)
fasta_dir <- Sys.getenv("PATH_TO_FASTA_UNIPROT")
setwd(fasta_dir)
filename_fasta <- Sys.getenv("UNIPROT_FASTA")
fastaFile <- readAAStringSet(filename_fasta)

# Function to extract all h-mers from a single sequence
extract_mers <- function(seq, h) {
  len <- nchar(seq)
  if (len < h) return(character(0))
  starts <- 1:(len - h + 1)
  substring(seq, starts, starts + h - 1)
}

# Convert AAStringSet to a list of character strings for easier serialization
fasta_list <- as.list(as.character(fastaFile))

# Set up cluster and export
num_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", detectCores() - 1))
cl <- makeCluster(num_cores)
registerDoParallel(cl)

# Export necessary objects and functions
clusterExport(cl, varlist = c("fasta_list", "extract_mers"), envir = environment())

# Now your foreach loop (adapted from previous suggestion)
for (h in 8:11) {
  # Select df_h (as before)
  if (h == 8) df_h <- nmer_8
  if (h == 9) df_h <- nmer_9
  if (h == 10) df_h <- nmer_10
  if (h == 11) df_h <- nmer_11
  
  # Parallel extraction of h-mers
  mers_list <- foreach(i = 1:length(fasta_list), .combine = 'c', .packages = "base") %dopar% {
    extract_mers(fasta_list[[i]], h)  # Use the exported list
  }
  
  # Unique proteome h-mers
  all_mers <- unique(mers_list)
  
  # Filter
  keep_idx <- ! (df_h$n_mer %in% all_mers)
  df_valid <- df_h[keep_idx, ]
  
  # Assign (as before)
  if (h == 8) df_valid_08 <- df_valid
  if (h == 9) df_valid_09 <- df_valid
  if (h == 10) df_valid_10 <- df_valid
  if (h == 11) df_valid_11 <- df_valid
}

# Stop cluster
stopCluster(cl)

setwd(directory_12)
write_tsv(df_valid_08, file.path(Sys.getenv("NMER_CANCER_SPECIFIC_DIR"), "cancer_specific_08mers.tsv"), na = "NA", col_names = T, quote_escape = "double") ;
write_tsv(df_valid_09, file.path(Sys.getenv("NMER_CANCER_SPECIFIC_DIR"), "cancer_specific_09mers.tsv"), na = "NA", col_names = T, quote_escape = "double") ;
write_tsv(df_valid_10, file.path(Sys.getenv("NMER_CANCER_SPECIFIC_DIR"), "cancer_specific_10mers.tsv"), na = "NA", col_names = T, quote_escape = "double") ;
write_tsv(df_valid_11, file.path(Sys.getenv("NMER_CANCER_SPECIFIC_DIR"), "cancer_specific_11mers.tsv"), na = "NA", col_names = T, quote_escape = "double") ;

# NOTE: After changing to readAA rather than readDNA, the total changed from 21489 --> 21787

setwd(directory_12)
df_valid_08 = read_tsv(file.path(Sys.getenv("NMER_CANCER_SPECIFIC_DIR"), "cancer_specific_08mers.tsv"), col_names = T); df_valid_08$c_flank <- ifelse(is.na(df_valid_08$c_flank), "", df_valid_08$c_flank); df_valid_08$n_flank <- ifelse(is.na(df_valid_08$n_flank), "", df_valid_08$n_flank); df_valid_08$n_flank <- gsub("\\*", "", df_valid_08$n_flank); df_valid_08$c_flank <- gsub("\\*", "", df_valid_08$c_flank); df_valid_08 <- df_valid_08[!grepl("\\*", df_valid_08$n_mer), ]
df_valid_09 = read_tsv(file.path(Sys.getenv("NMER_CANCER_SPECIFIC_DIR"), "cancer_specific_09mers.tsv"), col_names = T); df_valid_09$c_flank <- ifelse(is.na(df_valid_09$c_flank), "", df_valid_09$c_flank); df_valid_09$n_flank <- ifelse(is.na(df_valid_09$n_flank), "", df_valid_09$n_flank); df_valid_09$n_flank <- gsub("\\*", "", df_valid_09$n_flank); df_valid_09$c_flank <- gsub("\\*", "", df_valid_09$c_flank); df_valid_09 <- df_valid_09[!grepl("\\*", df_valid_09$n_mer), ]
df_valid_10 = read_tsv(file.path(Sys.getenv("NMER_CANCER_SPECIFIC_DIR"), "cancer_specific_10mers.tsv"), col_names = T); df_valid_10$c_flank <- ifelse(is.na(df_valid_10$c_flank), "", df_valid_10$c_flank); df_valid_10$n_flank <- ifelse(is.na(df_valid_10$n_flank), "", df_valid_10$n_flank); df_valid_10$n_flank <- gsub("\\*", "", df_valid_10$n_flank); df_valid_10$c_flank <- gsub("\\*", "", df_valid_10$c_flank); df_valid_10 <- df_valid_10[!grepl("\\*", df_valid_10$n_mer), ]
df_valid_11 = read_tsv(file.path(Sys.getenv("NMER_CANCER_SPECIFIC_DIR"), "cancer_specific_11mers.tsv"), col_names = T); df_valid_11$c_flank <- ifelse(is.na(df_valid_11$c_flank), "", df_valid_11$c_flank); df_valid_11$n_flank <- ifelse(is.na(df_valid_11$n_flank), "", df_valid_11$n_flank); df_valid_11$n_flank <- gsub("\\*", "", df_valid_11$n_flank); df_valid_11$c_flank <- gsub("\\*", "", df_valid_11$c_flank); df_valid_11 <- df_valid_11[!grepl("\\*", df_valid_11$n_mer), ]

# Function to pad strings with hyphens to reach a total length of 30 characters
pad_to_30_front <- function(s) {
  str_pad(s, width = 30, side = "left", pad = "-")
}

pad_to_30_back <- function(s) {
  str_pad(s, width = 30, side = "right", pad = "-")
}

df_valid_08$ctex_up <- sapply(df_valid_08$n_flank, pad_to_30_front); df_valid_08$ctex_dn <- sapply(df_valid_08$c_flank, pad_to_30_back)
df_valid_09$ctex_up <- sapply(df_valid_09$n_flank, pad_to_30_front); df_valid_09$ctex_dn <- sapply(df_valid_09$c_flank, pad_to_30_back)
df_valid_10$ctex_up <- sapply(df_valid_10$n_flank, pad_to_30_front); df_valid_10$ctex_dn <- sapply(df_valid_10$c_flank, pad_to_30_back)
df_valid_11$ctex_up <- sapply(df_valid_11$n_flank, pad_to_30_front); df_valid_11$ctex_dn <- sapply(df_valid_11$c_flank, pad_to_30_back)

# MSiC files -- used by Step 14a (MHCflurry) and Step 13 (NetMHCpan)
# MSi and MSiCE removed -- HLAthena-only formats, not used in current pipeline
MSiC_8  = df_valid_08 %>% dplyr::select("n_mer", "ctex_up", "ctex_dn") %>% mutate(TPM = "") %>% distinct()
MSiC_9  = df_valid_09 %>% dplyr::select("n_mer", "ctex_up", "ctex_dn") %>% mutate(TPM = "") %>% distinct()
MSiC_10 = df_valid_10 %>% dplyr::select("n_mer", "ctex_up", "ctex_dn") %>% mutate(TPM = "") %>% distinct()
MSiC_11 = df_valid_11 %>% dplyr::select("n_mer", "ctex_up", "ctex_dn") %>% mutate(TPM = "") %>% distinct()

# Export MSiC files (used by Step 14a MHCflurry and Step 13 NetMHCpan)
# MSi and MSiCE formats removed -- HLAthena-only, not used in current pipeline
filename_MSiC_8  = file.path(Sys.getenv("BINDING_INPUT_DIR"), "hlathenalist_msic_08mers.tsv")
filename_MSiC_9  = file.path(Sys.getenv("BINDING_INPUT_DIR"), "hlathenalist_msic_09mers.tsv")
filename_MSiC_10 = file.path(Sys.getenv("BINDING_INPUT_DIR"), "hlathenalist_msic_10mers.tsv")
filename_MSiC_11 = file.path(Sys.getenv("BINDING_INPUT_DIR"), "hlathenalist_msic_11mers.tsv")

write_tsv(MSiC_8,  filename_MSiC_8,  na = "NA", col_names = T, quote_escape = "double")
write_tsv(MSiC_9,  filename_MSiC_9,  na = "NA", col_names = T, quote_escape = "double")
write_tsv(MSiC_10, filename_MSiC_10, na = "NA", col_names = T, quote_escape = "double")
write_tsv(MSiC_11, filename_MSiC_11, na = "NA", col_names = T, quote_escape = "double")

print("step 12 has run successfullly, please find your result files in the output directory")
