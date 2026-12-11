#!/bin/bash
# Standalone CPU defaults. Use the JuGNu launcher to select the configured backend.
#SBATCH --job-name=mhcflurry
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=8042
#SBATCH --time=48:00:00
#SBATCH --output=mhcflurry_%j.out
#SBATCH --error=mhcflurry_%j.err

set -euo pipefail
# Title: Step 14b: MHCflurry 2.0 Analysis
# November 24, 2025 | Gaurav Raichand | The Institute of Cancer Research

# Purpose: MHCFlurry 2.0 allows us to assess protein processing likelihoods for the peptides we 
# predicted in the previous steps. This algorithm offers us two experimental predictors,
# both of which are trained on mass spec-identified MHC-ligands:
#    1. Antigen Processing - models MHC allele-independent effects such as proteosomal cleavage
#    2. Presentation - integrates processing predictions with binding affinity predictions to 
#       give a composite "presentation score".

source "${WORKDIR}/settings.sh"
source "${WORKDIR}/scripts/mhcflurry_runtime.sh"
case "$MHCFLURRY_DEVICE" in
  cpu)
    export CUDA_VISIBLE_DEVICES=""
    export TF_NUM_INTRAOP_THREADS="${TF_NUM_INTRAOP_THREADS:-${SLURM_CPUS_PER_TASK:-1}}"
    export TF_NUM_INTEROP_THREADS="${TF_NUM_INTEROP_THREADS:-1}"
    ;;
  gpu)
    [[ -z "${CUDA_MODULE}" ]] || module load "${CUDA_MODULE}"
    ;;
  *)
    echo "[ERROR] Set MHCFLURRY_DEVICE to cpu or gpu in settings.sh." >&2
    exit 1
    ;;
esac
echo "[INFO] MHCflurry inference device: $MHCFLURRY_DEVICE"
activate_mhcflurry_runtime

# Require OUTPUT_DIR (and thus STEP14_OUTPUT_DIR via settings.sh) to be set
: "${OUTPUT_DIR:?OUTPUT_DIR is not set. Please source settings.sh before sbatch.}"

# Use OUTPUT_DIR for this step (equivalent to STEP14_OUTPUT_DIR from settings.sh)
: "${STEP14_OUTPUT_DIR:?STEP14_OUTPUT_DIR is not set in settings.sh}"

################################################################
# 2. Generate Predictions
################################################################

# Read fixed-name input CSVs created by step 14a.

# Run MHCflurry predictions for each input CSV (no --alleles since CSV has 'allele' column)

# 8 mers
mhcflurry-predict \
  "${MHCFLURRY_INPUT_DIR}/08mer_mhcflurry_input.csv" \
  --out "${STEP14_OUTPUT_DIR}/08mers_flank_mhcflurry.csv"

# 9 mers
mhcflurry-predict \
  "${MHCFLURRY_INPUT_DIR}/09mer_mhcflurry_input.csv" \
  --out "${STEP14_OUTPUT_DIR}/09mers_flank_mhcflurry.csv"

# 10 mers
mhcflurry-predict \
  "${MHCFLURRY_INPUT_DIR}/10mer_mhcflurry_input.csv" \
  --out "${STEP14_OUTPUT_DIR}/10mers_flank_mhcflurry.csv"

# 11 mers
mhcflurry-predict \
  "${MHCFLURRY_INPUT_DIR}/11mer_mhcflurry_input.csv" \
  --out "${STEP14_OUTPUT_DIR}/11mers_flank_mhcflurry.csv"

echo "MHCflurry predictions complete. Outputs saved in ${STEP14_OUTPUT_DIR}."

################################################################
# 3. Generate Predictions - WT/self side (NEW)
#    Feeds Step 15e, which removes any ALT neoantigen (peptide + allele)
#    that also arises from these WT/self peptides.
#
#    DEDUP BEFORE PREDICT: the raw WT input files have ~196 million rows
#    but only ~371,000 unique (peptide, allele, n_flank, c_flank)
#    combinations -- 99.8% duplication. MHCflurry gives identical results
#    for identical inputs, so predicting duplicates wastes ~99.8% of GPU
#    time. We deduplicate first (seconds), predict on the unique set
#    (~2h total vs 20h+ per length), then the full 196M-row file is not
#    needed again -- Step 15e only needs the unique scored peptide+allele
#    pairs to do its filtering, so no re-expansion step is required.
################################################################

dedup_and_predict() {
  local IN_FILE="$1"
  local OUT_FILE="$2"
  local DEDUP_FILE="${IN_FILE%.csv}_dedup.csv"

  echo "Deduplicating ${IN_FILE}..."
  awk -F',' '
    NR==1 { print; next }
    !seen[$0]++
  ' "$IN_FILE" > "$DEDUP_FILE"

  local before after
  before=$(wc -l < "$IN_FILE")
  after=$(wc -l < "$DEDUP_FILE")
  echo "  Rows: ${before} -> ${after} after dedup (removed $((before - after)) duplicates)"

  echo "Running MHCflurry on deduplicated file..."
  mhcflurry-predict "$DEDUP_FILE" --out "$OUT_FILE"

  rm -f "$DEDUP_FILE"
  echo "Done: $OUT_FILE"
}

# 8 mers WT
dedup_and_predict \
  "${MHCFLURRY_INPUT_DIR}/08mer_mhcflurry_input_wt.csv" \
  "${STEP14_OUTPUT_DIR}/08mers_flank_mhcflurry_wt.csv"

# 9 mers WT
dedup_and_predict \
  "${MHCFLURRY_INPUT_DIR}/09mer_mhcflurry_input_wt.csv" \
  "${STEP14_OUTPUT_DIR}/09mers_flank_mhcflurry_wt.csv"

# 10 mers WT
dedup_and_predict \
  "${MHCFLURRY_INPUT_DIR}/10mer_mhcflurry_input_wt.csv" \
  "${STEP14_OUTPUT_DIR}/10mers_flank_mhcflurry_wt.csv"

# 11 mers WT
dedup_and_predict \
  "${MHCFLURRY_INPUT_DIR}/11mer_mhcflurry_input_wt.csv" \
  "${STEP14_OUTPUT_DIR}/11mers_flank_mhcflurry_wt.csv"

echo "MHCflurry WT/self predictions complete. Outputs saved in ${STEP14_OUTPUT_DIR}."
