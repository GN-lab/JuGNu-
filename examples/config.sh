#!/bin/bash
# Copy this file into YOUR_COHORT/config.sh and edit the two input paths.
# Then run from YOUR_COHORT: bash ../run_jugnu.sh -phase1 --check

# REQUIRED for phase 1: completed RNA-seq output containing star_salmon/.
RNASEQ_OUTPUT_DIR=""

# REQUIRED for phase 2: folder containing <sample>/<sample>_result.tsv.
# Leave empty for phase 1 only.
OPTITYPE_OUTPUT_DIR=""

# Usually keep these; relative paths start from THIS config folder.
SAMPLES_FILE="input/samples.txt"
RESULTS_DIR="results"

# Set to the actual library preparation: reverse, forward or unstranded.
IR_LIBRARY="reverse"

# If purity is supplied: 1=fractions, 100=percentages.
PURITY_SCALE=1
