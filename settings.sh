#!/bin/bash
# Shared references, software, analysis defaults and derived paths.
# A cohort user edits <cohort>/config.sh; these settings are set once per installation.
JUGNU_SETTINGS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export WORKDIR="${JUGNU_SETTINGS_DIR}"
if [[ -z "${JUGNU_CONFIG_FILE:-}" ]]; then
  if [[ -f "$PWD/config.sh" && "$PWD" != "$WORKDIR" ]]; then
    JUGNU_CONFIG_FILE="$PWD/config.sh"
  else
    echo "[ERROR] Select a cohort config: run from its folder or use --config FILE / --cohort NAME." >&2
    return 1
  fi
fi
[[ -f "$JUGNU_CONFIG_FILE" ]] || { echo "[ERROR] Cohort config not found: $JUGNU_CONFIG_FILE" >&2; return 1; }
export JUGNU_CONFIG_FILE="$(cd "$(dirname "$JUGNU_CONFIG_FILE")" && pwd)/$(basename "$JUGNU_CONFIG_FILE")"
export COHORT_DIR="$(dirname "$JUGNU_CONFIG_FILE")"
export RUN_NAME="$(basename "$COHORT_DIR")"
[[ "$RUN_NAME" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo "[ERROR] Use a cohort folder name with letters, numbers, dots, underscores or hyphens." >&2; return 1; }

# Load only this cohort's paths; never inherit another cohort's input locations.
unset RNASEQ_OUTPUT_DIR OPTITYPE_OUTPUT_DIR SAMPLES_FILE RESULTS_DIR
unset STAR_SJ_DIR BAM_DIR SALMON_TPM_FILE NJ_SAMPLE_MANIFEST IR_SAMPLE_MANIFEST
source "$JUGNU_CONFIG_FILE"

# ==================== EDIT ONCE PER INSTALLATION ====================
# For a new installation, replace the local paths below. See examples/settings.sh.
# For each cohort, edit its config.sh and input/samples.txt.

# Shared reference directory. Keep this default if references/ is beside settings.sh.
export REFERENCE_DIR="${REFERENCE_DIR:-${WORKDIR}/references}"

# Conda initialization and main R/Python environment. Use shared filesystem paths.
# Environment settings accept an installed environment name or its absolute path.
export CONDA_INIT="${CONDA_INIT:-/path/to/your/project/miniconda3/etc/profile.d/conda.sh}"
export PIPELINE_CONDA_ENV="${PIPELINE_CONDA_ENV:-/path/to/your/project/.conda_envs/neojunction_viz}"
export CONDA_ENVS_DIRS="${CONDA_ENVS_DIRS:-/path/to/your/project/.conda_envs}"
export CONDARC="${CONDARC:-/path/to/your/project/.condarc}"
export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-${WORKDIR}/.conda_cache}"
export CONDA_CONFIG_DIR="${CONDA_CONFIG_DIR:-${WORKDIR}/.conda_config}"

# R package library. Python uses python3 on PATH (including before Conda activation).
export R_LIBS_USER="${R_LIBS_USER:-/path/to/your/project/R_libs}"

# Intron retention tools. For IRFinder 1.2.3, set IRFINDER_CLI_STYLE=v1.
export IRFINDER_CONDA_ENV="${IRFINDER_CONDA_ENV:-irfinder_env}"
# Set v1 or v2 explicitly if automatic detection selects the wrong command style.
export IRFINDER_CLI_STYLE="${IRFINDER_CLI_STYLE:-auto}"
# Optional STAR override. The default uses STAR from the IRFinder environment.
# export IRFINDER_STAR_BIN="/path/to/STAR"

# Phase 2 tools. Point at the NetMHCpan executable and configure any MHCflurry overrides.
export NETMHCPAN_BIN="${NETMHCPAN_BIN:-/path/to/your/project/netMHCpan-4.2/netMHCpan}"
export NETMHCPAN_INSTALL_DIR="${NETMHCPAN_INSTALL_DIR:-$(dirname "${NETMHCPAN_BIN}")}"
# Leave the Conda override empty to use JuGNu's pinned MHCflurry runtime.
export MHCFLURRY_CONDA_ENV="${MHCFLURRY_CONDA_ENV:-}"
export MHCFLURRY_VENV="${MHCFLURRY_VENV:-${WORKDIR}/.mhcflurry-runtime}"
# Use cpu by default. Set gpu on a cluster with a compatible CUDA device.
export MHCFLURRY_DEVICE="${MHCFLURRY_DEVICE:-cpu}"

# Shared model cache. Phase 2 downloads the compatible presentation bundle if needed.
export MHCFLURRY_DATA_DIR="${MHCFLURRY_DATA_DIR:-${REFERENCE_DIR}/mhcflurry}"

# Cluster module names. Use an empty value for a module supplied by your environment.
export MAMBA_MODULE="${MAMBA_MODULE-Mamba/23.1.0-0}"
export R_MODULE="${R_MODULE-R}"
export CUDA_MODULE="${CUDA_MODULE-CUDA/12.1.1}"
export SAMTOOLS_MODULE="${SAMTOOLS_MODULE-SAMtools/1.11}"
export BEDTOOLS_MODULE="${BEDTOOLS_MODULE-bedtools/2.29.2}"
export NJ_SAMTOOLS_MODULE="${NJ_SAMTOOLS_MODULE-SAMtools/1.11}"

# Slurm partitions and master resources. Master time includes child queue waits.
export MASTER_PARTITION="${MASTER_PARTITION:-master-worker}"
export CPU_PARTITION="${CPU_PARTITION:-compute}"
export GPU_PARTITION="${GPU_PARTITION:-gpu}"
export MASTER_CPUS="${MASTER_CPUS:-1}"
export MASTER_MEM="${MASTER_MEM:-8G}"
export MASTER_TIME="${MASTER_TIME:-5-00:00:00}"
# ======================= END INSTALLATION SETTINGS ==================

: "${RNASEQ_OUTPUT_DIR:=}"
: "${OPTITYPE_OUTPUT_DIR:=}"
: "${SAMPLES_FILE:=input/samples.txt}"
: "${RESULTS_DIR:=results}"

# Resolve cohort-relative input/output paths from the config file, not the caller's cwd.
for jugnu_path_variable in RNASEQ_OUTPUT_DIR OPTITYPE_OUTPUT_DIR SAMPLES_FILE RESULTS_DIR STAR_SJ_DIR BAM_DIR SALMON_TPM_FILE NJ_SAMPLE_MANIFEST IR_SAMPLE_MANIFEST; do
  jugnu_path_value="${!jugnu_path_variable-}"
  if [[ -n "$jugnu_path_value" && "$jugnu_path_value" != /* ]]; then
    printf -v "$jugnu_path_variable" '%s/%s' "$COHORT_DIR" "$jugnu_path_value"
  fi
  export "$jugnu_path_variable"
done
export RUN_DIR="${COHORT_DIR}"
export INPUT_DIR="${COHORT_DIR}/input"
export SAMPLE_SELECTION_FILE="${JUGNU_SAMPLES_OVERRIDE:-${SAMPLES_FILE}}"
export AUTO_PREPARE_INPUTS="${AUTO_PREPARE_INPUTS:-1}"
export GENERATE_GENE_TPM="${GENERATE_GENE_TPM:-1}"

# Generated inputs for this run. The original samplesheet is never overwritten.
export SAMPLES_TXT="${INPUT_DIR}/sample_ids.txt"
export PURITY_FILE="${INPUT_DIR}/sample_metadata.tsv"
export METADATA_FILE="${PURITY_FILE}"
export TPM_FILE="${INPUT_DIR}/transcript_tpm_matrix.tsv"
export GTF_FILE="${GTF_FILE:-${REFERENCE_DIR}/genome.gtf}"
export GENOME_FASTA="${GENOME_FASTA:-${REFERENCE_DIR}/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa}"
export STAR_ANNOTATED_SJ_FILE="${STAR_ANNOTATED_SJ_FILE:-${REFERENCE_DIR}/sjdbList.fromGTF.out.tab}"
export UNIPROT_FASTA="${UNIPROT_FASTA:-${REFERENCE_DIR}/UP000005640_9606_combined.fasta}"
if [[ -z "${GTEX_JUNCTION_FILE:-}" ]]; then
  GTEX_JUNCTION_FILE="${REFERENCE_DIR}/GTEx_Analysis_2025-08-22_v11_STARv2.7.11b_junctions.gct"
  [[ -f "$GTEX_JUNCTION_FILE" ]] || GTEX_JUNCTION_FILE+=".gz"
fi
export GTEX_JUNCTION_FILE
export GTEX_METADATA_FILE="${GTEX_METADATA_FILE:-${REFERENCE_DIR}/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt}"
# The cohort config provides RNASEQ_OUTPUT_DIR and OPTITYPE_OUTPUT_DIR directly.
export STAR_SJ_DIR="${STAR_SJ_DIR:-${RNASEQ_OUTPUT_DIR}/star_salmon/log}"
export BAM_DIR="${BAM_DIR:-${RNASEQ_OUTPUT_DIR}/star_salmon}"
# TPM values come from nf-core/rnaseq; purity is optional in the samplesheet.
export PURITY_SCALE="${PURITY_SCALE:-1}"  # 1=fraction, 100=percentage
export SALMON_TPM_FILE="${SALMON_TPM_FILE:-${RNASEQ_OUTPUT_DIR}/star_salmon/salmon.merged.transcript_tpm.tsv}"
export GENE_TPM_MATRIX_FILE="${INPUT_DIR}/gene_tpm_matrix.tsv"
export GENE_TPM_FILE="${INPUT_DIR}/gene_tpm.tsv"

export THREADS="${THREADS:-24}"
export TMPDIR="${TMPDIR:-${RESULTS_DIR}/tmp}"

# ------------------------- Derived Result Paths -----------------------
# These paths follow the cohort config and its RESULTS_DIR.
export PHASE1_RESULTS_DIR="${RESULTS_DIR}/phase1"
export PHASE2_RESULTS_DIR="${RESULTS_DIR}/phase2"
export NEOJUNCTION_RESULTS_DIR="${PHASE1_RESULTS_DIR}/neojunction"
export NJ_INTERMEDIATE_DIR="${NEOJUNCTION_RESULTS_DIR}/intermediate"
export SEQUENCE_RESULTS_DIR="${PHASE1_RESULTS_DIR}/sequence_prediction"
export NMER_RESULTS_DIR="${PHASE1_RESULTS_DIR}/nmer_generation"
for step in 01 02 03 04 05 06 07 08 09; do
  export STEP${step}_OUTPUT_DIR="${NJ_INTERMEDIATE_DIR}"
done
export SELECTED_SAMPLES_TXT="${STEP01_OUTPUT_DIR}/selected_sample_ids.txt"
export STEP10_OUTPUT_DIR="${NEOJUNCTION_RESULTS_DIR}"
export STEP11_OUTPUT_DIR="${SEQUENCE_RESULTS_DIR}/NJ"
export WT_NATIVE_PEPTIDE_DIR="${SEQUENCE_RESULTS_DIR}/wt_native_peptides"
export STEP12_OUTPUT_DIR="${NMER_RESULTS_DIR}"
export NMER_INTERMEDIATE_DIR="${NMER_RESULTS_DIR}/intermediate"
export NMER_COMPLETE_DIR="${NMER_RESULTS_DIR}/complete"
export NMER_CANCER_SPECIFIC_DIR="${NMER_RESULTS_DIR}/cancer_specific"
export BINDING_INPUT_DIR="${NMER_RESULTS_DIR}/binding_inputs"
export STEP13_OUTPUT_DIR="${PHASE2_RESULTS_DIR}/netmhcpan"
export STEP13_FIGURES_DIR="${STEP13_OUTPUT_DIR}/figures"
export STEP14_OUTPUT_DIR="${PHASE2_RESULTS_DIR}/mhcflurry"
export MHCFLURRY_INPUT_DIR="${STEP14_OUTPUT_DIR}/inputs"
export STEP14_FIGURES_DIR="${STEP14_OUTPUT_DIR}/figures"
export STEP15_OUTPUT_DIR="${PHASE2_RESULTS_DIR}/cross_analysis"
export STEP15_FIGURES_DIR="${STEP15_OUTPUT_DIR}/figures"
export FINAL_RESULTS_DIR="${PHASE2_RESULTS_DIR}/final_results"
export FINAL_FIGURES_DIR="${FINAL_RESULTS_DIR}/figures"
export OUTPUT_DIR="${RESULTS_DIR}"
export LOG_DIR="${RESULTS_DIR}/logs"
export CHECKPOINT_DIR="${RESULTS_DIR}/.checkpoints"
export JOBSCRIPT_DIR="${RESULTS_DIR}/.slurm_jobs"

# Existing input-directory aliases used by the analysis scripts.
export GTEX_FILE="${REFERENCE_DIR}"
export GTEX_ANNOTATION_PATH="${REFERENCE_DIR}"
export META_FILES_PATH="${INPUT_DIR}"
export EXTERNAL_PATH="${REFERENCE_DIR}"
export PATH_TO_FASTA_UNIPROT="${REFERENCE_DIR}"
export HLATHENA_OUTPUT_PATH="${BINDING_INPUT_DIR}"

# IRFinder configuration (Steps 05b-05e)
# Use one annotation release consistently for the IR reference and exon depth analysis.
export ENABLE_IRFINDER="${ENABLE_IRFINDER:-1}"
export GENCODE_RELEASE="${GENCODE_RELEASE:-50}"
export IRFINDER_RUN_TAG="${IRFINDER_RUN_TAG:-gencode_v${GENCODE_RELEASE}}"
export IRFINDER_GTF_URL="${IRFINDER_GTF_URL:-https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${GENCODE_RELEASE}/gencode.v${GENCODE_RELEASE}.annotation.gtf.gz}"
export IRFINDER_GTF_GZ="${IRFINDER_GTF_GZ:-${REFERENCE_DIR}/gencode.v${GENCODE_RELEASE}.annotation.gtf.gz}"
export IRFINDER_PREPARED_GTF="${IRFINDER_PREPARED_GTF:-${REFERENCE_DIR}/gencode.v${GENCODE_RELEASE}.annotation.irfinder.gtf}"

# Must remain the FASTA used to create the STAR BAMs. Step 05b normalizes the
# GENCODE GTF contig names to this FASTA; it does not replace the BAM genome.
export IRFINDER_GENOME_FASTA="${IRFINDER_GENOME_FASTA:-${GENOME_FASTA}}"
export IRFINDER_REF_DIR="${IRFINDER_REF_DIR:-${REFERENCE_DIR}/irfinder_reference_${IRFINDER_RUN_TAG}}"
export IRFINDER_RESULTS_DIR="${NEOJUNCTION_RESULTS_DIR}/irfinder"
# Verified orientation for the current libraries; override for another cohort.
# IR_SAMPLE_MANIFEST optionally supplies sample, bam, library and group columns.
# Otherwise use SAMPLES_TXT, BAM_DIR and IR_LIBRARY. No sample-name patterns.
export IR_SAMPLE_MANIFEST="${IR_SAMPLE_MANIFEST:-}"
export IR_LIBRARY="${IR_LIBRARY:-reverse}"  # reverse, forward or unstranded
export IRFINDER_DIRECTION="${IRFINDER_DIRECTION:-auto}"  # derived from library orientation
export IR_OUTPUT_DIR="${NEOJUNCTION_RESULTS_DIR}/IR"
export IR_MAKE_PLOTS="${IR_MAKE_PLOTS:-1}"
export IR_PLOT_LIMIT="${IR_PLOT_LIMIT:-0}"  # 0 = all retained introns; matrix always complete
# PSR is the fraction of cohort samples passing ALL native/depth/coverage rules.
# 0 disables this cohort PSR gate; 0.10 applies the requested >=10% filter.
export IR_MIN_PSR="${IR_MIN_PSR:-0.10}"
# Native-frame IR prediction; uses the same reference/annotation as IR detection.
export IR_PREDICT_PEPTIDES="${IR_PREDICT_PEPTIDES:-1}"
export IR_PEPTIDE_OUTPUT_DIR="${SEQUENCE_RESULTS_DIR}/IR"
export IR_PEPTIDE_CHECKPOINT="11d_IR_peptides_native_frame_v1"
# Invalidate binding/mapping outputs when the peptide universe includes IR.
if [[ "${ENABLE_IRFINDER}" == "1" && "${IR_PREDICT_PEPTIDES}" == "1" ]]; then
  export PREDICTION_RUN_TAG="NJ_IR_v1"
else
  export PREDICTION_RUN_TAG="NJ_only_v2"
fi

export IR_DEPTH_TIME="${IR_DEPTH_TIME:-48:00:00}"
export IR_DEPTH_MEM="${IR_DEPTH_MEM:-64G}"

export IR_REF_CHECKPOINT="05b_build_irfinder_reference_${IRFINDER_RUN_TAG}"
export IR_RUN_CHECKPOINT="05c_run_irfinder_samples_${IRFINDER_RUN_TAG}"
# New checkpoints deliberately do not reuse the old ratio-only 05d completion.
export IR_AGG_CHECKPOINT="05d_native_IR_${IRFINDER_RUN_TAG}_${IR_LIBRARY}_v2"
export IR_DEPTH_CHECKPOINT="05e_IR_depth_${IRFINDER_RUN_TAG}_${IR_LIBRARY}_psr${IR_MIN_PSR}_v2"

# NJ coverage/JFs after Step 10; annotated sashimi only after Step 11.
export NJ_OUTPUT_DIR="${NEOJUNCTION_RESULTS_DIR}/NJ"
export NJ_SAMPLE_MANIFEST="${NJ_SAMPLE_MANIFEST:-}"  # optional sample,bam,sj metadata
export NJ_METADATA_FILE="${NJ_METADATA_FILE:-${METADATA_FILE}}"
export NJ_JUNCTION_WINDOW="${NJ_JUNCTION_WINDOW:-1000}"
export NJ_MAKE_PLOTS="${NJ_MAKE_PLOTS:-1}"  # Step 11c sashimi only
export NJ_PLOT_LIMIT="${NJ_PLOT_LIMIT:-0}"  # 0=all events; never filters measurements/matrix
export NJ_SAMPLES_PER_PAGE="${NJ_SAMPLES_PER_PAGE:-12}"  # paginate, never discard samples
export NJ_DEPTH_TIME="${NJ_DEPTH_TIME:-48:00:00}"
export NJ_DEPTH_MEM="${NJ_DEPTH_MEM:-64G}"
export NJ_DEPTH_CHECKPOINT="10b_NJ_depth_window${NJ_JUNCTION_WINDOW}_v1"
export NJ_SASHIMI_CHECKPOINT="11c_NJ_sashimi_limit${NJ_PLOT_LIMIT}_page${NJ_SAMPLES_PER_PAGE}_type_v2"
# Re-run Step 11 and sashimi for the corrected single-exon ES annotations.
export AA_MODEL_CHECKPOINT="11_aaseq_prediction_with_WT_map_type_v3"
export COMBINED_EVENTS_CHECKPOINT="10c_combine_NJ_IR_v1"

# Thresholds (from JuGNu README)
export MIN_PURITY=0.40  # Tumor purity threshold (Step 01)
export MIN_TPM=10  # TPM expression threshold (Step 03)
export MIN_READ_COUNT=10  # Minimum reads for junction filtering (Step 05)

# Additional filters (customizable, based on JuGNu logic)
export MIN_TOTAL_READS=20  # Cohort-wide depth
export MIN_FREQUENCY=0.01  # Minimum spliced frequency
export MIN_SAMPLES_PCT=0.10  # Minimum samples percentage for "public" junctions
export MIN_POSITIVE_SAMPLES="${MIN_POSITIVE_SAMPLES:-2}"  # Step 07: minimum positive samples in addition to PSR
export MAX_GTEX_FREQUENCY=0.01  # Maximum GTEx frequency

# GTEx per-sample support (Step 09): when a GTEx sample counts as positive
# for a junction. Separate from the Step 05/07 cohort thresholds above.
export GTEX_MIN_READ_COUNT=2  # Minimum reads in a GTEx sample
export GTEX_MIN_TOTAL_READS=10  # Minimum candidate+comparator depth in a GTEx sample
export GTEX_MIN_FREQUENCY=0.01  # Minimum spliced frequency in a GTEx sample

# Script locations
export NEOJUNCTION_DIR="${WORKDIR}/1_Neojunction_Calling"
export NEOPEPTIDE_DIR="${WORKDIR}/2_Neopeptide_Prediction"
export PRESENTATION_DIR="${WORKDIR}/3_Presentation_Prediction"
export MASTER_SCRIPT_PATH="${WORKDIR}/run_jugnu.sh"
