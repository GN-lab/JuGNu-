#!/bin/bash
#SBATCH --job-name=JUGNU_driver
#SBATCH --partition=master-worker
#SBATCH --ntasks=1
#SBATCH --time=5-00:00:00
#SBATCH --mem-per-cpu=4000
#SBATCH --output=Jugnu_%j.log

set -euo pipefail
set -E
export PYTHONDONTWRITEBYTECODE=1
trap 'rc=$?; echo "**ERROR** rc=$rc at line $LINENO cmd: $BASH_COMMAND" >&2; exit $rc' ERR

if [[ "${1:-}" == "--help" || "${1:-}" == "-h" ]]; then
  echo "Usage from your cohort folder: bash ../run_jugnu.sh [-phase1|-phase2] [--check]"
  echo "  -phase1  Steps 01-12"
  echo "  -phase2  Steps 13-15d, using completed phase 1 results"
  echo "  no flag  Both phases"
  echo "  --samples  Sample list or TSV/CSV samplesheet with sample_id and optional purity"
  echo "  --cohort   Cohort folder under JuGNu (alias: --run)"
  echo "  --config   Path to a cohort config.sh, including folders outside JuGNu"
  echo "  --check    Validate input files without submitting jobs"
  echo "Use bash run_jugnu.sh to check first and then submit the driver automatically."
  exit 0
fi

# Locate the shared installation independently of inherited Slurm variables.
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
launch_dir="$PWD"
STAGED_DRIVER=0
if [[ -f "${script_dir}/settings.sh" ]]; then
  WORKDIR="$script_dir"
else
  [[ -z "${SLURM_JOB_ID:-}" ]] || STAGED_DRIVER=1
  launch_dir="${SLURM_SUBMIT_DIR:-$PWD}"
  if [[ -f "${launch_dir}/settings.sh" ]]; then
    WORKDIR="$launch_dir"
  elif [[ -f "${launch_dir}/../settings.sh" ]]; then
    WORKDIR="$(cd "${launch_dir}/.." && pwd)"
  elif [[ -z "${WORKDIR:-}" || ! -f "${WORKDIR}/settings.sh" ]]; then
    echo "[ERROR] Cannot locate settings.sh; run the shared run_jugnu.sh from your cohort folder." >&2
    exit 1
  fi
fi

CHECK_ONLY=0
case "${1:-}" in
  __validate_*__) ;;  # The job exports the exact cohort config for its callbacks.
  *)
    phase_argument=""; sample_argument=""; cohort_argument=""; config_argument=""
    while [[ "$#" -gt 0 ]]; do
      case "$1" in
        -phase1|-phase2)
          [[ -z "$phase_argument" ]] || { echo "[ERROR] Select only one phase flag." >&2; exit 1; }
          phase_argument="$1"; shift ;;
        --check) CHECK_ONLY=1; shift ;;
        --samples|--run|--cohort|--config)
          [[ "$#" -ge 2 && "$2" != -* ]] || { echo "[ERROR] $1 requires a value." >&2; exit 1; }
          case "$1" in
            --samples) sample_argument="$2" ;;
            --config) config_argument="$2" ;;
            *) cohort_argument="$2" ;;
          esac
          shift 2 ;;
        *) echo "[ERROR] Unknown option: $1. Use --help for usage." >&2; exit 1 ;;
      esac
    done
    [[ -z "$config_argument" || -z "$cohort_argument" ]] || { echo "[ERROR] Use --config or --cohort, not both." >&2; exit 1; }
    if [[ -n "$config_argument" ]]; then
      JUGNU_CONFIG_FILE="$config_argument"
    elif [[ -n "$cohort_argument" ]]; then
      JUGNU_CONFIG_FILE="${WORKDIR}/${cohort_argument}/config.sh"
    elif [[ -f "${launch_dir}/config.sh" && "$launch_dir" != "$WORKDIR" ]]; then
      JUGNU_CONFIG_FILE="${launch_dir}/config.sh"
    elif [[ -n "$sample_argument" ]]; then
      cohort_from_sample="$(dirname "$sample_argument")"
      if [[ "$(basename "$cohort_from_sample")" == input ]]; then cohort_from_sample="$(dirname "$cohort_from_sample")"; fi
      JUGNU_CONFIG_FILE="${cohort_from_sample}/config.sh"
    else
      echo "[ERROR] Run from a cohort folder containing config.sh, or specify --cohort NAME / --config FILE." >&2
      exit 1
    fi
    export JUGNU_CONFIG_FILE
    unset JUGNU_SAMPLES_OVERRIDE
    if [[ -n "$sample_argument" ]]; then
      [[ -f "$sample_argument" ]] || { echo "[ERROR] Samplesheet not found: $sample_argument" >&2; exit 1; }
      export JUGNU_SAMPLES_OVERRIDE="$(cd "$(dirname "$sample_argument")" && pwd)/$(basename "$sample_argument")"
    fi
    if [[ -n "$phase_argument" ]]; then set -- "$phase_argument"; else set --; fi
    ;;
esac

source "${WORKDIR}/settings.sh"
cd "${WORKDIR}"
SCRIPT_PATH="${MASTER_SCRIPT_PATH}"
[[ -f "$SCRIPT_PATH" ]] || { echo "[ERROR] Missing driver: $SCRIPT_PATH" >&2; exit 1; }

prediction_checkpoint() {
  case "$1" in
    # The GTEx lookup is independent of the Step 07 sample minimum.
    08_*) printf '%s_gtex_groups_v1' "$1" ;;
    07_*|09_*|10*|11_aaseq_*|11c_*|phase1_gate) printf '%s_gtex_groups_v1_min%s' "$1" "$MIN_POSITIVE_SAMPLES" ;;
    12_*|13*|14*|15*|phase2_gate) printf '%s_%s_gtex_groups_v1_min%s' "$1" "${PREDICTION_RUN_TAG}" "$MIN_POSITIVE_SAMPLES" ;;
    *) printf '%s' "$1" ;;
  esac
}
step_done() {
  local marker="${CHECKPOINT_DIR}/$(prediction_checkpoint "$1").done"
  [[ -f "$marker" ]] || return 1
  # Changing the minimum and later restoring it must not reuse an older cohort table.
  if [[ "$marker" == *_gtex_groups_v1_min*.done ]]; then
    [[ -f "${STEP07_OUTPUT_DIR}/PSR_Table.tsv" && ! "${STEP07_OUTPUT_DIR}/PSR_Table.tsv" -nt "$marker" ]]
  fi
}

###############################################################################
#  SELF-DISPATCH: this same file is what runs *inside* every SLURM step's
#  --wrap command to check the step's output before the checkpoint is
#  touched. Keeps everything in one script instead of a separate validator
#  file. Normal `sbatch run_jugnu.sh` submissions never hit
#  these branches -- only `bash "$SCRIPT_PATH" __validate_*__ ...` calls do.
###############################################################################

_v_single() {
  # Generic check: a file matching the configured result pattern exists, is nonempty, and
  # (for .tsv/.csv/.txt) has more than just a header row.
  local step_name="$1" search_dir="$2" pattern="$3" min_lines="${4:-2}"

  if [[ "$search_dir" == "SKIP" || "$pattern" == "SKIP" ]]; then
    echo "[VALIDATE SKIP] $step_name: no pattern configured -- fill in the phase table below." >&2
    return 0
  fi
  if [[ ! -d "$search_dir" ]]; then
    echo "[VALIDATE FAIL] $step_name: directory does not exist: $search_dir" >&2
    return 1
  fi

  local match="" candidate
  # Keep the first match while letting find finish without a broken pipe.
  while IFS= read -r -d '' candidate; do
    if [[ -z "$match" && "${candidate##*/}" =~ ^${pattern}$ ]]; then
      match="$candidate"
    fi
  done < <(find "$search_dir" -maxdepth 1 -type f -print0)
  if [[ -z "$match" ]]; then
    echo "[VALIDATE FAIL] $step_name: no file matching '$pattern' in $search_dir" >&2
    return 1
  fi

  local size
  size=$(wc -c < "$match")
  if [[ "$size" -eq 0 ]]; then
    echo "[VALIDATE FAIL] $step_name: $match is essentially empty (${size} bytes)" >&2
    return 1
  fi

  case "$match" in
    *.tsv|*.csv|*.txt)
      local nlines
      nlines=$(wc -l < "$match")
      if [[ "$nlines" -lt "$min_lines" ]]; then
        echo "[VALIDATE FAIL] $step_name: $match has only $nlines line(s) (need >= $min_lines) -- looks header-only/empty" >&2
        return 1
      fi
      ;;
  esac

  echo "[VALIDATE OK] $step_name: $match (${size} bytes)"
  return 0
}

_v_dir_nonempty() {
  # Directory-based check (for 05b's IRFinder reference build: many files, no single output)
  local step_name="$1" dir="$2" min_files="${3:-5}"
  if [[ ! -d "$dir" ]]; then
    echo "[VALIDATE FAIL] $step_name: directory missing: $dir" >&2
    return 1
  fi
  local n
  n=$(find "$dir" -type f | wc -l)
  if [[ "$n" -lt "$min_files" ]]; then
    echo "[VALIDATE FAIL] $step_name: only $n file(s) in $dir, expected >= $min_files" >&2
    return 1
  fi
  echo "[VALIDATE OK] $step_name: $n files in $dir"
  return 0
}

_v_irfinder_bulk() {
  # Per-sample check (for 05c, which tolerates individual sample failures by
  # design -- job exit code alone can't tell you if most samples actually ran)
  local step_name="$1" irfinder_dir="$2" samples_file="$3" min_ratio="${4:-0.9}"
  if [[ ! -f "$samples_file" ]]; then
    echo "[VALIDATE FAIL] $step_name: samples file missing: $samples_file" >&2
    return 1
  fi
  local total=0 ok=0 sample f
  while IFS= read -r sample; do
    sample="${sample%$'\r'}"
    [[ -z "$sample" ]] && continue
    total=$((total+1))
    f="${irfinder_dir}/${sample}/IRFinder-IR-nondir.txt"
    [[ -s "$f" && -s "${irfinder_dir}/${sample}/IRFinder-IR-dir.txt" ]] && ok=$((ok+1))
  done < "$samples_file"
  if [[ "$total" -eq 0 ]]; then
    echo "[VALIDATE FAIL] $step_name: samples file was empty" >&2
    return 1
  fi
  local ratio pass
  ratio=$(awk -v ok="$ok" -v total="$total" 'BEGIN{printf "%.3f", ok/total}')
  pass=$(awk -v r="$ratio" -v m="$min_ratio" 'BEGIN{print (r>=m)?1:0}')
  if [[ "$pass" -ne 1 ]]; then
    echo "[VALIDATE FAIL] $step_name: only $ok/$total samples have non-empty IRFinder output (ratio=$ratio, need >=$min_ratio)" >&2
    return 1
  fi
  echo "[VALIDATE OK] $step_name: $ok/$total samples have IRFinder output (ratio=$ratio)"
  return 0
}

_v_phase() {
  local phase="$1"
  local fail=0

  check()      { _v_single      "$1" "$2" "$3" "${4:-2}"     || fail=1; }
  check_dir()  { _v_dir_nonempty "$1" "$2" "${3:-5}"          || fail=1; }
  check_irf()  { _v_irfinder_bulk "$1" "$2" "$3" "${4:-0.9}"  || fail=1; }

  if [[ "$phase" == "phase1" ]]; then
    check "01_selected_sample_ids" "${STEP01_OUTPUT_DIR}" 'selected_sample_ids\.txt' 1
    check     "01_tumor_purity"                    "${STEP01_OUTPUT_DIR:-SKIP}" 'Selected_Samples\.tsv'
    check     "02_protein_coding_genes"             "${STEP02_OUTPUT_DIR:-SKIP}" 'GTF_Protein_Coding_Genes\.txt'
    check     "03_tpm_filter_10"                    "${STEP03_OUTPUT_DIR:-SKIP}" 'GTF_ProteinCoding_Filter[0-9]+\.tsv'
    check     "04_extract_annot_sj_to_analyze"      "${STEP04_OUTPUT_DIR:-SKIP}" 'SJ_List_Filtered_by_GTF_ProteinCoding_ExpressedTranscripts\.tsv'
    check     "05a_extract_sj_nonannot"     "${STEP05_OUTPUT_DIR:-SKIP}" 'SJ_List_NonAnnotated_Candidates_Protein_Coding\.tsv'
    if [[ "${ENABLE_IRFINDER:-1}" == "1" ]]; then
      check_dir "05b_build_irfinder_reference"      "${IRFINDER_REF_DIR:-SKIP}" 5
      check_irf "05c_run_irfinder_samples"  "${IRFINDER_RESULTS_DIR:-SKIP}" "${SELECTED_SAMPLES_TXT}" 1.0
      # Zero retained events are valid. Validate headers/counts, not a minimum candidate count.
      check   "05d_aggregate_irfinder_results" "${IR_OUTPUT_DIR:-SKIP}" 'IR_native\.tsv' 1
      check   "05e_IR_depth" "${IR_OUTPUT_DIR:-SKIP}" 'IR_counts\.tsv' 2
      check   "05e_IR_matrix" "${IR_OUTPUT_DIR:-SKIP}" 'IR_matrix\.tsv' 1
      if [[ "${IR_MAKE_PLOTS:-1}" == "1" ]]; then
        check "05e_IR_sashimi" "${IR_OUTPUT_DIR}/sashimi" 'IR_sashimi\.pdf' 1
      fi
    fi
    check     "05e_extract_sj_nonannot_psr10" "${STEP05_OUTPUT_DIR:-SKIP}" 'SJ_PSR_NonAnnotated_Candidates_Protein_Coding\.tsv'
    check     "06_prep_overlap_table"               "${STEP06_OUTPUT_DIR:-SKIP}" 'SJ_Overlap_Table\.tsv'
    check     "07_count_depth_freq_judge"           "${STEP07_OUTPUT_DIR:-SKIP}" 'PSR_Table\.tsv' 1
    check     "08_overlap_table_gtex"               "${STEP08_OUTPUT_DIR:-SKIP}" 'GTEx_SJ_Overlap_Table\.tsv' 1
    check     "08_gtex_audit"                       "${STEP08_OUTPUT_DIR:-SKIP}" 'GTEx_Step08_Audit\.tsv'
    check     "09_count_depth_freq_judge_psr_gtex"  "${STEP09_OUTPUT_DIR:-SKIP}" 'PSR_Retained_Passed_GTEx\.tsv' 1
    check     "10_extract_neojunctions"             "${STEP10_OUTPUT_DIR:-SKIP}" 'PSR_Neojunctions\.tsv' 1
    check "10b_NJ_depth" "${NJ_OUTPUT_DIR:-SKIP}" 'NJ_measurements\.tsv' 1
    check "10b_NJ_matrix" "${NJ_OUTPUT_DIR:-SKIP}" 'NJ_matrix\.tsv' 1
    check "10c_combine_NJ_IR" "${STEP10_OUTPUT_DIR:-SKIP}" 'All_Neojunctions\.tsv' 1
    check "11_aaseq_prediction"               "${STEP11_OUTPUT_DIR:-SKIP}" 'Res_AA_Prediction_Confirmed\.tsv' 1
    check "11_WT_exon_map" "${STEP11_OUTPUT_DIR:-SKIP}" 'WT_Exon_Map\.tsv' 1
    if [[ "${NJ_MAKE_PLOTS:-1}" == "1" ]]; then
      check "11c_NJ_sashimi" "${NJ_OUTPUT_DIR}/sashimi" 'NJ_sashimi\.pdf' 1
    fi
    if [[ "${ENABLE_IRFINDER}" == "1" && "${IR_PREDICT_PEPTIDES}" == "1" ]]; then
      check "11d_IR_peptides" "${IR_PEPTIDE_OUTPUT_DIR}" 'IR_translation_QC\.tsv' 1
      check "11d_IR_sample_models" "${IR_PEPTIDE_OUTPUT_DIR}" 'IR_sample_models\.tsv' 1
    fi
    check "12_nmer_generation"                "${NMER_COMPLETE_DIR:-SKIP}"        'complete_list_all_mers\.tsv'
    check "12_nmer_generation_wt"             "${WT_NATIVE_PEPTIDE_DIR:-SKIP}"        'hlathenalist_msic_08mers_wt\.tsv'
    for len in 08 09 10 11; do
      check "12_binding_${len}" "${BINDING_INPUT_DIR}" "hlathenalist_msic_${len}mers\.tsv" 1
      check "11b_WT_${len}" "${WT_NATIVE_PEPTIDE_DIR}" "hlathenalist_msic_${len}mers_wt\.tsv" 1
    done
  elif [[ "$phase" == "phase2" ]]; then
    for len in 08 09 10 11; do
      check "13a_ALT_${len}" "${STEP13_OUTPUT_DIR}" "netmhcpan_${len}mer\.tsv" 1
      check "13a_WT_${len}" "${STEP13_OUTPUT_DIR}" "netmhcpan_${len}mer_wt\.tsv" 1
    done
    check "14a_mhcflurry2_input_alt"          "${MHCFLURRY_INPUT_DIR:-SKIP}" '08mer_mhcflurry_input\.csv'
    check "14a_mhcflurry2_input_wt"           "${MHCFLURRY_INPUT_DIR:-SKIP}" '08mer_mhcflurry_input_wt\.csv'
    check "14b_mhcflurry2_analysis_alt"       "${STEP14_OUTPUT_DIR:-SKIP}" '08mers_flank_mhcflurry\.csv'
    check "14b_mhcflurry2_analysis_wt"        "${STEP14_OUTPUT_DIR:-SKIP}" '08mers_flank_mhcflurry_wt\.csv'
    check "14c_select_top_alleles"            "${STEP14_OUTPUT_DIR:-SKIP}" 'mhcflurry_08mer_top\.tsv'
    check "15d_scores_for_nj_types"           "${FINAL_RESULTS_DIR:-SKIP}" 'top_neoantigens_matrix\.tsv'
    # This driver submits through 15d; no 15e job/script exists in this checkout.
  else
    echo "[VALIDATE FAIL] unknown phase '$phase'" >&2
    return 1
  fi

  if [[ "$fail" -eq 1 ]]; then
    echo "[PHASE VALIDATE FAIL] $phase: one or more steps failed the data-presence check -- see [VALIDATE FAIL] lines above." >&2
    return 1
  fi
  echo "[PHASE VALIDATE OK] $phase"
  return 0
}

if [[ "${1:-}" == "__validate_step__" ]]; then
  shift
  source "${WORKDIR}/settings.sh"
  _v_single "$@"
  exit $?
elif [[ "${1:-}" == "__validate_dir__" ]]; then
  shift
  source "${WORKDIR}/settings.sh"
  _v_dir_nonempty "$@"
  exit $?
elif [[ "${1:-}" == "__validate_irfinder__" ]]; then
  shift
  source "${WORKDIR}/settings.sh"
  _v_irfinder_bulk "$@"
  exit $?
elif [[ "${1:-}" == "__validate_phase__" ]]; then
  shift
  source "${WORKDIR}/settings.sh"
  _v_phase "$@"
  exit $?
fi

###############################################################################
#  NORMAL MODE: submit each step and wait for its result before continuing.
###############################################################################

source "${WORKDIR}/settings.sh"

case "${1:-}" in
  "") RUN_PHASE1=1; RUN_PHASE2=1 ;;
  -phase1) RUN_PHASE1=1; RUN_PHASE2=0 ;;
  -phase2) RUN_PHASE1=0; RUN_PHASE2=1 ;;
  *) echo "[ERROR] Unknown option: $1. Use -phase1, -phase2, or no flag." >&2; exit 1 ;;
esac
[[ "$#" -le 1 ]] || { echo "[ERROR] Only one phase option is accepted." >&2; exit 1; }

# Prepare the MHCflurry presentation bundle before submitting Phase 2 jobs.
prepare_mhcflurry_models() (
  if [[ "$MHCFLURRY_DEVICE" != cpu && "$MHCFLURRY_DEVICE" != gpu ]]; then
    echo "[ERROR] Set MHCFLURRY_DEVICE to cpu or gpu in settings.sh." >&2
    return 1
  fi
  source "${WORKDIR}/scripts/mhcflurry_runtime.sh"
  if [[ -z "$MHCFLURRY_CONDA_ENV" ]] && ! mhcflurry_runtime_ready; then
    if [[ "$CHECK_ONLY" == 1 ]]; then
      echo "[INFO] Phase 2 launch will install the pinned MHCflurry runtime at $MHCFLURRY_VENV and check its presentation models."
      return 0
    fi
    install_mhcflurry_runtime
  fi
  activate_mhcflurry_runtime
  check_mhcflurry_runtime

  presentation_path() {
    python -c 'from mhcflurry.downloads import get_default_class1_presentation_models_dir; print(get_default_class1_presentation_models_dir(test_exists=False))'
  }
  presentation_ready() {
    [[ -s "$1/weights.csv" && -s "$1/affinity_predictor/manifest.csv" &&
       -s "$1/processing_predictor_with_flanks/manifest.csv" &&
       -s "$1/processing_predictor_without_flanks/manifest.csv" ]]
  }

  models_dir=$(presentation_path)
  if ! presentation_ready "$models_dir"; then
    if [[ -n "${MHCFLURRY_DEFAULT_CLASS1_PRESENTATION_MODELS_DIR:-}" ]]; then
      echo "[ERROR] The configured MHCflurry presentation bundle is incomplete: $models_dir" >&2
      return 1
    fi
    if [[ "$CHECK_ONLY" == 1 ]]; then
      echo "[INFO] Phase 2 launch will download MHCflurry presentation models to $models_dir"
      return 0
    fi

    # The downloader unpacks in place. Stage it beside the final bundle so other
    # cohorts can only see a complete bundle, even if a download is interrupted.
    bundle_dir="${models_dir%/models}"
    mkdir -p "$(dirname "$bundle_dir")"
    stage_dir=$(mktemp -d "$(dirname "$bundle_dir")/.mhcflurry-XXXXXX")
    trap 'rm -rf -- "$stage_dir"' EXIT
    echo "[INFO] Downloading the MHCflurry presentation bundle for this environment"
    staged_models=$(
      unset MHCFLURRY_DOWNLOADS_DIR
      export MHCFLURRY_DATA_DIR="$stage_dir"
      mhcflurry-downloads fetch models_class1_presentation >&2 || exit 1
      presentation_path
    )
    if ! presentation_ready "$staged_models"; then
      echo "[ERROR] The downloaded MHCflurry presentation bundle is incomplete." >&2
      return 1
    fi
    if ! mv -T -- "${staged_models%/models}" "$bundle_dir" 2>/dev/null && ! presentation_ready "$models_dir"; then
      echo "[ERROR] Cannot install the MHCflurry bundle at $bundle_dir. Check permissions or set MHCFLURRY_DATA_DIR in settings.sh." >&2
      return 1
    fi
  fi
  echo "[INFO] MHCflurry presentation models: $models_dir"
  if [[ "$MHCFLURRY_DEVICE" == cpu && "$CHECK_ONLY" == 0 && "$STAGED_DRIVER" == 0 ]]; then
    check_mhcflurry_cpu_prediction
  fi
)

# Login-node invocation validates first, then submits this same script to SLURM.
check_phase=all
[[ "$RUN_PHASE1" == 0 ]] && check_phase=phase2
[[ "$RUN_PHASE2" == 0 ]] && check_phase=phase1
python3 "${WORKDIR}/scripts/check_inputs.py" "$check_phase"
if [[ "$RUN_PHASE1" == 0 ]]; then
  step_done "12_nmer_generation" || { echo "[ERROR] Run Phase 1 with the corrected GTEx steps before starting Phase 2." >&2; exit 1; }
  _v_phase phase1 || { echo "[ERROR] Phase 1 results are incomplete; run -phase1 first." >&2; exit 1; }
fi
if [[ "$RUN_PHASE2" == 1 ]] && ! step_done "14b_mhcflurry2_analysis_with_flank"; then
  prepare_mhcflurry_models
fi
if [[ "$CHECK_ONLY" == 1 ]]; then exit 0; fi
if [[ "$STAGED_DRIVER" == 0 ]]; then
  mkdir -p "${RUN_DIR}" "${LOG_DIR}"
  submit_args=(--parsable --partition="${MASTER_PARTITION}" --chdir="${COHORT_DIR}"
    --cpus-per-task="${MASTER_CPUS}" --mem="${MASTER_MEM}" --time="${MASTER_TIME}"
    --output="${LOG_DIR}/master_%j.log" "${SCRIPT_PATH}")
  if [[ "$RUN_PHASE2" == 0 ]]; then submit_args+=(-phase1); fi
  if [[ "$RUN_PHASE1" == 0 ]]; then submit_args+=(-phase2); fi
  submit_args+=(--config "${JUGNU_CONFIG_FILE}" --samples "${SAMPLE_SELECTION_FILE}")
  driver_job=$(sbatch "${submit_args[@]}")
  echo "Submitted JuGNu driver ${driver_job} for ${RUN_NAME} after input checks passed."
  echo "Main log: ${LOG_DIR}/master_${driver_job%%;*}.log"
  exit 0
fi

# The compute-node master remains alive while sbatch --wait runs each step.
mkdir -p "${LOG_DIR}"
MASTER_LOG="${LOG_DIR}/master_${SLURM_JOB_ID}.log"
exec >>"${MASTER_LOG}" 2>&1
echo "=== JuGNu ${RUN_NAME}: master ${SLURM_JOB_ID}; requested ${check_phase} ==="
echo "Main log: ${MASTER_LOG}"

# Input preparation runs before phase 1 validation and before any jobs are submitted.
for d in "${TMPDIR}" "${CONDA_PKGS_DIRS}" "${CONDA_CONFIG_DIR}"; do mkdir -p "$d"; done
[[ -z "${MAMBA_MODULE}" ]] || module load "${MAMBA_MODULE}"
[[ -z "${R_MODULE}" ]] || module load "${R_MODULE}"
source "${CONDA_INIT}"
conda activate "${PIPELINE_CONDA_ENV}"
THREADS="${SLURM_CPUS_PER_TASK:-${THREADS}}"
export OMP_NUM_THREADS="$THREADS"
if [[ "$RUN_PHASE1" == 1 && "${AUTO_PREPARE_INPUTS}" == 1 ]]; then
  echo "[START] Input preparation"
  bash "${WORKDIR}/scripts/prepare_inputs.sh" 2>&1 | tee "${LOG_DIR}/00_prepare_inputs_${SLURM_JOB_ID}.log"
  echo "[DONE] Input preparation"
fi

# Check the requested phase inputs before creating or submitting any jobs.
if [[ "$RUN_PHASE1" == 1 ]]; then
  for f in "${SAMPLES_TXT}" "${METADATA_FILE}" "${GTF_FILE}" "${TPM_FILE}" \
           "${STAR_ANNOTATED_SJ_FILE}" "${GTEX_JUNCTION_FILE}" "${GTEX_METADATA_FILE}" \
           "${UNIPROT_FASTA}"; do
    [[ -s "$f" ]] || { echo "[ERROR] Missing/empty input: $f; update config.sh." >&2; exit 1; }
  done
  [[ -d "${STAR_SJ_DIR}" ]] || { echo "[ERROR] Missing STAR_SJ_DIR: ${STAR_SJ_DIR}" >&2; exit 1; }
  if [[ "${ENABLE_IRFINDER}" == 1 ]]; then
    for f in "${IRFINDER_GENOME_FASTA}" "${IRFINDER_GENOME_FASTA}.fai"; do
      [[ -s "$f" ]] || { echo "[ERROR] Missing IR genome input: $f" >&2; exit 1; }
    done
    [[ -d "${BAM_DIR}" ]] || { echo "[ERROR] Missing BAM_DIR: ${BAM_DIR}" >&2; exit 1; }
  fi
fi
if [[ "$RUN_PHASE2" == 1 ]]; then
  [[ -d "${OPTITYPE_OUTPUT_DIR}" ]] || { echo "[ERROR] Missing OPTITYPE_OUTPUT_DIR: ${OPTITYPE_OUTPUT_DIR}" >&2; exit 1; }
  [[ -x "${NETMHCPAN_BIN}" ]] || { echo "[ERROR] Missing executable NETMHCPAN_BIN: ${NETMHCPAN_BIN}" >&2; exit 1; }
  [[ -s "${SAMPLES_TXT}" ]] || { echo "[ERROR] Missing sample list: ${SAMPLES_TXT}" >&2; exit 1; }
fi

for d in "${LOG_DIR}" "${CHECKPOINT_DIR}" "${JOBSCRIPT_DIR}" "${TMPDIR}" \
         "${CONDA_PKGS_DIRS}" "${CONDA_CONFIG_DIR}"; do
  mkdir -p "$d"
done
if [[ "$RUN_PHASE1" == 1 ]]; then
  for d in "${NJ_INTERMEDIATE_DIR}" "${STEP10_OUTPUT_DIR}" "${NJ_OUTPUT_DIR}" \
           "${IR_OUTPUT_DIR}" "${IRFINDER_RESULTS_DIR}" "${STEP11_OUTPUT_DIR}" \
           "${IR_PEPTIDE_OUTPUT_DIR}" "${WT_NATIVE_PEPTIDE_DIR}" "${STEP12_OUTPUT_DIR}" \
           "${NMER_INTERMEDIATE_DIR}" "${NMER_COMPLETE_DIR}" \
           "${NMER_CANCER_SPECIFIC_DIR}" "${BINDING_INPUT_DIR}"; do mkdir -p "$d"; done
fi
if [[ "$RUN_PHASE2" == 1 ]]; then
  for d in "${STEP13_OUTPUT_DIR}" "${STEP13_FIGURES_DIR}" "${STEP14_OUTPUT_DIR}" \
           "${MHCFLURRY_INPUT_DIR}" "${STEP14_FIGURES_DIR}" "${STEP15_OUTPUT_DIR}" \
           "${STEP15_FIGURES_DIR}" "${FINAL_RESULTS_DIR}" "${FINAL_FIGURES_DIR}"; do mkdir -p "$d"; done
fi

echo "=== Submitting JuGNu: phase1=${RUN_PHASE1}, phase2=${RUN_PHASE2} ==="

jobPrev=""

###############################################################################
#  Durable job scripts, not --wrap
#
#  --wrap tells sbatch to stage your command as a script under the compute
#  node's LOCAL /tmp (e.g. /tmp/slurmd/job<id>/slurm_script). On shared HPC
#  that path can get swept by a /tmp cleanup daemon or lost to a node hiccup
#  mid-job, which is what caused:
#      bash: /tmp/slurmd/job22018213/slurm_script: No such file or directory
#  even though the R script itself had already finished successfully.
#
#  write_job_script() instead writes the real script to $WORKDIR/.slurm_jobs/
#  (durable, shared storage), and sbatch submits that file directly. It also
#  means you can `cat .slurm_jobs/<name>.sh` any time to see exactly what a
#  step ran.
###############################################################################

mkdir -p "$JOBSCRIPT_DIR"

write_job_script() {
  local name="$1" body="$2"
  local script_path="${JOBSCRIPT_DIR}/${name}.sh"
  cat > "$script_path" <<EOF
#!/bin/bash
set -euo pipefail
export WORKDIR="${WORKDIR}"
export JUGNU_CONFIG_FILE="${JUGNU_CONFIG_FILE}"
cd "${WORKDIR}"
source "${WORKDIR}/settings.sh"
export THREADS="\${SLURM_CPUS_PER_TASK:-4}"
export OMP_NUM_THREADS="\${THREADS}"
${body}
EOF
  chmod +x "$script_path"
  echo "$script_path"
}

# All existing resource arguments pass through unchanged. Only a successful
# step returns its job ID; failure stops the master before the next submission.
submit_step() {
  local option name="step" output_pattern="" jobid rc=0 step_log
  for option in "$@"; do
    case "$option" in
      --job-name=*) name="${option#*=}" ;;
      --output=*) output_pattern="${option#*=}" ;;
    esac
  done
  echo "[START] ${name}: submitting and waiting for completion" >&2
  if jobid=$(command sbatch --wait "$@"); then
    rc=0
  else
    rc=$?
  fi
  jobid="${jobid%%;*}"
  if [[ ! "$jobid" =~ ^[0-9]+$ ]]; then
    echo "[FAILED] ${name}: Slurm did not return a job ID (exit ${rc})." >&2
    return 1
  fi
  step_log="${output_pattern//%j/${jobid}}"
  printf '\n===== %s | job %s | %s =====\n' "$name" "$jobid" "$step_log" >&2
  if [[ -f "$step_log" ]]; then
    cat "$step_log" >&2
  else
    echo "[LOG] Step log is not available at ${step_log}." >&2
  fi
  if [[ "$rc" -ne 0 ]]; then
    echo "[FAILED] ${name}, job ${jobid}, exit ${rc}. No further steps will be submitted." >&2
    return "$rc"
  fi
  echo "[DONE] ${name}, job ${jobid}" >&2
  printf '%s\n' "$jobid"
}

# submit_job: writes a durable script that runs <command>, then self-validates,
# then touches its checkpoint (set -e means any failed line stops the chain).
# Returns (via stdout, ONLY the job id) so callers can chain --dependency.
submit_job() {
  local name="$1" command="$2" dep="${3:-}"
  local val_dir="${4:-SKIP}" val_pattern="${5:-SKIP}" val_minlines="${6:-2}"
  local checkpoint_name
  checkpoint_name=$(prediction_checkpoint "${7:-$name}")

  local body="$command
bash \"${SCRIPT_PATH}\" __validate_step__ \"$name\" \"$val_dir\" \"$val_pattern\" \"$val_minlines\"
touch \"${CHECKPOINT_DIR}/${checkpoint_name}.done\""

  local script_path
  script_path=$(write_job_script "$name" "$body")

  local jobid
  if [[ -n "$dep" ]]; then
    jobid=$(submit_step --parsable --job-name="$name" --partition="${CPU_PARTITION}" --cpus-per-task=4 --mem-per-cpu=8042 --time=12:00:00 --output="${LOG_DIR}"/${name}_%j.log --dependency=afterok:${dep} "$script_path")
  else
    jobid=$(submit_step --parsable --job-name="$name" --partition="${CPU_PARTITION}" --cpus-per-task=4 --mem-per-cpu=8042 --time=12:00:00 --output="${LOG_DIR}"/${name}_%j.log "$script_path")
  fi
  echo "Completed $name as $jobid (script: $script_path)" >&2
  echo "$jobid"
}

submit_phase_gate() {
  local phase_name="$1" dep="$2"

  local body="bash \"${SCRIPT_PATH}\" __validate_phase__ \"${phase_name}\"
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint "${phase_name}_gate").done\""

  local script_path
  script_path=$(write_job_script "${phase_name}_gate" "$body")

  local jobid
  jobid=$(submit_step --parsable --job-name="${phase_name}_gate" \
    --partition="${CPU_PARTITION}" --cpus-per-task=1 --mem-per-cpu=2000 --time=00:15:00 \
    --output="${LOG_DIR}/${phase_name}_gate_%j.log" \
    --dependency=afterok:${dep} \
    "$script_path")
  echo "Completed ${phase_name}_gate as $jobid (script: $script_path)" >&2
  echo "$jobid"
}

########################################################################
# ============================ PHASE 1 ================================
#   Neojunction Calling + Sequence and N-mer Generation (steps 01-12)
########################################################################

if [[ "$RUN_PHASE1" == 1 ]]; then

if ! step_done "01_tumor_purity"; then
  jobPrev=$(submit_job "01_tumor_purity" "Rscript \"${NEOJUNCTION_DIR}/01_tumor_purity.R\"" "" \
    "${STEP01_OUTPUT_DIR:-SKIP}" 'Selected_Samples\.tsv')
else echo "01_tumor_purity already done."; fi

if ! step_done "02_protein_coding_genes"; then
  jobPrev=$(submit_job "02_protein_coding_genes" "Rscript \"${NEOJUNCTION_DIR}/02_protein_coding_genes.R\"" "$jobPrev" \
    "${STEP02_OUTPUT_DIR:-SKIP}" 'GTF_Protein_Coding_Genes\.txt')
else echo "02_protein_coding_genes already done."; fi

if ! step_done "03_tpm_filter_10"; then
  jobPrev=$(submit_job "03_tpm_filter_10" "Rscript \"${NEOJUNCTION_DIR}/03_tpm_filter_10.R\"" "$jobPrev" \
    "${STEP03_OUTPUT_DIR:-SKIP}" 'GTF_ProteinCoding_Filter[0-9]+\.tsv')
else echo "03_tpm_filter_10 already done."; fi

if ! step_done "04_extract_annot_sj_to_analyze"; then
  jobPrev=$(submit_job "04_extract_annot_sj_to_analyze" "Rscript \"${NEOJUNCTION_DIR}/04_extract_annot_sj_to_analyze.R\"" "$jobPrev" \
    "${STEP04_OUTPUT_DIR:-SKIP}" 'SJ_List_Filtered_by_GTF_ProteinCoding_ExpressedTranscripts\.tsv')
else echo "04_extract_annot_sj_to_analyze already done."; fi

if ! step_done "05a_extract_sj_nonannot_count_min10"; then
  jobPrev=$(submit_job "05a_extract_sj_nonannot_count_min10" "Rscript \"${NEOJUNCTION_DIR}/05a_extract_sj_nonannot.count.min10.R\"" "$jobPrev" \
    "${STEP05_OUTPUT_DIR:-SKIP}" 'SJ_List_NonAnnotated_Candidates_Protein_Coding\.tsv')
else echo "05a_extract_sj_nonannot_count_min10 already done."; fi

if [[ "${ENABLE_IRFINDER}" == "1" ]]; then
if ! step_done "${IR_REF_CHECKPOINT}"; then
  echo "[INFO] Step 05b: Building IRFinder reference..."
  BODY_05B="bash \"${NEOJUNCTION_DIR}/05b_build_irfinder_ref.sh\"
bash \"${SCRIPT_PATH}\" __validate_dir__ 05b_build_irfinder_reference \"${IRFINDER_REF_DIR}\" 5
touch \"${CHECKPOINT_DIR}/${IR_REF_CHECKPOINT}.done\""
  SCRIPT_05B=$(write_job_script "05b_build_irfinder_reference" "$BODY_05B")
  JOB_05B=$(submit_step --parsable --job-name="05b_build_irfinder_reference" \
    --partition="${CPU_PARTITION}" --cpus-per-task=16 --mem=64G --time=4:00:00 \
    --output="${LOG_DIR}"/05b_build_irfinder_ref_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_05B")
  echo "Completed 05b_build_irfinder_reference as $JOB_05B (script: $SCRIPT_05B)"
  jobPrev="$JOB_05B"
else
  echo "05b_build_irfinder_reference already done."
fi

if ! step_done "${IR_RUN_CHECKPOINT}"; then
  echo "[INFO] Step 05c: Submitting IRFinder single sequential job (all samples)..."
  BODY_05C="bash \"${NEOJUNCTION_DIR}/05c_run_irfinder_samples.sh\"
bash \"${SCRIPT_PATH}\" __validate_irfinder__ 05c_run_irfinder_samples \"${IRFINDER_RESULTS_DIR}\" \"${SELECTED_SAMPLES_TXT}\" 1.0
touch \"${CHECKPOINT_DIR}/${IR_RUN_CHECKPOINT}.done\""
  SCRIPT_05C=$(write_job_script "05c_run_irfinder_samples" "$BODY_05C")
  JOB_05C=$(submit_step --parsable --job-name="05c_run_irfinder_samples" \
    --partition="${CPU_PARTITION}" --cpus-per-task=8 --mem=64G --time=48:00:00 \
    --output="${LOG_DIR}"/05c_irfinder_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_05C")
  echo "Completed 05c_run_irfinder_samples as $JOB_05C (script: $SCRIPT_05C)"
  jobPrev="$JOB_05C"
else
  echo "05c_run_irfinder_samples already done."
fi

if ! step_done "${IR_AGG_CHECKPOINT}"; then
  jobPrev=$(submit_job "05d_aggregate_irfinder_results" "Rscript \"${NEOJUNCTION_DIR}/05d_aggregate_irfinder_results.R\"" "$jobPrev" \
    "${IR_OUTPUT_DIR:-SKIP}" 'IR_native\.tsv' 1 "${IR_AGG_CHECKPOINT}")
else echo "05d_aggregate_irfinder_results already done for ${IRFINDER_RUN_TAG}."; fi
if ! step_done "${IR_DEPTH_CHECKPOINT}"; then
  BODY_05E="Rscript \"${NEOJUNCTION_DIR}/05e_IR_depth.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 05e_IR_depth \"${IR_OUTPUT_DIR}\" 'IR_counts\\.tsv' 2
bash \"${SCRIPT_PATH}\" __validate_step__ 05e_IR_matrix \"${IR_OUTPUT_DIR}\" 'IR_matrix\\.tsv' 1"
  if [[ "${IR_MAKE_PLOTS}" == "1" ]]; then
    BODY_05E+=$'\n'"bash \"${SCRIPT_PATH}\" __validate_step__ 05e_IR_sashimi \"${IR_OUTPUT_DIR}/sashimi\" 'IR_sashimi\\.pdf' 1"
  fi
  BODY_05E+=$'\n'"touch \"${CHECKPOINT_DIR}/${IR_DEPTH_CHECKPOINT}.done\""
  SCRIPT_05E=$(write_job_script "05e_IR_depth" "$BODY_05E")
  JOB_05E=$(submit_step --parsable --job-name=05e_IR_depth \
    --partition="${CPU_PARTITION}" --cpus-per-task=4 --mem="${IR_DEPTH_MEM}" --time="${IR_DEPTH_TIME}" \
    --output="${LOG_DIR}"/05e_IR_depth_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} "$SCRIPT_05E")
  echo "Completed 05e_IR_depth as $JOB_05E (script: $SCRIPT_05E)"
  jobPrev="$JOB_05E"
else echo "05e_IR_depth already done for ${IRFINDER_RUN_TAG}."; fi
else
  echo "[INFO] Steps 05b-05e disabled by ENABLE_IRFINDER=0."
fi

if ! step_done "05e_extract_sj_nonannot_count_min10_protein_coding_psr10"; then
  jobPrev=$(submit_job "05e_extract_sj_nonannot_count_min10_protein_coding_psr10" "Rscript \"${NEOJUNCTION_DIR}/05e_extract_sj_nonannot.count.min10_protein.coding_psr10.R\"" "$jobPrev" \
    "${STEP05_OUTPUT_DIR:-SKIP}" 'SJ_PSR_NonAnnotated_Candidates_Protein_Coding\.tsv')
else echo "05e_extract_sj_nonannot_count_min10_protein_coding_psr10 already done."; fi

if ! step_done "06_prep_overlap_table"; then
  jobPrev=$(submit_job "06_prep_overlap_table" "Rscript \"${NEOJUNCTION_DIR}/06_prep_overlap_table.R\"" "$jobPrev" \
    "${STEP06_OUTPUT_DIR:-SKIP}" 'SJ_Overlap_Table\.tsv')
else echo "06_prep_overlap_table already done."; fi

if ! step_done "07_count_depth_freq_judge"; then
  echo "[INFO] Step 07: Submitting with optimized memory allocation (8 CPUs, 128GB)..."
  BODY_07="Rscript \"${NEOJUNCTION_DIR}/07_count_depth_freq_judge.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 07_count_depth_freq_judge \"${STEP07_OUTPUT_DIR:-SKIP}\" 'PSR_Table\.tsv' 1
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 07_count_depth_freq_judge).done\""
  SCRIPT_07=$(write_job_script "07_count_depth_freq_judge" "$BODY_07")
  JOB_07=$(submit_step --parsable --job-name="07_count_depth_freq_judge" \
    --partition="${CPU_PARTITION}" --cpus-per-task=8 --mem=128G --time=12:00:00 \
    --output="${LOG_DIR}"/07_count_depth_freq_judge_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_07")
  echo "Completed 07_count_depth_freq_judge as $JOB_07 (cpus=8, mem=128G, script: $SCRIPT_07)"
  jobPrev="$JOB_07"
else
  echo "07_count_depth_freq_judge already done."
fi

if ! step_done "08_overlap_table_gtex"; then
  jobPrev=$(submit_job "08_overlap_table_gtex" "Rscript \"${NEOJUNCTION_DIR}/08_overlap_table_gtex.R\"" "$jobPrev" \
    "${STEP08_OUTPUT_DIR:-SKIP}" 'GTEx_Step08_Audit\.tsv')
else echo "08_overlap_table_gtex already done."; fi

if ! step_done "09_count_depth_freq_judge_psr_gtex"; then
  jobPrev=$(submit_job "09_count_depth_freq_judge_psr_gtex" "Rscript \"${NEOJUNCTION_DIR}/09_count_depth_freq_judge_psr_gtex.R\"" "$jobPrev" \
    "${STEP09_OUTPUT_DIR:-SKIP}" 'PSR_Retained_Passed_GTEx\.tsv' 1)
else echo "09_count_depth_freq_judge_psr_gtex already done."; fi

if ! step_done "10_extract_neojunctions"; then
  jobPrev=$(submit_job "10_extract_neojunctions" "Rscript \"${NEOJUNCTION_DIR}/10_extract_neojunctions.R\"" "$jobPrev" \
    "${STEP10_OUTPUT_DIR:-SKIP}" 'PSR_Neojunctions\.tsv' 1)
else echo "10_extract_neojunctions already done."; fi

# Final NJ depth/plots and a typed catalogue for the FUTURE Phase 2.
# Step 11 still reads PSR_Neojunctions, so IR is not translated prematurely.
if ! step_done "${NJ_DEPTH_CHECKPOINT}"; then
  BODY_10B=""
  if [[ -n "${NJ_SAMTOOLS_MODULE}" ]]; then
    BODY_10B="module load \"${NJ_SAMTOOLS_MODULE}\""$'\n'
  fi
  BODY_10B+="Rscript \"${NEOJUNCTION_DIR}/10b_NJ_depth.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 10b_NJ_depth \"${NJ_OUTPUT_DIR}\" 'NJ_measurements\\.tsv' 1
bash \"${SCRIPT_PATH}\" __validate_step__ 10b_NJ_matrix \"${NJ_OUTPUT_DIR}\" 'NJ_matrix\\.tsv' 1"
  BODY_10B+=$'\n'"touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint "${NJ_DEPTH_CHECKPOINT}").done\""
  SCRIPT_10B=$(write_job_script "10b_NJ_depth" "$BODY_10B")
  JOB_10B=$(submit_step --parsable --job-name=10b_NJ_depth \
    --partition="${CPU_PARTITION}" --cpus-per-task=4 --mem="${NJ_DEPTH_MEM}" --time="${NJ_DEPTH_TIME}" \
    --output="${LOG_DIR}"/10b_NJ_depth_%j.log ${jobPrev:+--dependency=afterok:${jobPrev}} "$SCRIPT_10B")
  echo "Completed 10b_NJ_depth as $JOB_10B (script: $SCRIPT_10B)"
  jobPrev="$JOB_10B"
else echo "10b_NJ_depth already done."; fi

if ! step_done "${COMBINED_EVENTS_CHECKPOINT}"; then
  jobPrev=$(submit_job "10c_combine_NJ_IR" "Rscript \"${NEOJUNCTION_DIR}/10c_combine_NJ_IR.R\"" "$jobPrev" \
    "${STEP10_OUTPUT_DIR}" 'All_Neojunctions\.tsv' 1 "${COMBINED_EVENTS_CHECKPOINT}")
else echo "10c_combine_NJ_IR already done."; fi


########################################################################
# ===================== SEQUENCE AND N-MER GENERATION ==================
#   Steps 11-12 remain part of phase 1
########################################################################

# ---------------------------------------------------------------------
# Step 11: AA sequence prediction
# ---------------------------------------------------------------------
if ! step_done "${AA_MODEL_CHECKPOINT}"; then
  jobPrev=$(submit_job "11_aaseq_prediction" \
    "Rscript \"${NEOPEPTIDE_DIR}/11_aaseq_prediction.R\"" "$jobPrev" \
    "${STEP11_OUTPUT_DIR:-SKIP}" 'Res_AA_Prediction_Confirmed\.tsv' 1 "${AA_MODEL_CHECKPOINT}")
else echo "11_aaseq_prediction already done with WT model export."; fi

# ---------------------------------------------------------------------
# Step 11b: Full-proteome WT native peptide generation
# Resources: compute, 16 CPUs, 8042MB/cpu (~128G), 4 hours
#   - Tiles UP000005640_9606_combined.fasta (canonical + isoforms)
#     into 8-11mers, deduplicates, writes four _wt.tsv files
#   - Overwrites the junction-level _wt.tsv files from Step 12
#   - Steps 13a and 14a read those exact filenames -- no changes needed
# Outputs:   hlathenalist_msic_08mers_wt.tsv (+ 09/10/11)
#            (all written to OUTPUT_DIR, same dir 13a reads from)
# ---------------------------------------------------------------------
if ! step_done "11b_wt_native_proteome"; then
  echo "[INFO] Step 11b: Generating full-proteome WT peptides (16 CPUs, ~128G, 4h)..."
  BODY_11B="source \"${WORKDIR}/settings.sh\"
Rscript \"${NEOPEPTIDE_DIR}/11b_wt_native_proteome.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 11b_wt_native_proteome \"${WT_NATIVE_PEPTIDE_DIR:-SKIP}\" 'hlathenalist_msic_08mers_wt\.tsv' 2
touch \"${CHECKPOINT_DIR}/11b_wt_native_proteome.done\""
  SCRIPT_11B=$(write_job_script "11b_wt_native_proteome" "$BODY_11B")
  JOB_11B=$(submit_step --parsable --job-name="11b_wt_native_proteome" \
    --partition="${CPU_PARTITION}" --cpus-per-task=16 --mem-per-cpu=8042 --time=4:00:00 \
    --output="${LOG_DIR}"/11b_wt_native_proteome_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_11B")
  echo "Completed 11b_wt_native_proteome as $JOB_11B (cpus=16, ~128G, 4h, script: $SCRIPT_11B)"
  jobPrev="$JOB_11B"
else
  echo "11b_wt_native_proteome already done."
fi

# Sashimi is deliberately after Step 11: A3/A5/type/fs/sc/note and the WT
# exon model are now available. Reuse saved Phase 1 coverage; no BAM rerun.
if [[ "${NJ_MAKE_PLOTS}" == "1" ]]; then
  if ! step_done "${NJ_SASHIMI_CHECKPOINT}"; then
    jobPrev=$(submit_job "11c_NJ_sashimi" "Rscript \"${NEOPEPTIDE_DIR}/11c_NJ_sashimi.R\"" "$jobPrev" \
      "${NJ_OUTPUT_DIR}/sashimi" 'NJ_sashimi\.pdf' 1 "${NJ_SASHIMI_CHECKPOINT}")
  else echo "11c_NJ_sashimi already done."; fi
fi

# Native-frame IR proteins/peptides. NJ translation above remains independent.
if [[ "${ENABLE_IRFINDER}" == "1" && "${IR_PREDICT_PEPTIDES}" == "1" ]]; then
  if ! step_done "${IR_PEPTIDE_CHECKPOINT}"; then
    jobPrev=$(submit_job "11d_IR_peptides" "Rscript \"${NEOPEPTIDE_DIR}/11d_IR_peptides.R\"" "$jobPrev" \
      "${IR_PEPTIDE_OUTPUT_DIR}" 'IR_translation_QC\.tsv' 1 "${IR_PEPTIDE_CHECKPOINT}")
  else echo "11d_IR_peptides already done."; fi
fi

# ---------------------------------------------------------------------
# Step 12: N-mer generation
# ---------------------------------------------------------------------
if ! step_done "12_nmer_generation"; then
  jobPrev=$(submit_job "12_nmer_generation" \
    "Rscript \"${NEOPEPTIDE_DIR}/12_nmer_generation.R\"" "$jobPrev" \
    "${NMER_COMPLETE_DIR:-SKIP}" 'complete_list_all_mers\.tsv')
else echo "12_nmer_generation already done."; fi

if [[ -n "$jobPrev" ]]; then
  jobPrev=$(submit_phase_gate "phase1" "$jobPrev")
else
  _v_phase phase1
fi
fi  # RUN_PHASE1

# Phase 2: binding/presentation prediction and cross-analysis (13-15d).
if [[ "$RUN_PHASE2" == 1 ]]; then

# ---------------------------------------------------------------------
# Step 13a: NetMHCpan 4.2 predictions (ALT + WT, 8-11mers)
# Resources: compute, 24 CPUs, 8042MB/cpu (~192G), 3 days
# Outputs:   netmhcpan_08mer.tsv  (and 09/10/11mer equivalents)
#            netmhcpan_08mer_wt.tsv (and 09/10/11mer equivalents)
# ---------------------------------------------------------------------
if ! step_done "13a_NetMHCPan_analysis"; then
  echo "[INFO] Step 13a: NetMHCpan -- installs on first run, skips if already installed..."
  BODY_13A="bash \"${PRESENTATION_DIR}/13a_NetMHCPan_analysis.sh\"
bash \"${SCRIPT_PATH}\" __validate_step__ 13a_NetMHCPan_analysis \"${STEP13_OUTPUT_DIR:-SKIP}\" 'netmhcpan_08mer\.tsv' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 13a_NetMHCPan_analysis).done\""
  SCRIPT_13A=$(write_job_script "13a_NetMHCPan_analysis" "$BODY_13A")
  JOB_13A=$(submit_step --parsable --job-name="13a_NetMHCPan_analysis" \
    --partition="${CPU_PARTITION}" --cpus-per-task=24 --mem-per-cpu=8042 --time=3-00:00:00 \
    --output="${LOG_DIR}"/13a_NetMHCPan_analysis_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_13A")
  echo "Completed 13a_NetMHCPan_analysis as $JOB_13A (partition=compute, cpus=24, 3 days, script: $SCRIPT_13A)"
  jobPrev="$JOB_13A"
else
  echo "13a_NetMHCPan_analysis already done."
fi

# ---------------------------------------------------------------------
# Step 13b: Select top allele per peptide from NetMHCpan SB candidates
# Resources: compute, 8 CPUs, 8042MB/cpu (~64G), 2 hours
#   - Loads all 4 n-mer lengths (ALT + WT)
#   - Filters to binder == "<= SB", picks lowest EL rank per peptide
# Outputs:   netmhcpan_08mer_selected_alleles.tsv  (+ 09/10/11)
#            netmhcpan_08mer_wt_selected_alleles.tsv (+ 09/10/11)
# ---------------------------------------------------------------------
if ! step_done "13b_select_top_alleles"; then
  echo "[INFO] Step 13b: Selecting top NetMHCpan alleles per peptide (SB only)..."
  BODY_13B="Rscript \"${PRESENTATION_DIR}/13b_select_top_alleles.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 13b_select_top_alleles \"${STEP13_OUTPUT_DIR:-SKIP}\" 'netmhcpan_09mer_selected_alleles\.tsv' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 13b_select_top_alleles).done\""
  SCRIPT_13B=$(write_job_script "13b_select_top_alleles" "$BODY_13B")
  JOB_13B=$(submit_step --parsable --job-name="13b_select_top_alleles" \
    --partition="${CPU_PARTITION}" --cpus-per-task=8 --mem-per-cpu=8042 --time=2:00:00 \
    --output="${LOG_DIR}"/13b_select_top_alleles_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_13B")
  echo "Completed 13b_select_top_alleles as $JOB_13B (cpus=8, ~64G, 2h, script: $SCRIPT_13B)"
  jobPrev="$JOB_13B"
else
  echo "13b_select_top_alleles already done."
fi

# ---------------------------------------------------------------------
# Step 13c: Generate NetMHCpan prediction figures
# Resources: compute, 4 CPUs, 8042MB/cpu (~32G), 1 hour
#   - Histograms and pie charts from 13b selected-allele files
#   - All 4 n-mer lengths, full distribution + top 10 percentile
# Outputs:   PDFs in STEP13_FIGURES_DIR
# ---------------------------------------------------------------------
if ! step_done "13c_generate_figures"; then
  echo "[INFO] Step 13c: Generating NetMHCpan prediction figures..."
  BODY_13C="Rscript \"${PRESENTATION_DIR}/13c_generate_figures.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 13c_generate_figures \"${STEP13_FIGURES_DIR}\" 'histogram_all_09mer_n[0-9]+\.pdf' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 13c_generate_figures).done\""
  SCRIPT_13C=$(write_job_script "13c_generate_figures" "$BODY_13C")
  JOB_13C=$(submit_step --parsable --job-name="13c_generate_figures" \
    --partition="${CPU_PARTITION}" --cpus-per-task=4 --mem-per-cpu=8042 --time=1:00:00 \
    --output="${LOG_DIR}"/13c_generate_figures_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_13C")
  echo "Completed 13c_generate_figures as $JOB_13C (cpus=4, ~32G, 1h, script: $SCRIPT_13C)"
  jobPrev="$JOB_13C"
else
  echo "13c_generate_figures already done."
fi

# ---------------------------------------------------------------------
# Step 14a: MHCflurry input dataframe generation
# Resources: compute, 24 CPUs, 8042MB/cpu (~192G), 12 hours
#   - WT tables are ~196 million rows each -- high memory required
# Outputs:   08mer_mhcflurry_input_wt.csv (+ 09/10/11)
# ---------------------------------------------------------------------
if ! step_done "14a_mhcflurry2_input_df_generation"; then
  echo "[INFO] Step 14a: Submitting with higher memory (WT tables are ~196 million rows each)..."
  BODY_14A="Rscript \"${PRESENTATION_DIR}/14a_mhcflurry2_input_df_generation.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 14a_mhcflurry2_input_df_generation \"${MHCFLURRY_INPUT_DIR:-SKIP}\" '08mer_mhcflurry_input_wt\.csv' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 14a_mhcflurry2_input_df_generation).done\""
  SCRIPT_14A=$(write_job_script "14a_mhcflurry2_input_df_generation" "$BODY_14A")
  JOB_14A=$(submit_step --parsable --job-name="14a_mhcflurry2_input_df_generation" \
    --partition="${CPU_PARTITION}" --cpus-per-task=24 --mem-per-cpu=8042 --time=12:00:00 \
    --output="${LOG_DIR}"/14a_mhcflurry2_input_df_generation_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_14A")
  echo "Completed 14a_mhcflurry2_input_df_generation as $JOB_14A (cpus=24, ~192G, 12h, script: $SCRIPT_14A)"
  jobPrev="$JOB_14A"
else
  echo "14a_mhcflurry2_input_df_generation already done."
fi

# ---------------------------------------------------------------------
# Step 14b: MHCflurry 2.0 predictions with flanks
# CPU is the default. GPU can be selected in settings.sh.
# Outputs: 08mers_flank_mhcflurry.csv (+ 09/10/11, ALT+WT)
# ---------------------------------------------------------------------
if ! step_done "14b_mhcflurry2_analysis_with_flank"; then
  step14b_resources=(--partition="${CPU_PARTITION}" --cpus-per-task=16 --mem-per-cpu=8042 --time=48:00:00)
  if [[ "$MHCFLURRY_DEVICE" == gpu ]]; then
    step14b_resources=(--partition="${GPU_PARTITION}" --gpus-per-node=1 --cpus-per-task=6 --mem=90G --time=7-00:00:00)
  fi
  echo "[INFO] Step 14b: Submitting MHCflurry in $MHCFLURRY_DEVICE mode."
  BODY_14B="bash \"${PRESENTATION_DIR}/14b_mhcflurry2_analysis_with_flank.sh\"
bash \"${SCRIPT_PATH}\" __validate_step__ 14b_mhcflurry2_analysis_with_flank \"${STEP14_OUTPUT_DIR:-SKIP}\" '08mers_flank_mhcflurry_wt\.csv' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 14b_mhcflurry2_analysis_with_flank).done\""
  SCRIPT_14B=$(write_job_script "14b_mhcflurry2_analysis_with_flank" "$BODY_14B")
  JOB_14B=$(submit_step --parsable --job-name="14b_mhcflurry2_analysis_with_flank" \
    "${step14b_resources[@]}" \
    --output="${LOG_DIR}"/14b_mhcflurry2_analysis_with_flank_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_14B")
  echo "Completed 14b_mhcflurry2_analysis_with_flank as $JOB_14B ($MHCFLURRY_DEVICE, script: $SCRIPT_14B)"
  jobPrev="$JOB_14B"
else
  echo "14b_mhcflurry2_analysis_with_flank already done."
fi

# ---------------------------------------------------------------------
# Step 14c: Select top MHCflurry alleles
# Resources: compute, 24 CPUs, 8042MB/cpu (~192G), 2 days
#   - Also loads WT files (17-18GB each), processes one at a time
# Outputs:   mhcflurry_08mer_top.tsv (+ 09/10/11)
# ---------------------------------------------------------------------
if ! step_done "14c_select_top_alleles"; then
  echo "[INFO] Step 14c: Submitting with high memory (now also loads WT files, 17-18GB each)..."
  BODY_14C="Rscript \"${PRESENTATION_DIR}/14c_select_top_alleles.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 14c_select_top_alleles \"${STEP14_OUTPUT_DIR:-SKIP}\" 'mhcflurry_08mer_top\.tsv' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 14c_select_top_alleles).done\""
  SCRIPT_14C=$(write_job_script "14c_select_top_alleles" "$BODY_14C")
  JOB_14C=$(submit_step --parsable --job-name="14c_select_top_alleles" \
    --partition="${CPU_PARTITION}" --cpus-per-task=24 --mem-per-cpu=8042 --time=2-00:00:00 \
    --output="${LOG_DIR}"/14c_select_top_alleles_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_14C")
  echo "Completed 14c_select_top_alleles as $JOB_14C (cpus=24, ~192G, 2 days, script: $SCRIPT_14C)"
  jobPrev="$JOB_14C"
else
  echo "14c_select_top_alleles already done."
fi

# ---------------------------------------------------------------------
# Step 14d: Generate MHCflurry figures
# Resources: compute, 4 CPUs, 8042MB/cpu (~32G), 1 hour
# ---------------------------------------------------------------------
if ! step_done "14d_generate_figures"; then
  jobPrev=$(submit_job "14d_generate_figures" \
    "Rscript \"${PRESENTATION_DIR}/14d_generate_figures.R\"" "$jobPrev")
else echo "14d_generate_figures already done."; fi

# =====================================================================
# Steps 15a-15d: Cross-analysis (NetMHCpan x MHCflurry) -- Concordance
# NOTE: 13a + 14b must BOTH be complete before 15a can run.
#   13a raw TSVs  -> 15a (NetMHCpan all binding levels)
#   14b raw CSVs  -> 15a (MHCflurry full prediction universe)
# =====================================================================

# ---------------------------------------------------------------------
# Step 15a: Concordance cross-analysis (NetMHCpan + MHCflurry)
# Resources: compute, 8 CPUs, 8042MB/cpu (~64G), 4 hours
#   TWO-STEP LOGIC:
#   Step 1: Build WT exclusion set from ALL WT predictions (both tools,
#           any binding level) -- these peptides are removed from ALT.
#   Step 2: Assign concordance tiers to clean ALT set AND WT separately:
#     Tier 1 (High confidence):   NMP EL rank <0.5% AND MHCflurry <500nM
#     Tier 2 (Medium confidence): NMP EL rank <2.0% AND MHCflurry <500nM
#     Tier 3 (Discordant):        Tools disagree -- flagged, kept for ref
# Outputs:   alt_concordance_tier1.tsv  -- both tools strong
#            alt_concordance_tier2.tsv  -- moderate agreement
#            alt_concordance_tier3.tsv  -- discordant
#            alt_concordance_all.tsv    -- all tiers combined
#            wt_concordance_tier1.tsv   -- WT native Tier 1
#            wt_concordance_all.tsv     -- WT all tiers
#            wt_exclusion_peptides.txt  -- excluded WT peptides
#            cross_alg_all_nmers.tsv    -- full join (15b/c/d)
# ---------------------------------------------------------------------
if ! step_done "15a_generate_combined_crossanalysis_dataframes"; then
  echo "[INFO] Step 15a: Building concordance cross-analysis (NMP x MHCflurry)..."
  BODY_15A="Rscript \"${PRESENTATION_DIR}/15a_generate_combined_crossanalysis_dataframes.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 15a_generate_combined_crossanalysis_dataframes \"${STEP15_OUTPUT_DIR:-SKIP}\" 'alt_concordance_all\.tsv' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 15a_generate_combined_crossanalysis_dataframes).done\""
  SCRIPT_15A=$(write_job_script "15a_generate_combined_crossanalysis_dataframes" "$BODY_15A")
  JOB_15A=$(submit_step --parsable --job-name="15a_crossanalysis_df" \
    --partition="${CPU_PARTITION}" --cpus-per-task=8 --mem-per-cpu=8042 --time=4:00:00 \
    --output="${LOG_DIR}"/15a_generate_combined_crossanalysis_dataframes_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_15A")
  echo "Completed 15a_generate_combined_crossanalysis_dataframes as $JOB_15A (cpus=8, ~64G, 4h, script: $SCRIPT_15A)"
  jobPrev="$JOB_15A"
else
  echo "15a_generate_combined_crossanalysis_dataframes already done."
fi

# ---------------------------------------------------------------------
# Step 15b: Plot concordance tier figures (ALT + WT)
# Resources: compute, 4 CPUs, 8042MB/cpu (~32G), 1 hour
#   - Scatter: NMP EL score vs MHCflurry presentation score, by tier
#   - Scatter: NMP EL rank vs MHCflurry affinity (nM) with thresholds
#   - Bar chart: peptide counts per concordance tier
#   (Figures generated for both ALT and WT)
# Outputs:   alt_scatter_ELscore_vs_pres.pdf
#            alt_scatter_ELrank_vs_affinity.pdf
#            alt_barplot_tier_counts.pdf
#            wt_scatter_*.pdf  wt_barplot_*.pdf
#            cross_analysis_summary_nmp_mf.tsv
# ---------------------------------------------------------------------
if ! step_done "15b_plot_cross_analysis"; then
  echo "[INFO] Step 15b: Generating concordance tier figures..."
  BODY_15B="Rscript \"${PRESENTATION_DIR}/15b_plot_cross_analysis.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 15b_plot_cross_analysis \"${STEP15_FIGURES_DIR}\" 'alt_scatter_ELscore_vs_pres\.pdf' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 15b_plot_cross_analysis).done\""
  SCRIPT_15B=$(write_job_script "15b_plot_cross_analysis" "$BODY_15B")
  JOB_15B=$(submit_step --parsable --job-name="15b_plot_cross_analysis" \
    --partition="${CPU_PARTITION}" --cpus-per-task=4 --mem-per-cpu=8042 --time=1:00:00 \
    --output="${LOG_DIR}"/15b_plot_cross_analysis_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_15B")
  echo "Completed 15b_plot_cross_analysis as $JOB_15B (cpus=4, ~32G, 1h, script: $SCRIPT_15B)"
  jobPrev="$JOB_15B"
else
  echo "15b_plot_cross_analysis already done."
fi

# ---------------------------------------------------------------------
# Step 15c: Map n-mers back to neojunctions (ALT all tiers + WT Tier 1)
# Resources: compute, 8 CPUs, 8042MB/cpu (~64G), 2 hours
#   - Loads complete_list_all_mers.tsv (junction reference)
#   - For each unique peptide: str_detect(aa.seq.alt, peptide) to find
#     which junction(s) it originated from -- gets junc.id, type, fs
#   - Runs for ALL ALT tiers (preserves tier label in output)
#   - Also maps WT Tier 1 for native immunopeptidome reference
# Outputs:   alt_neoA_to_neoJ_map.tsv  -- peptide x junction
#            alt_immunogenic_njs.tsv    -- per-junction summary
#            wt_neoA_to_neoJ_map.tsv
#            wt_immunogenic_njs.tsv
# ---------------------------------------------------------------------
if ! step_done "15c_map_nmers_to_nj"; then
  echo "[INFO] Step 15c: Mapping exact generated NJ/IR peptides to their transcript models..."
  BODY_15C="Rscript \"${PRESENTATION_DIR}/15c_map_nmers_to_nj.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 15c_map_nmers_to_nj \"${STEP15_OUTPUT_DIR:-SKIP}\" 'alt_neoA_to_neoJ_map\.tsv' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 15c_map_nmers_to_nj).done\""
  SCRIPT_15C=$(write_job_script "15c_map_nmers_to_nj" "$BODY_15C")
  JOB_15C=$(submit_step --parsable --job-name="15c_map_nmers_to_nj" \
    --partition="${CPU_PARTITION}" --cpus-per-task=8 --mem-per-cpu=8042 --time=2:00:00 \
    --output="${LOG_DIR}"/15c_map_nmers_to_nj_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_15C")
  echo "Completed 15c_map_nmers_to_nj as $JOB_15C (cpus=8, ~64G, 2h, script: $SCRIPT_15C)"
  jobPrev="$JOB_15C"
else
  echo "15c_map_nmers_to_nj already done."
fi

# ---------------------------------------------------------------------
# Step 15d: Matrix + bed files + figures (Tier 1 only)
# Resources: compute, 8 CPUs, 8042MB/cpu (~64G), 2 hours
#   - Uses ONLY Tier 1 (both tools strong) from 15c mapped output
#   - Bed files: ENST_ID|AA_START|AA_END|PEPTIDE|HLA_ALLELES
#     -> immunogenic_peptides.bed  (tumour-specific)
#     -> wt_native_immunogenic_peptides.bed   (native reference)
#   - Matrix: neo_id (peptide|junc.id|allele) x sample (307 samples)
#   - HLA summary, sample summary, figures by NJ type + frameshift
# Outputs:   immunogenic_peptides.bed
#            wt_native_immunogenic_peptides.bed
#            top_neoantigens_matrix.tsv
#            top_neoantigens_long.tsv
#            hla_alleles_summary.tsv
#            sample_neoantigen_summary.tsv
#            PDFs in OUTPUT_DIR/figures/step15
# ---------------------------------------------------------------------
if ! step_done "15d_scores_for_nj_types"; then
  echo "[INFO] Step 15d: Building Tier 1 matrix + bed files + figures..."
  BODY_15D="Rscript \"${PRESENTATION_DIR}/15d_scores_for_nj_types.R\"
bash \"${SCRIPT_PATH}\" __validate_step__ 15d_scores_for_nj_types \"${FINAL_RESULTS_DIR:-SKIP}\" 'top_neoantigens_matrix\.tsv' 2
touch \"${CHECKPOINT_DIR}/$(prediction_checkpoint 15d_scores_for_nj_types).done\""
  SCRIPT_15D=$(write_job_script "15d_scores_for_nj_types" "$BODY_15D")
  JOB_15D=$(submit_step --parsable --job-name="15d_scores_for_nj_types" \
    --partition="${CPU_PARTITION}" --cpus-per-task=8 --mem-per-cpu=8042 --time=2:00:00 \
    --output="${LOG_DIR}"/15d_scores_for_nj_types_%j.log \
    ${jobPrev:+--dependency=afterok:${jobPrev}} \
    "$SCRIPT_15D")
  echo "Completed 15d_scores_for_nj_types as $JOB_15D (cpus=8, ~64G, 2h, script: $SCRIPT_15D)"
  jobPrev="$JOB_15D"
else
  echo "15d_scores_for_nj_types already done."
fi

# ---------------------------------------------------------------------
# Phase 2 gate
# ---------------------------------------------------------------------
if [[ -n "$jobPrev" ]]; then
  jobPrev=$(submit_phase_gate "phase2" "$jobPrev")
else
  _v_phase phase2
fi

fi  # RUN_PHASE2

echo "=== Pipeline completed successfully for ${RUN_NAME} (${check_phase}). ==="
