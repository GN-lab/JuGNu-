#!/bin/bash

###########################################################################
# Title: "Step 05c: Run IRFinder on BAMs (Sequential)"
# July 31, 2026 | Gaurav Raichand | The Institute of Cancer Research
#
# Purpose: Detect intron retention in tumor BAM files
#
# Input:  BAM files from nf-core/rnaseq (path from settings.sh STAR_SJ_DIR)
#         IRFinder reference (from Step 05b)
# Output: IRFinder-IR-dir.txt and IRFinder-IR-nondir.txt per sample
#
# Execution: Single SLURM job processing all samples sequentially
###########################################################################

set -euo pipefail

WORKDIR="${WORKDIR:-$PWD}"
source "${WORKDIR}/settings.sh"

source "${CONDA_INIT}"
[[ -z "${MAMBA_MODULE}" ]] || module load "${MAMBA_MODULE}"
[[ -z "${SAMTOOLS_MODULE}" ]] || module load "${SAMTOOLS_MODULE}"
conda activate "${IRFINDER_CONDA_ENV}"

command -v IRFinder >/dev/null || { echo "[ERROR] IRFinder is not on PATH"; exit 1; }
command -v samtools >/dev/null || { echo "[ERROR] samtools is not on PATH"; exit 1; }

BAM_DIR="${BAM_DIR:-$(dirname "${STAR_SJ_DIR}")}"
SAMPLES_FILE="${SELECTED_SAMPLES_TXT}"
THREADS="${THREADS:-8}"

[[ -s "${IRFINDER_REF_DIR}/IRFinder/introns.unique.bed" ]] || {
  echo "[ERROR] IRFinder reference is missing/incomplete: ${IRFINDER_REF_DIR}"
  exit 1
}
[[ -s "${SAMPLES_FILE}" ]] || { echo "[ERROR] Missing samples file: ${SAMPLES_FILE}"; exit 1; }
# Resolve the same cohort/BAM manifest used by 05d. No fixed sample names.
BAM_ROWS=$(python3 - "${SAMPLES_FILE}" "${BAM_DIR}" "${IR_SAMPLE_MANIFEST:-}" <<'PYTHON'
import csv, sys
from pathlib import Path
samples_file, bam_dir, manifest = sys.argv[1:]
ids = [s.strip() for s in Path(samples_file).read_text().splitlines() if s.strip()]
if not ids or len(set(ids)) != len(ids):
    raise SystemExit('Empty or duplicate sample list')
rows = {}
if manifest:
    path = Path(manifest).resolve()
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            sid = row.get('sample', row.get('sample_id', ''))
            if sid not in ids:
                continue
            if not sid or sid in rows or not row.get('bam'):
                raise SystemExit('Manifest requires unique sample and bam values')
            bam = Path(row['bam'])
            rows[sid] = bam if bam.is_absolute() else path.parent / bam
    if set(ids) != set(rows):
        raise SystemExit('IR_SAMPLE_MANIFEST must contain every retained sample')
else:
    for sid in ids:
        matches = [Path(bam_dir) / (sid + suffix) for suffix in
                   ('.markdup.sorted.bam', '.sorted.bam', '.bam')]
        rows[sid] = next((p for p in matches if p.is_file()), None)
for sid in ids:
    bam = rows[sid]
    if '/' in sid or any(c in sid for c in '\\\t\r\n') or bam is None or not bam.is_file():
        raise SystemExit('Invalid sample or missing BAM: ' + sid)
    print(sid + '\t' + str(bam.resolve()))
PYTHON
)
mkdir -p "${IRFINDER_RESULTS_DIR}"

TOTAL_SAMPLES=$(awk 'NF { n++ } END { print n+0 }' "${SAMPLES_FILE}")
echo "[INFO] === Step 05c: IRFinder Cohort Analysis ==="
echo "[INFO] Samples: ${TOTAL_SAMPLES}"
echo "[INFO] BAM directory: ${BAM_DIR}"
echo "[INFO] Reference: ${IRFINDER_REF_DIR}"
echo "[INFO] Results: ${IRFINDER_RESULTS_DIR}"

failures=0
while IFS=$'\t' read -r SAMPLE_ID BAM; do
  SAMPLE_ID="${SAMPLE_ID%$'\r'}"
  [[ -z "${SAMPLE_ID}" ]] && continue

  SAMPLE_OUTPUT="${IRFINDER_RESULTS_DIR}/${SAMPLE_ID}"
  NAMESORTED_BAM="${SAMPLE_OUTPUT}/namesorted.bam"
  mkdir -p "${SAMPLE_OUTPUT}"

  if [[ ! -s "${BAM}" ]]; then
    echo "[ERROR] Missing BAM: ${BAM}"
    failures=$((failures + 1))
    continue
  fi
  if [[ -s "${SAMPLE_OUTPUT}/IRFinder-IR-nondir.txt" && \
        -s "${SAMPLE_OUTPUT}/IRFinder-IR-dir.txt" ]]; then
    echo "[INFO] ${SAMPLE_ID}: complete outputs already exist; skipping"
    continue
  fi

  echo "[INFO] ${SAMPLE_ID}: name-sorting BAM"
  samtools sort -n -@ "${THREADS}" -m 4G -o "${NAMESORTED_BAM}" "${BAM}"

  irfinder_version="$(IRFinder --version 2>&1 || true)"
  cli_style="${IRFINDER_CLI_STYLE}"
  if [[ "${cli_style}" == "auto" ]]; then
    if grep -Eq '(^|[^0-9])2\.[0-9]' <<< "${irfinder_version}"; then
      cli_style="v2"
    else
      cli_style="v1"
    fi
  fi
  if [[ "${cli_style}" == "v2" ]]; then
    IRFinder BAM -r "${IRFINDER_REF_DIR}" -d "${SAMPLE_OUTPUT}" \
      -t "${THREADS}" "${NAMESORTED_BAM}"
  elif [[ "${cli_style}" == "v1" ]]; then
    # IRFinder 1.2.3 uses the legacy syntax documented for BAM mode.  Its
    # parser accepts -m, -r and -d here; passing -t causes the misleading
    # generic "-r is required" error.
    IRFinder -m BAM -r "${IRFINDER_REF_DIR}" -d "${SAMPLE_OUTPUT}" \
      "${NAMESORTED_BAM}"
  else
    echo "[ERROR] IRFINDER_CLI_STYLE must be auto, v1 or v2"
    exit 1
  fi
  rm -f "${NAMESORTED_BAM}"

  if [[ ! -s "${SAMPLE_OUTPUT}/IRFinder-IR-nondir.txt" || \
        ! -s "${SAMPLE_OUTPUT}/IRFinder-IR-dir.txt" ]]; then
    echo "[ERROR] ${SAMPLE_ID}: expected IRFinder outputs are missing"
    failures=$((failures + 1))
  else
    echo "[SUCCESS] ${SAMPLE_ID}"
  fi
done <<< "${BAM_ROWS}"

if (( failures > 0 )); then
  echo "[ERROR] Step 05c failed for ${failures} sample(s)"
  exit 1
fi

echo "[SUCCESS] Step 05c complete: ${TOTAL_SAMPLES}/${TOTAL_SAMPLES} samples"
