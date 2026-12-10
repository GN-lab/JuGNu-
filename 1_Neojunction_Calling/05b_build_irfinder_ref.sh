#!/bin/bash

###########################################################################
# Title: "Step 05b: Build IRFinder Reference"
# November 5, 2025 | Updated for compatible STAR 2.7.10a (Python 2.7 compatible) | Gaurav Raichand | The Institute of Cancer Research
#
# Uses paths and release settings from settings.sh. The GENCODE annotation is
# downloaded automatically when absent, normalized to the contig naming of
# the STAR-alignment FASTA, and recorded in a reproducibility manifest.
###########################################################################

set -euo pipefail

WORKDIR="${WORKDIR:-$PWD}"
source "${WORKDIR}/settings.sh"

# The shared settings define the wider JUGNU environment. Start this
# reference-building step with a clean module stack.  The known-good setup for
# this IRFinder environment uses its conda STAR 2.7.10a, not the cluster STAR
# 2.7.11b module (which requires an incompatible GCC 13 libstdc++ runtime).
module purge
source "${CONDA_INIT}"
conda activate "${IRFINDER_CONDA_ENV}"
[[ -z "${BEDTOOLS_MODULE}" ]] || module load "${BEDTOOLS_MODULE}"

# Ensure the STAR bundled in irfinder_env is selected, as in the successful
# GENCODE/GRCh38 reference build.  Allow an explicit override for future runs.
if [[ -z "${IRFINDER_STAR_BIN:-}" ]]; then
  IRFINDER_STAR_BIN="${CONDA_PREFIX}/bin/STAR"
fi
if [[ ! -x "${IRFINDER_STAR_BIN}" ]]; then
  echo "[ERROR] IRFinder STAR executable not found: ${IRFINDER_STAR_BIN}"
  exit 1
fi
export PATH="$(dirname "${IRFINDER_STAR_BIN}"):${PATH}"

command -v IRFinder >/dev/null || { echo "[ERROR] IRFinder is not on PATH"; exit 1; }
command -v bedtools >/dev/null || { echo "[ERROR] bedtools is not on PATH"; exit 1; }
[[ -s "${IRFINDER_GENOME_FASTA}" ]] || {
  echo "[ERROR] Alignment FASTA not found: ${IRFINDER_GENOME_FASTA}"
  exit 1
}

echo "[INFO] === Step 05b: Build IRFinder Reference ==="
echo "[INFO] GENCODE release: ${GENCODE_RELEASE}"
echo "[INFO] GTF URL: ${IRFINDER_GTF_URL}"
echo "[INFO] Alignment FASTA: ${IRFINDER_GENOME_FASTA}"
echo "[INFO] Reference output: ${IRFINDER_REF_DIR}"
echo "[INFO] IRFinder: $(command -v IRFinder)"
if ! star_version="$("${IRFINDER_STAR_BIN}" --version 2>&1)"; then
  echo "[ERROR] STAR is present but cannot run:"
  echo "${star_version}"
  exit 1
fi
star_version="$(head -1 <<< "${star_version}")"
echo "[INFO] STAR: ${star_version}"

if [[ ! -s "${IRFINDER_GTF_GZ}" ]]; then
  echo "[INFO] Downloading GENCODE v${GENCODE_RELEASE} annotation"
  if command -v curl >/dev/null; then
    curl --fail --location --retry 3 \
      --output "${IRFINDER_GTF_GZ}.part" "${IRFINDER_GTF_URL}"
  elif command -v wget >/dev/null; then
    wget --tries=3 --output-document="${IRFINDER_GTF_GZ}.part" \
      "${IRFINDER_GTF_URL}"
  else
    echo "[ERROR] Neither curl nor wget is available"
    exit 1
  fi
  mv "${IRFINDER_GTF_GZ}.part" "${IRFINDER_GTF_GZ}"
fi
gzip -t "${IRFINDER_GTF_GZ}"

if [[ ! -s "${IRFINDER_PREPARED_GTF}" ]]; then
  fasta_contig=$(awk '/^>/ { sub(/^>/, ""); split($0, a, /[[:space:]]+/); print a[1]; exit }' "${IRFINDER_GENOME_FASTA}")
  echo "[INFO] Preparing GTF to match FASTA contig style (${fasta_contig})"

  if [[ "${fasta_contig}" == chr* ]]; then
    strip_chr=0
  else
    strip_chr=1
  fi

  gzip -cd "${IRFINDER_GTF_GZ}" | awk -v strip_chr="${strip_chr}" \
    'BEGIN { FS=OFS="\t" }
     /^#/ { print; next }
     {
       if (strip_chr == 1) {
         sub(/^chr/, "", $1)
         if ($1 == "M") $1 = "MT"
       }
       gsub(/gene_type /, "gene_biotype ", $9)
       gsub(/transcript_type /, "transcript_biotype ", $9)
       print
     }' > "${IRFINDER_PREPARED_GTF}.part"
  mv "${IRFINDER_PREPARED_GTF}.part" "${IRFINDER_PREPARED_GTF}"
fi

if ! awk 'BEGIN { FS="\t" } !/^#/ && $3 == "transcript" && $9 ~ /transcript_biotype "protein_coding"/ { found=1; exit } END { exit !found }' \
  "${IRFINDER_PREPARED_GTF}"; then
  echo "[ERROR] Prepared GTF lacks protein-coding transcript_biotype records"
  exit 1
fi

if [[ -e "${IRFINDER_REF_DIR}" ]]; then
  if [[ -s "${IRFINDER_REF_DIR}/IRFinder/introns.unique.bed" && \
        -s "${IRFINDER_REF_DIR}/IRFinder/ref-cover.bed" ]]; then
    echo "[INFO] Complete reference already exists; skipping rebuild"
    exit 0
  fi
  echo "[ERROR] Incomplete reference directory exists: ${IRFINDER_REF_DIR}"
  echo "[ERROR] Move it aside and rerun. It will not be deleted automatically."
  exit 1
fi

mkdir -p "${IRFINDER_REF_DIR}"
ln -s "$(realpath "${IRFINDER_GENOME_FASTA}")" "${IRFINDER_REF_DIR}/genome.fa"
ln -s "$(realpath "${IRFINDER_PREPARED_GTF}")" "${IRFINDER_REF_DIR}/transcripts.gtf"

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
  IRFinder BuildRefProcess -r "${IRFINDER_REF_DIR}" -t "${THREADS:-16}"
elif [[ "${cli_style}" == "v1" ]]; then
  # IRFinder 1.2.3 accepts only the reference directory for this phase.
  # STAR is resolved from irfinder_env via PATH; -S and -t are unsupported
  # here and cause the generic "-r is required" usage error.
  IRFinder -m BuildRefProcess -r "${IRFINDER_REF_DIR}"
else
  echo "[ERROR] IRFINDER_CLI_STYLE must be auto, v1 or v2"
  exit 1
fi

for required in introns.unique.bed ref-cover.bed ref-sj.ref; do
  [[ -s "${IRFINDER_REF_DIR}/IRFinder/${required}" ]] || {
    echo "[ERROR] Missing reference output: IRFinder/${required}"
    exit 1
  }
done

{
  printf 'GENCODE_RELEASE=%s\n' "${GENCODE_RELEASE}"
  printf 'GENCODE_URL=%s\n' "${IRFINDER_GTF_URL}"
  printf 'GENCODE_GTF=%s\n' "$(realpath "${IRFINDER_GTF_GZ}")"
  printf 'PREPARED_GTF=%s\n' "$(realpath "${IRFINDER_PREPARED_GTF}")"
  printf 'GENOME_FASTA=%s\n' "$(realpath "${IRFINDER_GENOME_FASTA}")"
  printf 'IRFINDER_VERSION=%s\n' "${irfinder_version}"
  printf 'STAR_VERSION=%s\n' "${star_version}"
  printf 'BUILT_AT=%s\n' "$(date --iso-8601=seconds)"
} > "${IRFINDER_REF_DIR}/JUGNU_REFERENCE_MANIFEST.txt"

echo "[SUCCESS] Step 05b complete: ${IRFINDER_REF_DIR}"
