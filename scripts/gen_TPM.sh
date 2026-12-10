#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
WORKDIR="${WORKDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "${WORKDIR}/settings.sh"
[[ -z "${MAMBA_MODULE}" ]] || module load "${MAMBA_MODULE}"
source "${CONDA_INIT}"
conda activate "${PIPELINE_CONDA_ENV}"
[[ -s "${SALMON_TPM_FILE}" ]] || { echo "[ERROR] Missing SALMON_TPM_FILE: ${SALMON_TPM_FILE}" >&2; exit 1; }
mkdir -p "$(dirname "${TPM_FILE}")" "$(dirname "${GENE_TPM_MATRIX_FILE}")" "$(dirname "${GENE_TPM_FILE}")"
python3 "${WORKDIR}/scripts/create_tpm.py"
python3 "${WORKDIR}/scripts/create_gene_tpm.py"
