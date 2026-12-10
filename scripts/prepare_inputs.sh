#!/bin/bash
# Called automatically by run_jugnu.sh for phase 1; can also be run on its own.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
WORKDIR="${WORKDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "${WORKDIR}/settings.sh"
mkdir -p "${INPUT_DIR}"
echo "[INPUTS] Run: ${RUN_NAME}"
echo "[INPUTS] Selection: ${SAMPLE_SELECTION_FILE}"
echo "[INPUTS] Shared references: ${REFERENCE_DIR}"
echo "[INPUTS] Generated inputs: ${INPUT_DIR}"
python3 "${WORKDIR}/scripts/prepare_inputs.py"
python3 "${WORKDIR}/scripts/create_tpm.py"
if [[ "${GENERATE_GENE_TPM}" == 1 ]]; then
  python3 "${WORKDIR}/scripts/create_gene_tpm.py"
fi
