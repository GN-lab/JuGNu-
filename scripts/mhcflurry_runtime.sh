# shellcheck shell=bash
# JuGNu's MHCflurry software is shared across cohorts.

mhcflurry_runtime_ready() {
  [[ -x "${MHCFLURRY_VENV}/bin/mhcflurry-predict" ]] &&
    cmp -s "${WORKDIR}/scripts/mhcflurry-requirements.txt" "${MHCFLURRY_VENV}/.jugnu-requirements"
}

install_mhcflurry_runtime() (
  mkdir -p -- "$(dirname "$MHCFLURRY_VENV")"
  exec 9>"${MHCFLURRY_VENV}.lock"
  flock -x 9
  if mhcflurry_runtime_ready; then return 0; fi
  source "$CONDA_INIT"
  [[ -z "$MAMBA_MODULE" ]] || module load "$MAMBA_MODULE"
  conda activate "$PIPELINE_CONDA_ENV"
  echo "[INFO] Installing the pinned MHCflurry runtime at $MHCFLURRY_VENV"
  python -m venv "$MHCFLURRY_VENV"
  "${MHCFLURRY_VENV}/bin/python" -m pip install --disable-pip-version-check \
    -r "${WORKDIR}/scripts/mhcflurry-requirements.txt"
  "${MHCFLURRY_VENV}/bin/python" -m pip check
  cp -- "${WORKDIR}/scripts/mhcflurry-requirements.txt" "${MHCFLURRY_VENV}/.jugnu-requirements"
)

activate_mhcflurry_runtime() {
  export PYTHONNOUSERSITE=1
  if [[ -n "$MHCFLURRY_CONDA_ENV" ]]; then
    source "$CONDA_INIT"
    [[ -z "$MAMBA_MODULE" ]] || module load "$MAMBA_MODULE"
    conda activate "$MHCFLURRY_CONDA_ENV"
  else
    if ! mhcflurry_runtime_ready; then
      echo "[ERROR] JuGNu's MHCflurry runtime is missing. Launch Phase 2 with bash run_jugnu.sh to install it." >&2
      return 1
    fi
    source "${MHCFLURRY_VENV}/bin/activate"
    if [[ "$MHCFLURRY_DEVICE" == gpu ]]; then
      local wheel_libs
      wheel_libs=$(python -c 'from pathlib import Path; import sysconfig; print(":".join(str(p) for p in Path(sysconfig.get_path("purelib")).glob("nvidia/*/lib") if p.is_dir()))')
      if [[ -n "$wheel_libs" ]]; then export LD_LIBRARY_PATH="$wheel_libs${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"; fi
    fi
  fi
}

check_mhcflurry_runtime() {
  if ! CUDA_VISIBLE_DEVICES="" python -c 'import tensorflow as tf, tf_keras, mhcflurry; print("[INFO] MHCflurry %s, TensorFlow %s, tf-keras %s" % (mhcflurry.__version__, tf.__version__, tf_keras.__version__))'; then
    echo "[ERROR] MHCflurry could not import TensorFlow and tf-keras. Check MHCFLURRY_CONDA_ENV or leave it empty to use the pinned JuGNu runtime." >&2
    return 1
  fi
}


check_mhcflurry_cpu_prediction() {
  CUDA_VISIBLE_DEVICES="" TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1 python - <<'MHCFLURRY_SMOKE'
from math import isfinite
from mhcflurry import Class1PresentationPredictor

predictor = Class1PresentationPredictor.load()
result = predictor.predict(
    peptides=["ACDEFGHIK"],
    alleles=["HLA-A*02:01"],
    n_flanks=["RRR"],
    c_flanks=["AAA"],
    verbose=0,
)
if len(result) != 1 or not all(
    isfinite(result[column].iloc[0]) for column in ("affinity", "presentation_score")
):
    raise SystemExit("MHCflurry CPU prediction did not return finite scores")
print("[INFO] MHCflurry CPU prediction check passed")
MHCFLURRY_SMOKE
}
