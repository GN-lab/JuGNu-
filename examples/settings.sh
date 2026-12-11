#!/bin/bash

# ==================== EDIT ONCE PER INSTALLATION ====================
# Copy this block over the marked installation block in the main settings.sh.
# Replace every /shared/your-group/... or /opt/... example with an actual path.
# This file is a reference template and is not sourced by JuGNu.
# For each cohort, edit its config.sh and input/samples.txt.

# Shared reference directory. Keep this default if references/ is beside settings.sh.
export REFERENCE_DIR="${REFERENCE_DIR:-${WORKDIR}/references}"

# Conda initialization and main R/Python environment. Use shared filesystem paths.
# Environment settings accept an installed environment name or its absolute path.
export CONDA_INIT="${CONDA_INIT:-/opt/miniconda3/etc/profile.d/conda.sh}"
export PIPELINE_CONDA_ENV="${PIPELINE_CONDA_ENV:-/shared/your-group/conda/envs/jugnu}"
export CONDA_ENVS_DIRS="${CONDA_ENVS_DIRS:-/shared/your-group/conda/envs}"
# Omit the CONDARC assignment if you use Conda's normal configuration lookup.
export CONDARC="${CONDARC:-/shared/your-group/conda/condarc}"
export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-${WORKDIR}/.conda_cache}"
export CONDA_CONFIG_DIR="${CONDA_CONFIG_DIR:-${WORKDIR}/.conda_config}"

# R package library. Python uses python3 on PATH (including before Conda activation).
# Remove this assignment to use the active R installation's normal library lookup.
export R_LIBS_USER="${R_LIBS_USER:-/shared/your-group/R/library}"

# Intron retention tools. For IRFinder 1.2.3, set IRFINDER_CLI_STYLE=v1.
export IRFINDER_CONDA_ENV="${IRFINDER_CONDA_ENV:-irfinder_env}"
# Set v1 or v2 explicitly if automatic detection selects the wrong command style.
export IRFINDER_CLI_STYLE="${IRFINDER_CLI_STYLE:-auto}"
# Optional STAR override. The default uses STAR from the IRFinder environment.
# export IRFINDER_STAR_BIN="/path/to/STAR"

# Phase 2 tools. Point at the NetMHCpan executable and configure any MHCflurry overrides.
export NETMHCPAN_BIN="${NETMHCPAN_BIN:-${WORKDIR}/tools/netMHCpan-4.2/netMHCpan}"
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
