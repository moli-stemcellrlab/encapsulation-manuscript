#!/bin/bash
#SBATCH --job-name=ms_03_across
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=../logs/%x_%j.out

set -eo pipefail

# Under sbatch this file runs from SLURM's spool directory; --chdir supplies the section directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "${SCRIPT_DIR}/01_pseudotime_trajectory.R" ] || SCRIPT_DIR="$PWD"
if [ ! -f "${SCRIPT_DIR}/01_pseudotime_trajectory.R" ]; then
  echo "Cannot locate 03_across_implantation; use run_all.sh or sbatch --chdir=<repo>/03_across_implantation" >&2
  exit 1
fi
cd "$SCRIPT_DIR"

source "${SCRIPT_DIR}/../config.sh"
mkdir -p "$LOG_DIR" "$CACHE_ROOT"
unset RENV_PROFILE
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-8}"

STEP="${1:-all}"


run_across_r() {
  local variant="$1"
  local script="$2"
  require_renv_library
  run_in_container "$ACROSS_SIF" "$ACROSS_R_MODULES" \
    "export OMP_NUM_THREADS='${OMP_NUM_THREADS}' OPENBLAS_NUM_THREADS='${OPENBLAS_NUM_THREADS}'; Rscript '${SCRIPT_DIR}/${script}' --variant '${variant}'"
}

run_ms_r() (
  local variant="$1"
  local script="$2"
  activate_conda_env "$PRE_MS_CONDA_ENV"
  Rscript --vanilla "${SCRIPT_DIR}/${script}" --variant "$variant"
)

run_variant() {
  local variant="$1"
  local step="$2"
  echo "=== 03_across_implantation variant=${variant} step=${step} ==="
  if [ "$step" = "all" ] || [ "$step" = "01" ]; then
    run_across_r "$variant" 01_pseudotime_trajectory.R
  fi
  if [ "$step" = "all" ] || [ "$step" = "02" ]; then
    run_ms_r "$variant" 02_figures.R
  fi
}

case "$STEP" in
  setup)
    restore_renv_library "$ACROSS_SIF" "$ACROSS_R_MODULES"
    ;;
  all|01|02)
    run_variant hatched "$STEP"
    run_variant both "$STEP"
    ;;
  *)
    echo "Invalid step for 03_across_implantation: ${STEP} (expected setup, all, 01, or 02)" >&2
    exit 1
    ;;
esac
