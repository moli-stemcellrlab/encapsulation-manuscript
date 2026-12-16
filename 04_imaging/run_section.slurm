#!/bin/bash
#SBATCH --job-name=ms_04_imaging
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=../logs/%x_%j.out

set -eo pipefail

# Under sbatch this file runs from SLURM's spool directory; --chdir supplies the section directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "${SCRIPT_DIR}/01_permanova.R" ] || SCRIPT_DIR="$PWD"
if [ ! -f "${SCRIPT_DIR}/01_permanova.R" ]; then
  echo "Cannot locate 04_imaging; use run_all.sh or sbatch --chdir=<repo>/04_imaging" >&2
  exit 1
fi
cd "$SCRIPT_DIR"

source "${SCRIPT_DIR}/../config.sh"
mkdir -p "$LOG_DIR" "$CACHE_ROOT"
unset RENV_PROFILE
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}"

STEP="${1:-all}"

run_img_r() {
  local script="$1"
  require_renv_library
  run_in_container "$IMG_SIF" "$IMG_R_MODULES" \
    "export OMP_NUM_THREADS='${OMP_NUM_THREADS}' OPENBLAS_NUM_THREADS='${OPENBLAS_NUM_THREADS}'; Rscript '${SCRIPT_DIR}/${script}'"
}

case "$STEP" in
  setup)
    restore_renv_library "$IMG_SIF" "$IMG_R_MODULES"
    if [ -z "$IMG_SIF" ]; then
      install_carlito_fonts
    fi
    ;;
  all)
    run_img_r 01_permanova.R
    run_img_r 02_strain_permutation.R
    run_img_r 03_factin_angular_curves.R
    ;;
  01)
    run_img_r 01_permanova.R
    ;;
  02)
    run_img_r 02_strain_permutation.R
    ;;
  03)
    run_img_r 03_factin_angular_curves.R
    ;;
  *)
    echo "Invalid step for 04_imaging: ${STEP} (expected setup, all, 01, 02 or 03)" >&2
    exit 1
    ;;
esac
