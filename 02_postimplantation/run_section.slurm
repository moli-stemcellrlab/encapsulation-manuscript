#!/bin/bash
#SBATCH --job-name=ms_02_postimp
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=../logs/%x_%j.out

set -eo pipefail

# Under sbatch this file runs from SLURM's spool directory; --chdir supplies the section directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "${SCRIPT_DIR}/01_import_qc.R" ] || SCRIPT_DIR="$PWD"
if [ ! -f "${SCRIPT_DIR}/01_import_qc.R" ]; then
  echo "Cannot locate 02_postimplantation; use run_all.sh or sbatch --chdir=<repo>/02_postimplantation" >&2
  exit 1
fi
cd "$SCRIPT_DIR"

source "${SCRIPT_DIR}/../config.sh"
mkdir -p "$LOG_DIR" "$CACHE_ROOT"
unset RENV_PROFILE
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-4}"

STEP="${1:-all}"


run_post_r() {
  local sample="$1"
  local script="$2"
  require_renv_library
  run_in_container "$POST_SIF" "$POST_R_MODULES" \
    "export OMP_NUM_THREADS='${OMP_NUM_THREADS}' OPENBLAS_NUM_THREADS='${OPENBLAS_NUM_THREADS}'; Rscript '${SCRIPT_DIR}/${script}' --sample '${sample}'"
}

run_ms_r() (
  local script="$1"
  shift
  activate_conda_env "$PRE_MS_CONDA_ENV"
  Rscript --vanilla "${SCRIPT_DIR}/${script}" "$@"
)

case "$STEP" in
  setup)
    restore_renv_library "$POST_SIF" "$POST_R_MODULES"
    ;;
  all)
    echo "=== 02_postimplantation Hatched scripts 01-04 ==="
    run_post_r hatched 01_import_qc.R
    run_post_r hatched 02_cluster.R
    run_post_r hatched 03_reference_mapping.R
    run_ms_r 04_manual_annotation.R
    echo "=== 02_postimplantation Uncapsuled scripts 01-03 ==="
    run_post_r uncapsuled 01_import_qc.R
    run_post_r uncapsuled 02_cluster.R
    run_post_r uncapsuled 03_reference_mapping.R
    echo "=== 02_postimplantation 05_figures.R (Hatched + Uncapsuled panels) ==="
    run_ms_r 05_figures.R
    ;;
  01)
    run_post_r hatched 01_import_qc.R
    run_post_r uncapsuled 01_import_qc.R
    ;;
  02)
    run_post_r hatched 02_cluster.R
    run_post_r uncapsuled 02_cluster.R
    ;;
  03)
    run_post_r hatched 03_reference_mapping.R
    run_post_r uncapsuled 03_reference_mapping.R
    ;;
  04)
    run_ms_r 04_manual_annotation.R
    ;;
  05)
    run_ms_r 05_figures.R
    ;;
  *)
    echo "Invalid step for 02_postimplantation: ${STEP} (expected setup, all, 01, 02, 03, 04, or 05)" >&2
    exit 1
    ;;
esac
