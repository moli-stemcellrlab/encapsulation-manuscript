#!/bin/bash
#SBATCH --job-name=ms_01_preimp
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=../logs/%x_%j.out
# Usage: bash run_section.slurm [all|00|01|02|03|04|05|06|07]

set -eo pipefail

# Under sbatch this file runs from SLURM's spool directory; --chdir supplies the section directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "${SCRIPT_DIR}/00_prepare_references.py" ] || SCRIPT_DIR="$PWD"
if [ ! -f "${SCRIPT_DIR}/00_prepare_references.py" ]; then
  echo "Cannot locate 01_preimplantation; use run_all.sh or sbatch --chdir=<repo>/01_preimplantation" >&2
  exit 1
fi
cd "$SCRIPT_DIR"

source "${SCRIPT_DIR}/../config.sh"
mkdir -p "$LOG_DIR" "$CACHE_ROOT"
unset RENV_PROFILE
export PYTHONNOUSERSITE=1
export PYTHONHASHSEED=0
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-4}"
export NUMBA_NUM_THREADS="${NUMBA_NUM_THREADS:-4}"

STEP="${1:-all}"
case "$STEP" in
  all|00|01|02|03|04|05|06|07) ;;
  *)
    echo "Invalid step for 01_preimplantation: ${STEP} (expected all or 00-07)" >&2
    exit 1
    ;;
esac

run_prep() (
  activate_conda_env "$PRE_PREP_CONDA_ENV"
  "$@"
)

run_ms() (
  activate_conda_env "$PRE_MS_CONDA_ENV"
  "$@"
)

if [ "$STEP" = "all" ] || [ "$STEP" = "00" ]; then
  run_prep python -s 00_prepare_references.py
fi
if [ "$STEP" = "all" ] || [ "$STEP" = "01" ]; then
  run_prep python -s 01_preprocessing.py --sample all
fi
if [ "$STEP" = "all" ] || [ "$STEP" = "02" ]; then
  run_ms python -s 02_integration.py
fi
if [ "$STEP" = "all" ] || [ "$STEP" = "03" ]; then
  run_ms Rscript --vanilla 03_reference_mapping.R
fi
if [ "$STEP" = "all" ] || [ "$STEP" = "04" ]; then
  run_ms Rscript --vanilla 04_figures.R
fi
if [ "$STEP" = "all" ] || [ "$STEP" = "05" ]; then
  run_ms Rscript --vanilla 05_de_and_enrichment.R
fi
if [ "$STEP" = "all" ] || [ "$STEP" = "06" ]; then
  run_ms Rscript --vanilla 06_hdwgcna.R
fi
if [ "$STEP" = "all" ] || [ "$STEP" = "07" ]; then
  run_ms Rscript --vanilla 07_comparative_figures.R
fi
