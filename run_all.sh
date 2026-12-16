#!/usr/bin/env bash
# Top-level runner for Encapsulation_Manuscript.
# Usage:
#   ./run_all.sh [--section all|01|02|03|04] [--mode local|slurm] [--outdir DIR] [--fetch-refs] [--smoke-test]
#     --mode local  : execute directly inside the current allocation / shell
#     --mode slurm  : submit sbatch jobs with dependency (01, 02 -> 03; 04 independent)
#     --outdir DIR  : write outputs to DIR and logs to DIR/logs (default: output/ and logs/)
#     --fetch-refs  : download and checksum-verify all public reference datasets into REF_DIR
#     --smoke-test  : verify all 5 environments + run a synthetic 04_imaging demo (~3 min)

set -eo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

SECTION="all"
MODE="local"
OUTDIR=""
FETCH_REFS=0
SMOKE_TEST=0
SECTION_SET=0
MODE_SET=0

usage() {
  echo "Usage: $0 [--section all|01|02|03|04] [--mode local|slurm] [--outdir DIR] [--fetch-refs] [--smoke-test]"
}

while [ $# -gt 0 ]; do
  case "$1" in
    --section)
      SECTION="$2"
      SECTION_SET=1
      shift 2
      ;;
    --mode)
      MODE="$2"
      MODE_SET=1
      shift 2
      ;;
    --outdir)
      OUTDIR="$2"
      shift 2
      ;;
    --fetch-refs)
      FETCH_REFS=1
      shift
      ;;
    --smoke-test)
      SMOKE_TEST=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

case "$SECTION" in
  all|01|02|03|04) ;;
  *) echo "Invalid --section: $SECTION" >&2; exit 1 ;;
esac

case "$MODE" in
  local|slurm) ;;
  *) echo "Invalid --mode: $MODE (expected local or slurm)" >&2; exit 1 ;;
esac

if [ "$FETCH_REFS" -eq 1 ]; then
  if [ "$SMOKE_TEST" -eq 1 ] || [ "$SECTION_SET" -eq 1 ] || [ -n "$OUTDIR" ] || { [ "$MODE_SET" -eq 1 ] && [ "$MODE" != "local" ]; }; then
    echo "--fetch-refs downloads public references locally into REF_DIR and cannot be combined with --smoke-test, --section, --outdir, or --mode slurm." >&2
    exit 1
  fi
  exec bash "${REPO_ROOT}/fetch_references.sh"
fi

if [ "$SMOKE_TEST" -eq 1 ]; then
  if [ "$SECTION_SET" -eq 1 ] || { [ "$MODE_SET" -eq 1 ] && [ "$MODE" != "local" ]; }; then
    echo "--smoke-test runs all five environment checks locally and cannot be combined with --section or --mode slurm." >&2
    exit 1
  fi
  if [ -z "$OUTDIR" ]; then
    OUTDIR="${REPO_ROOT}/output/smoke_test"
  fi
fi

source "${REPO_ROOT}/config.sh"

if [ -n "$OUTDIR" ]; then
  mkdir -p "$OUTDIR"
  OUT_ROOT="$(cd "$OUTDIR" && pwd)"
  LOG_DIR="${OUT_ROOT}/logs"
  CACHE_ROOT="${OUT_ROOT}/.cache"
  R_USER_CACHE_DIR="${CACHE_ROOT}/R"
  R_USER_DATA_DIR="${CACHE_ROOT}/R-data"
  XDG_CACHE_HOME="${CACHE_ROOT}/xdg"
  MPLCONFIGDIR="${CACHE_ROOT}/matplotlib"
  NUMBA_CACHE_DIR="${CACHE_ROOT}/numba"
  export OUT_ROOT LOG_DIR CACHE_ROOT R_USER_CACHE_DIR R_USER_DATA_DIR XDG_CACHE_HOME MPLCONFIGDIR NUMBA_CACHE_DIR
fi

mkdir -p "$LOG_DIR" "$CACHE_ROOT"
echo "Outputs: ${OUT_ROOT}"
echo "Logs:    ${LOG_DIR}"

run_smoke_test() {
  local t_start t_elapsed tests_dir="${REPO_ROOT}/tests"
  t_start="$(date +%s)"
  unset RENV_PROFILE
  export PYTHONNOUSERSITE=1
  export PYTHONHASHSEED=0

  echo "=== Smoke Test [1/5]: 01_preimplantation pre-preprocessing (conda Python + R 4.3.1) ==="
  (
    activate_conda_env "$PRE_PREP_CONDA_ENV"
    Rscript --vanilla "${REPO_ROOT}/01_preimplantation/env/install_extra_r.R" --env pre-preprocessing --check-only
    python -s "${tests_dir}/smoke_pre_preprocessing.py"
  )

  echo "=== Smoke Test [2/5]: 01_preimplantation pre-manuscript (conda R 4.3.3 + Carlito + style export) ==="
  (
    activate_conda_env "$PRE_MS_CONDA_ENV"
    Rscript --vanilla "${REPO_ROOT}/01_preimplantation/env/install_extra_r.R" --env pre-manuscript --check-only
    Rscript --vanilla "${tests_dir}/smoke_pre_manuscript.R"
  )

  echo "=== Smoke Test [3/5]: 02_postimplantation (R 4.4.0 renv + Seurat PCA) ==="
  (
    cd "${REPO_ROOT}/02_postimplantation"
    require_renv_library
    run_in_container "$POST_SIF" "$POST_R_MODULES" \
      "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; Rscript '${tests_dir}/smoke_02_postimplantation.R'"
  )

  echo "=== Smoke Test [4/5]: 03_across_implantation (R 4.4.0 renv + Monocle3 trajectory) ==="
  (
    cd "${REPO_ROOT}/03_across_implantation"
    require_renv_library
    run_in_container "$ACROSS_SIF" "$ACROSS_R_MODULES" \
      "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; Rscript '${tests_dir}/smoke_03_across_implantation.R'"
  )

  echo "=== Smoke Test [5/5]: 04_imaging (R 4.6.1 renv end-to-end synthetic demo) ==="
  (
    cd "${REPO_ROOT}/04_imaging"
    require_renv_library
    run_in_container "$IMG_SIF" "$IMG_R_MODULES" \
      "Rscript '${tests_dir}/make_04_demo_inputs.R'"
    export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
    export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}"
    export IMG_CURVE_CSV="${OUT_ROOT}/demo_inputs/demo_curve_raw_relative_density.csv"
    export IMG_STRAIN_XLSX="${OUT_ROOT}/demo_inputs/demo_strain.xlsx"
    export IMG_FACTIN_XLSX="${OUT_ROOT}/demo_inputs/demo_factin_3groups.xlsx"
    run_in_container "$IMG_SIF" "$IMG_R_MODULES" \
      "Rscript '${REPO_ROOT}/04_imaging/01_permanova.R'"
    run_in_container "$IMG_SIF" "$IMG_R_MODULES" \
      "Rscript '${REPO_ROOT}/04_imaging/02_strain_permutation.R'"
    run_in_container "$IMG_SIF" "$IMG_R_MODULES" \
      "Rscript '${REPO_ROOT}/04_imaging/03_factin_angular_curves.R'"
    run_in_container "$IMG_SIF" "$IMG_R_MODULES" \
      "Rscript '${tests_dir}/verify_04_demo_outputs.R'"
  )

  cat > "${OUT_ROOT}/smoke_test_summary.txt" <<'EOF'
SMOKE_TEST_STATUS=PASS
[1/5] 01_preimplantation pre-preprocessing (conda Python + R 4.3.1): PASS
[2/5] 01_preimplantation pre-manuscript (conda R 4.3.3 + Carlito + style export): PASS
[3/5] 02_postimplantation (R 4.4.0 renv + Seurat PCA): PASS
[4/5] 03_across_implantation (R 4.4.0 renv + Monocle3 trajectory): PASS
[5/5] 04_imaging (R 4.6.1 renv end-to-end synthetic demo): PASS
EOF
  t_elapsed="$(( $(date +%s) - t_start ))"
  echo "SMOKE TEST PASSED (${t_elapsed}s): ${OUT_ROOT}"
}

if [ "$SMOKE_TEST" -eq 1 ]; then
  run_smoke_test
  exit 0
fi

across_hatched_inputs() {
  echo "${OUT_ROOT}/01_preimplantation/objects/01_adata_cap_annotated.h5ad"
  echo "${OUT_ROOT}/02_postimplantation/objects/03_reference_mapping.rds"
  echo "${OUT_ROOT}/02_postimplantation/tables/04_per_cell_manual_annotation.csv"
}

across_inputs() {
  across_hatched_inputs
  echo "${OUT_ROOT}/01_preimplantation/objects/01_adata_uncap_annotated.h5ad"
  echo "${OUT_ROOT}/02_postimplantation/uncapsuled/objects/03_reference_mapping.rds"
}

require_across_inputs() {
  local f missing=0
  while read -r f; do
    if [ ! -f "$f" ]; then
      echo "Missing 03_across_implantation input: $f" >&2
      missing=1
    fi
  done < <(across_inputs)
  if [ "$missing" -ne 0 ]; then
    echo "Run sections 01 and 02 into ${OUT_ROOT} first, or use --section all." >&2
    exit 1
  fi
}

warn_if_across_stale() {
  local cds f input_fn
  for cds in \
    "${OUT_ROOT}/03_across_implantation/objects/01_trajectory_object_w_ref/cds_object.rds" \
    "${OUT_ROOT}/03_across_implantation/both/objects/01_trajectory_object_w_ref/cds_object.rds"; do
    [ -f "$cds" ] || continue
    if [[ "$cds" == */both/* ]]; then
      input_fn=across_inputs
    else
      input_fn=across_hatched_inputs
    fi
    while read -r f; do
      if [ -f "$f" ] && [ "$f" -nt "$cds" ]; then
        echo "WARNING: ${f#"${OUT_ROOT}/"} is newer than ${cds#"${OUT_ROOT}/"}; re-run --section 03." >&2
        break
      fi
    done < <("$input_fn")
  done
}

if [ "$SECTION" = "03" ]; then
  require_across_inputs
fi

if [ "$MODE" = "local" ]; then
  if [ "$SECTION" = "all" ] || [ "$SECTION" = "01" ]; then
    bash "${REPO_ROOT}/01_preimplantation/run_section.slurm" all
  fi
  if [ "$SECTION" = "all" ] || [ "$SECTION" = "02" ]; then
    bash "${REPO_ROOT}/02_postimplantation/run_section.slurm" all
  fi
  if [ "$SECTION" = "all" ] || [ "$SECTION" = "03" ]; then
    bash "${REPO_ROOT}/03_across_implantation/run_section.slurm" all
  fi
  if [ "$SECTION" = "all" ] || [ "$SECTION" = "04" ]; then
    bash "${REPO_ROOT}/04_imaging/run_section.slurm"
  fi
  if [ "$SECTION" = "01" ] || [ "$SECTION" = "02" ]; then
    warn_if_across_stale
  fi
  exit 0
fi

cd "$REPO_ROOT"
sb=(sbatch --parsable --output="${LOG_DIR}/%x_%j.out")

case "$SECTION" in
  01)
    j1="$("${sb[@]}" --chdir="${REPO_ROOT}/01_preimplantation" "${REPO_ROOT}/01_preimplantation/run_section.slurm" all)"
    echo "Submitted 01_preimplantation=${j1}; re-run --section 03 once it finishes."
    ;;
  02)
    j2="$("${sb[@]}" --chdir="${REPO_ROOT}/02_postimplantation" "${REPO_ROOT}/02_postimplantation/run_section.slurm" all)"
    echo "Submitted 02_postimplantation=${j2}; re-run --section 03 once it finishes."
    ;;
  03)
    j3="$("${sb[@]}" --chdir="${REPO_ROOT}/03_across_implantation" "${REPO_ROOT}/03_across_implantation/run_section.slurm" all)"
    echo "Submitted 03_across_implantation=${j3}"
    ;;
  04)
    j4="$("${sb[@]}" --chdir="${REPO_ROOT}/04_imaging" "${REPO_ROOT}/04_imaging/run_section.slurm")"
    echo "Submitted 04_imaging=${j4}"
    ;;
  all)
    j1="$("${sb[@]}" --chdir="${REPO_ROOT}/01_preimplantation" "${REPO_ROOT}/01_preimplantation/run_section.slurm" all)"
    j2="$("${sb[@]}" --chdir="${REPO_ROOT}/02_postimplantation" "${REPO_ROOT}/02_postimplantation/run_section.slurm" all)"
    j3="$("${sb[@]}" --dependency="afterok:${j1}:${j2}" --chdir="${REPO_ROOT}/03_across_implantation" "${REPO_ROOT}/03_across_implantation/run_section.slurm" all)"
    j4="$("${sb[@]}" --chdir="${REPO_ROOT}/04_imaging" "${REPO_ROOT}/04_imaging/run_section.slurm")"
    echo "Submitted SLURM jobs: 01_preimplantation=${j1}, 02_postimplantation=${j2}, 03_across_implantation=${j3} (afterok:${j1}:${j2}), 04_imaging=${j4}"
    ;;
esac
