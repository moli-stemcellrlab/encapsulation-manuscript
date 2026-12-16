#!/usr/bin/env bash
# Central configuration for Encapsulation_Manuscript.
# Site-specific paths (inputs, references, containers, conda) live in encapsulation_paths.sh
# (gitignored); copy encapsulation_paths.example.sh to start one. Anything that file leaves
# unset can also come from the environment.

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export REPO_ROOT

# Later files override earlier ones; the repo-local file takes precedence over $HOME.
for _paths_file in \
  "${HOME}/.encapsulation_paths.sh" \
  "${REPO_ROOT}/.encapsulation_paths.sh" \
  "${REPO_ROOT}/encapsulation_paths.sh"; do
  if [ -f "$_paths_file" ]; then
    # shellcheck disable=SC1090
    source "$_paths_file"
  fi
done
unset _paths_file

# Output and log roots
export OUT_ROOT="${OUT_ROOT:-${REPO_ROOT}/output}"
export LOG_DIR="${LOG_DIR:-${REPO_ROOT}/logs}"

# Package caches live under OUT_ROOT, except the shared renv cache under REPO_ROOT/.cache/renv.
export CACHE_ROOT="${CACHE_ROOT:-${OUT_ROOT}/.cache}"
export R_USER_CACHE_DIR="${R_USER_CACHE_DIR:-${CACHE_ROOT}/R}"
export R_USER_DATA_DIR="${R_USER_DATA_DIR:-${CACHE_ROOT}/R-data}"
export RENV_PATHS_ROOT="${RENV_PATHS_ROOT:-${REPO_ROOT}/.cache/renv}"
export CARLITO_FONT_DIR="${CARLITO_FONT_DIR:-${REPO_ROOT}/.cache/fonts/carlito}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${CACHE_ROOT}/xdg}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${CACHE_ROOT}/matplotlib}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${CACHE_ROOT}/numba}"

# Raw inputs
export PRE_INPUT_DIR="${PRE_INPUT_DIR:-}"
export POST_INPUT_DIR="${POST_INPUT_DIR:-}"
export IMG_CURVE_CSV="${IMG_CURVE_CSV:-}"
export IMG_STRAIN_XLSX="${IMG_STRAIN_XLSX:-}"
export IMG_FACTIN_XLSX="${IMG_FACTIN_XLSX:-}"

# Public reference datasets (populated by ./fetch_references.sh or ./run_all.sh --fetch-refs)
export REF_DIR="${REF_DIR:-${REPO_ROOT}/references}"
export ZHAO_REF_DIR="${ZHAO_REF_DIR:-${REF_DIR}/zhao_2025}"
# Optional local caches checked by fetch_references.sh to seed REF_DIR without re-downloading
export PRE_REF_CACHE_DIR="${PRE_REF_CACHE_DIR:-}"
export POST_REF_CACHE_DIR="${POST_REF_CACHE_DIR:-}"

# Software environments and optional tuning
export CONDA_SH="${CONDA_SH:-}"
export PRE_PREP_CONDA_ENV="${PRE_PREP_CONDA_ENV:-pre-preprocessing}"
export PRE_MS_CONDA_ENV="${PRE_MS_CONDA_ENV:-pre-manuscript}"

# Container images (*_SIF) and optional modules/init for renv sections (R 4.4.0 for 02/03; R 4.6.1 for 04).
export POST_SIF="${POST_SIF:-}"
export ACROSS_SIF="${ACROSS_SIF:-}"
export IMG_SIF="${IMG_SIF:-}"
export POST_R_MODULES="${POST_R_MODULES:-}"
export ACROSS_R_MODULES="${ACROSS_R_MODULES:-}"
export IMG_R_MODULES="${IMG_R_MODULES:-}"
export CONTAINER_INIT="${CONTAINER_INIT:-}"
# apptainer or singularity; the first one found on PATH when empty.
export CONTAINER_CMD="${CONTAINER_CMD:-}"
# Optional host font directory (e.g. Calibri), mounted read-only inside --no-home containers.
export FONT_DIR="${FONT_DIR:-}"

# Usage: require_vars NAME... ; exits if any named variable is empty.
require_vars() {
  local v missing=0
  for v in "$@"; do
    if [ -z "${!v:-}" ]; then
      echo "Required setting ${v} is empty; define it in encapsulation_paths.sh (see encapsulation_paths.example.sh)." >&2
      missing=1
    fi
  done
  [ "$missing" -eq 0 ] || exit 1
}

# Usage: activate_conda_env NAME ; activates a conda env whose R sees only its own library.
activate_conda_env() {
  require_vars CONDA_SH
  # shellcheck disable=SC1090
  source "$CONDA_SH"
  conda activate "$1"
  mkdir -p "$XDG_CACHE_HOME"
  # R treats an empty R_LIBS_USER as unset, so point to a missing directory to skip ~/R.
  export R_LIBS_USER="/nonexistent"
  export R_HOME="$CONDA_PREFIX/lib/R"
  export RENV_CONFIG_AUTOLOADER_ENABLED="FALSE"
}

# Usage: run_in_container SIF "MODULES" COMMAND
# Runs COMMAND in the current directory inside SIF (or on the host if SIF is empty).
run_in_container() {
  local sif="$1" modules="$2" cmd="$3" prep="" runner="${CONTAINER_CMD}" c
  local container_home="${CACHE_ROOT}/home"
  local container_xdg_cache="${CACHE_ROOT}/xdg"
  local container_xdg_data="${CACHE_ROOT}/xdg-data"
  local -a extra_args=()
  local -a fwd_vars=(
    REPO_ROOT OUT_ROOT LOG_DIR CACHE_ROOT
    R_USER_CACHE_DIR R_USER_DATA_DIR RENV_PATHS_ROOT
    MPLCONFIGDIR NUMBA_CACHE_DIR
    PRE_INPUT_DIR POST_INPUT_DIR IMG_CURVE_CSV IMG_STRAIN_XLSX IMG_FACTIN_XLSX
    REF_DIR ZHAO_REF_DIR
    OMP_NUM_THREADS OPENBLAS_NUM_THREADS NUMBA_NUM_THREADS
    CRAN_MIRROR BIOC_MIRROR
  )
  local v qv env_exports=""

  [ -n "$CONTAINER_INIT" ] && prep="${CONTAINER_INIT}; "
  [ -n "$modules" ] && prep="${prep}module load ${modules} >/dev/null 2>&1 || { echo 'Could not load modules: ${modules}' >&2; exit 1; }; "
  if [ -z "$sif" ]; then
    if [ -f "${CARLITO_FONT_DIR}/fonts.conf" ]; then
      local fc_q
      printf -v fc_q '%q' "${CARLITO_FONT_DIR}/fonts.conf"
      prep="${prep}if [ -z \"\${FONTCONFIG_FILE:-}\" ]; then export FONTCONFIG_FILE=${fc_q}; fi; "
    fi
    bash -c "${prep}${cmd}"
    return
  fi
  if [ -z "$runner" ]; then
    for c in apptainer singularity; do
      if command -v "$c" >/dev/null 2>&1; then runner="$c"; break; fi
    done
  fi
  if [ -z "$runner" ]; then
    echo "Neither apptainer nor singularity is on PATH; load one or set CONTAINER_CMD." >&2
    exit 1
  fi

  mkdir -p "$OUT_ROOT" "$LOG_DIR" "$container_home" "$container_xdg_cache" "$container_xdg_data" "$RENV_PATHS_ROOT"
  extra_args+=(-B "$REPO_ROOT" -B "$OUT_ROOT" -B "$LOG_DIR" -B "$RENV_PATHS_ROOT")
  case "$REF_DIR" in
    "${REPO_ROOT}"|"${REPO_ROOT}"/*) ;;
    *) [ -d "$REF_DIR" ] && extra_args+=(-B "$REF_DIR") ;;
  esac
  case "${ZHAO_REF_DIR:-}" in
    ""|"${REPO_ROOT}"|"${REPO_ROOT}"/*|"${REF_DIR}"|"${REF_DIR}"/*) ;;
    *) [ -d "$ZHAO_REF_DIR" ] && extra_args+=(-B "$ZHAO_REF_DIR") ;;
  esac
  local -a input_dirs=()
  local d f
  [ -n "${POST_INPUT_DIR:-}" ] && input_dirs+=("$POST_INPUT_DIR")
  for f in "${IMG_CURVE_CSV:-}" "${IMG_STRAIN_XLSX:-}" "${IMG_FACTIN_XLSX:-}"; do
    [ -n "$f" ] && input_dirs+=("$(dirname "$f")")
  done
  local -a bound_dirs=()
  local b seen
  for d in "${input_dirs[@]}"; do
    [ -d "$d" ] || continue
    d="$(cd "$d" && pwd)"
    case "$d" in
      "${REPO_ROOT}"|"${REPO_ROOT}"/*|"${OUT_ROOT}"|"${OUT_ROOT}"/*) continue ;;
      "${REF_DIR}"|"${REF_DIR}"/*) continue ;;
      "${ZHAO_REF_DIR:-/nonexistent}"|"${ZHAO_REF_DIR:-/nonexistent}"/*) continue ;;
    esac
    seen=0
    for b in "${bound_dirs[@]}"; do [ "$b" = "$d" ] && seen=1; done
    if [ "$seen" -eq 0 ]; then
      bound_dirs+=("$d")
      extra_args+=(-B "$d")
    fi
  done
  if [ -n "${FONT_DIR:-}" ]; then
    if [ ! -d "$FONT_DIR" ]; then
      echo "Configured FONT_DIR does not exist: ${FONT_DIR}" >&2
      exit 1
    fi
    extra_args+=(-B "${FONT_DIR}:/usr/local/share/fonts/encapsulation_custom:ro")
  fi
  if [ -n "${GITHUB_PAT:-}" ]; then
    extra_args+=(--env "GITHUB_PAT=${GITHUB_PAT}")
  fi

  # Singularity forbids --env HOME, so export HOME in the shell while letting $PWD/.Rprofile activate renv.
  printf -v env_exports \
    'export HOME=%q XDG_CACHE_HOME=%q XDG_DATA_HOME=%q RENV_CONFIG_USER_PROFILE=FALSE; ' \
    "$container_home" "$container_xdg_cache" "$container_xdg_data"
  for v in "${fwd_vars[@]}"; do
    if [ -n "${!v:-}" ]; then
      printf -v qv '%q' "${!v}"
      env_exports+="export ${v}=${qv}; "
    fi
  done

  "$runner" exec --no-home --cleanenv --pwd "$PWD" "${extra_args[@]}" "$sif" bash -c "${env_exports}${prep}${cmd}"
}

# Usage: restore_renv_library SIF "MODULES" ; installs the section's renv.lock into renv/library.
restore_renv_library() {
  # Ignore Remotes: (monocle3's would replace locked CRAN speedglm) and build C++11 packages (miloR) as C++17 against locked RcppArmadillo.
  local makevars="${CACHE_ROOT}/renv_restore.Makevars"
  mkdir -p "$CACHE_ROOT" "$RENV_PATHS_ROOT"
  printf 'CXX11STD = -std=gnu++17\n' > "$makevars"
  run_in_container "$1" "$2" "unset R_USER_CACHE_DIR R_USER_DATA_DIR; export R_MAKEVARS_USER='${makevars}' RENV_CONFIG_INSTALL_REMOTES=FALSE; Rscript -e 'renv::restore(prompt = FALSE)'"
}

# Usage: require_renv_library ; exits unless the section's renv library has been restored.
require_renv_library() {
  if [ ! -d "${PWD}/renv/library" ]; then
    echo "No R library in ${PWD}/renv; restore it first with: bash run_section.slurm setup" >&2
    exit 1
  fi
}

# Usage: install_carlito_fonts ; downloads SHA-256-verified Carlito TTFs (Calibri fallback) for host-R runs.
install_carlito_fonts() {
  local commit="605c9f29dd5770762bd7ee8ea8ac4ae7664b2b7b"
  local base_url="https://raw.githubusercontent.com/google/fonts/${commit}/ofl/carlito"
  local font_dir cmd entry src dest expected path tmp actual xml_dir
  local -a files=(
    "Carlito-Regular.ttf|Carlito-Regular.ttf|f6418f708baede9789daef5d458c0f53d2a888af9820e8062934e504fedc6595"
    "Carlito-Bold.ttf|Carlito-Bold.ttf|bb5d20f79b82599ec72983597437373a80f2d2085fa91fc144fd74e876a594db"
    "Carlito-Italic.ttf|Carlito-Italic.ttf|0b019225e58d702bfedcbd35c21696769f8ee115cb6343f84c2f240312450d1c"
    "Carlito-BoldItalic.ttf|Carlito-BoldItalic.ttf|b32928186c119599e03ca6a1ffc680fdcb7fac95772f4b95d989cf6cd3861517"
    "OFL.txt|Carlito-OFL.txt|58402f82a7c332a700294988fe7554fbb0a63a8d27ccc1ee3bbc640311990a00"
  )

  for cmd in curl sha256sum; do
    if ! command -v "$cmd" >/dev/null 2>&1; then
      echo "Required command not found on PATH: ${cmd}" >&2
      exit 1
    fi
  done

  mkdir -p "$CARLITO_FONT_DIR"
  font_dir="$(cd "$CARLITO_FONT_DIR" && pwd)"

  for entry in "${files[@]}"; do
    IFS='|' read -r src dest expected <<< "$entry"
    path="${font_dir}/${dest}"
    if [ -f "$path" ] && [ -s "$path" ]; then
      actual="$(sha256sum "$path" | awk '{print tolower($1)}')"
      if [ "$actual" = "$expected" ]; then
        continue
      fi
    fi
    tmp="${path}.part"
    rm -f "$tmp"
    if ! curl -fsSL --retry 3 --retry-delay 5 --connect-timeout 30 --max-time 120 \
      -o "$tmp" "${base_url}/${src}"; then
      rm -f "$tmp"
      echo "Failed to download ${src} from ${base_url}/${src}" >&2
      exit 1
    fi
    actual="$(sha256sum "$tmp" | awk '{print tolower($1)}')"
    if [ "$actual" != "$expected" ]; then
      rm -f "$tmp"
      echo "SHA-256 mismatch for ${src}: got ${actual}, expected ${expected}" >&2
      exit 1
    fi
    mv -f "$tmp" "$path"
  done

  xml_dir="${font_dir//&/&amp;}"
  xml_dir="${xml_dir//</&lt;}"
  xml_dir="${xml_dir//>/&gt;}"
  cat > "${font_dir}/fonts.conf" <<EOF
<?xml version="1.0"?>
<!DOCTYPE fontconfig SYSTEM "fonts.dtd">
<fontconfig>
  <include ignore_missing="yes">/etc/fonts/fonts.conf</include>
  <dir>${xml_dir}</dir>
  <alias>
    <family>Calibri</family>
    <accept><family>Carlito</family></accept>
  </alias>
</fontconfig>
EOF
  if command -v fc-cache >/dev/null 2>&1; then
    FONTCONFIG_FILE="${font_dir}/fonts.conf" fc-cache -f "$font_dir" >/dev/null 2>&1 || true
  fi
  echo "Carlito fallback fonts ready in ${font_dir}"
}
