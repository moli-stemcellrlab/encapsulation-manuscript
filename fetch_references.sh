#!/usr/bin/env bash
# Fetch and checksum-verify all public third-party references required by Encapsulation_Manuscript:
#   - Petropoulos et al. (2016) E-MTAB-3929 counts + SDRF metadata
#   - Kagawa et al. (2022) GSE177689 counts + metadata
#   - MSigDB KEGG legacy v2024.1.Hs gene sets (GMT)
#   - Xiang et al. (2020) Table S4.1 and Zhao et al. (2025) lineage marker spreadsheets
#   - Zhao et al. (2025) Human Early Embryo Reference Projection bundle (Zenodo 10.5281/zenodo.12189592)
#
# Usage:
#   ./fetch_references.sh [--force] [--keep-archive]
#
# Destination directories come from config.sh / encapsulation_paths.sh:
#   REF_DIR      (default: <repo>/references)
#   ZHAO_REF_DIR (default: $REF_DIR/zhao_2025)

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

FORCE=0
KEEP_ARCHIVE=0

usage() {
  echo "Usage: $0 [--force] [--keep-archive]"
  echo "  --force         Re-download and re-extract even if verified files already exist"
  echo "  --keep-archive  Keep HumanEarlyEmbryoRefProjection.tar.gz after verifying and unpacking"
}

while [ $# -gt 0 ]; do
  case "$1" in
    --force)
      FORCE=1
      shift
      ;;
    --keep-archive)
      KEEP_ARCHIVE=1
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

source "${REPO_ROOT}/config.sh"

for cmd in curl sha256sum md5sum tar; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "Required command not found on PATH: ${cmd}" >&2
    exit 1
  fi
done

mkdir -p "$REF_DIR" "$ZHAO_REF_DIR"
REF_DIR="$(cd "$REF_DIR" && pwd)"
ZHAO_REF_DIR="$(cd "$ZHAO_REF_DIR" && pwd)"

ZHAO_EXTRACT_TMP=""
cleanup_on_exit() {
  if [ -n "$ZHAO_EXTRACT_TMP" ]; then
    rm -rf "$ZHAO_EXTRACT_TMP"
  fi
}
trap cleanup_on_exit EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

echo "Public reference directory: ${REF_DIR}"
echo "Zhao 2025 reference dir:    ${ZHAO_REF_DIR}"

file_sha256() {
  sha256sum "$1" | awk '{print tolower($1)}'
}

file_md5() {
  md5sum "$1" | awk '{print tolower($1)}'
}

# Fetch a single public reference file into REF_DIR with optional local cache fallback and SHA-256 check.
# Usage: fetch_single_file FILENAME EXPECTED_SHA256 URL CACHE_DIR
fetch_single_file() {
  local name="$1" expected="$2" url="$3" cache_dir="${4:-}"
  local dest="${REF_DIR}/${name}"
  local tmp="${dest}.part"
  local actual

  expected="$(printf '%s' "$expected" | tr '[:upper:]' '[:lower:]')"

  if [ "$FORCE" -eq 0 ] && [ -f "$dest" ] && [ -s "$dest" ]; then
    actual="$(file_sha256 "$dest")"
    if [ "$actual" = "$expected" ]; then
      echo "OK (existing): ${dest}"
      return 0
    fi
    echo "Checksum mismatch for existing ${dest} (got ${actual}, expected ${expected}); re-fetching." >&2
    rm -f "$dest"
  fi

  rm -f "$tmp"

  if [ "$FORCE" -eq 0 ] && [ -n "$cache_dir" ] && [ -f "${cache_dir}/${name}" ] && [ -s "${cache_dir}/${name}" ]; then
    echo "Copying cached ${cache_dir}/${name} -> ${dest}"
    cp -p "${cache_dir}/${name}" "$tmp"
    actual="$(file_sha256 "$tmp")"
    if [ "$actual" = "$expected" ]; then
      mv -f "$tmp" "$dest"
      echo "OK (verified from cache): ${dest}"
      return 0
    fi
    echo "WARNING: Cached ${cache_dir}/${name} failed SHA-256 (got ${actual}, expected ${expected}); downloading instead." >&2
    rm -f "$tmp"
  fi

  echo "Downloading ${name} <- ${url}"
  if ! curl -fL --retry 3 --retry-delay 5 --retry-connrefused --connect-timeout 60 --max-time 600 \
    -A "Mozilla/5.0" -o "$tmp" "$url"; then
    rm -f "$tmp"
    echo "ERROR: Failed to download ${name} from ${url}" >&2
    exit 1
  fi

  actual="$(file_sha256 "$tmp")"
  if [ "$actual" != "$expected" ]; then
    rm -f "$tmp"
    echo "ERROR: SHA-256 mismatch for ${name}: got ${actual}, expected ${expected}" >&2
    exit 1
  fi

  mv -f "$tmp" "$dest"
  echo "OK (verified): ${dest}"
}

# Expected MD5 checksums for the 15 files inside HumanEarlyEmbryoRefProjection/HuEm_stable_reference_projection_tool
ZHAO_ZENODO_DOI="https://doi.org/10.5281/zenodo.12189592"
ZHAO_ARCHIVE_NAME="HumanEarlyEmbryoRefProjection.tar.gz"
ZHAO_ARCHIVE_URL="https://zenodo.org/records/12189592/files/HumanEarlyEmbryoRefProjection.tar.gz?download=1"
ZHAO_ARCHIVE_MD5="5b01ac13b3a837745b086269c85f3405"

ZHAO_TOOL_MD5_LINES=(
  "5fb746bf9a7545225d0a09189937f7e8  main.function.R"
  "d99c49e0b5c4edb781460ee1bafe1885  model/model.preload.Rdata"
  "b1bd375139fe8cb5185133149c563394  model/ref.mnn.correct.cal.Rdata"
  "759a895a247c8103ca72531f2e1eafe7  model/ref.raw.data.Rdata"
  "b375be41bf21a5299c7f60751f72695c  model/ref.sce.ob.CS7.rds"
  "7a5192ab263e8798703b4e35fdb1f6d8  model/ref.sce.ob.D3post.rds"
  "99aac9c5411ec46f67ef4c4207ea4bdb  model/ref.sce.ob.Meistermann_2021.rds"
  "6b610076c0c6238cedce3ac7a7e46307  model/ref.sce.ob.SPH2016.rds"
  "d6160e64279d7e691f4805b33db14b7c  model/ref.sce.ob.Yan2013.rds"
  "34449d3063a49a673825223437e7f3fd  model/ref.sce.ob.nBGuo.rds"
  "70e5766151479936b1fe67e6961f9e46  model/ref.sce.ob.rds"
  "932c949ac65fd5b77f0ceb6654eb8be1  model/ref.sce.ob.related.Rdata"
  "fe602326a4da289d3ceab1d9986c29c2  model/stable.ref.fastMNN.umap.model"
  "a52f6ba7283af77bdcee07936cfe7c8f  model/stable.ref.fastMNN.umap.nDim.svm.model.rds"
  "8bac98751d7cf4126208cd75d6ceb207  model/stable.ref.fastMNN.umap.nDimN.model"
)

ZHAO_VERIFY_ERR=""
verify_zhao_tool_dir() {
  local tool_dir="$1"
  local entry expected relpath fullpath actual
  ZHAO_VERIFY_ERR=""
  if [ ! -d "$tool_dir" ]; then
    ZHAO_VERIFY_ERR="directory not found: ${tool_dir}"
    return 1
  fi
  for entry in "${ZHAO_TOOL_MD5_LINES[@]}"; do
    expected="${entry%%  *}"
    relpath="${entry#*  }"
    fullpath="${tool_dir}/${relpath}"
    if [ ! -f "$fullpath" ]; then
      ZHAO_VERIFY_ERR="missing ${relpath}"
      return 1
    fi
    actual="$(file_md5 "$fullpath")"
    if [ "$actual" != "$expected" ]; then
      ZHAO_VERIFY_ERR="MD5 mismatch for ${relpath} (got ${actual}, expected ${expected})"
      return 1
    fi
  done
  return 0
}

curl_zhao_archive() {
  local out_path="$1"
  # Use curl's default User-Agent: Zenodo's WAF returns 403 for bare spoofed "Mozilla/5.0".
  curl -fL --retry 5 --retry-delay 10 --retry-connrefused \
    --connect-timeout 60 --speed-time 120 --speed-limit 1024 -C - \
    -o "$out_path" "$ZHAO_ARCHIVE_URL"
}

fetch_zhao_reference() {
  local target_proj="${ZHAO_REF_DIR}/HumanEarlyEmbryoRefProjection"
  local target_tool="${target_proj}/HuEm_stable_reference_projection_tool"
  local archive="${ZHAO_REF_DIR}/${ZHAO_ARCHIVE_NAME}"
  local archive_part="${archive}.part"
  local extract_tmp="${ZHAO_REF_DIR}/.extract_zhao_$$"
  local staged_proj="" actual is_user_zhao=0 reused_archive=0

  if [ "$ZHAO_REF_DIR" != "${REF_DIR}/zhao_2025" ]; then
    is_user_zhao=1
  fi

  # A ZHAO_REF_DIR set by the user may be a shared unpack holding files beyond the 15 checked
  # here, so this script only ever replaces the copy under the default ${REF_DIR}/zhao_2025.
  if [ "$is_user_zhao" -eq 1 ] && [ -e "$target_proj" ]; then
    if verify_zhao_tool_dir "$target_tool"; then
      if [ "$FORCE" -eq 1 ]; then
        echo "OK (existing, 15 files verified; --force does not replace a user-set ZHAO_REF_DIR): ${target_tool}"
      else
        echo "OK (existing, 15 files verified): ${target_tool}"
      fi
      return 0
    fi
    echo "ERROR: ${target_tool} failed verification (${ZHAO_VERIFY_ERR})." >&2
    echo "ZHAO_REF_DIR is set to ${ZHAO_REF_DIR}, which this script will not overwrite." >&2
    echo "Repair that copy from ${ZHAO_ZENODO_DOI}, or unset ZHAO_REF_DIR to fetch into ${REF_DIR}/zhao_2025." >&2
    exit 1
  fi

  if [ "$FORCE" -eq 0 ] && verify_zhao_tool_dir "$target_tool"; then
    echo "OK (existing, 15 files verified): ${target_tool}"
    return 0
  fi

  if [ "$FORCE" -eq 0 ] && [ -f "$archive" ] && [ -s "$archive" ]; then
    actual="$(file_md5 "$archive")"
    if [ "$actual" = "$ZHAO_ARCHIVE_MD5" ]; then
      echo "Reusing verified archive: ${archive}"
      reused_archive=1
    else
      echo "Archive MD5 mismatch for ${archive} (got ${actual}, expected ${ZHAO_ARCHIVE_MD5}); re-downloading." >&2
      rm -f "$archive"
    fi
  fi

  if [ ! -f "$archive" ] || [ "$FORCE" -eq 1 ]; then
    if [ "$FORCE" -eq 1 ]; then
      rm -f "$archive" "$archive_part"
    fi
    echo "Downloading ${ZHAO_ARCHIVE_NAME} (~483 MB) <- ${ZHAO_ARCHIVE_URL}"
    local had_part=0 dl_ok=0
    if [ -f "$archive_part" ]; then
      had_part=1
    fi
    if curl_zhao_archive "$archive_part"; then
      dl_ok=1
    elif [ "$had_part" -eq 1 ]; then
      echo "Resumed download failed; restarting ${ZHAO_ARCHIVE_NAME} from scratch." >&2
      rm -f "$archive_part"
      if curl_zhao_archive "$archive_part"; then
        dl_ok=1
      fi
    fi
    if [ "$dl_ok" -ne 1 ]; then
      echo "ERROR: Failed to download ${ZHAO_ARCHIVE_NAME} from Zenodo." >&2
      echo "Manual fallback: download ${ZHAO_ARCHIVE_NAME} (MD5: ${ZHAO_ARCHIVE_MD5}) from ${ZHAO_ZENODO_DOI}" >&2
      echo "and place or unpack it under: ${ZHAO_REF_DIR}" >&2
      exit 1
    fi

    actual="$(file_md5 "$archive_part")"
    if [ "$actual" != "$ZHAO_ARCHIVE_MD5" ]; then
      rm -f "$archive_part"
      echo "ERROR: MD5 mismatch for ${ZHAO_ARCHIVE_NAME}: got ${actual}, expected ${ZHAO_ARCHIVE_MD5}" >&2
      exit 1
    fi
    mv -f "$archive_part" "$archive"
    echo "Archive MD5 OK: ${archive}"
  fi

  rm -rf "$extract_tmp"
  mkdir -p "$extract_tmp"
  ZHAO_EXTRACT_TMP="$extract_tmp"

  echo "Unpacking ${archive}..."
  tar -xzf "$archive" -C "$extract_tmp"

  if [ -f "${extract_tmp}/HumanEarlyEmbryoRefProjection/HuEm_stable_reference_projection_tool/main.function.R" ]; then
    staged_proj="${extract_tmp}/HumanEarlyEmbryoRefProjection"
  elif [ -f "${extract_tmp}/HuEm_stable_reference_projection_tool/main.function.R" ]; then
    staged_proj="$extract_tmp"
  else
    local found_tool
    found_tool="$(find "$extract_tmp" -maxdepth 4 -type d -name "HuEm_stable_reference_projection_tool" | head -n 1 || true)"
    if [ -n "$found_tool" ] && [ -f "${found_tool}/main.function.R" ]; then
      staged_proj="$(dirname "$found_tool")"
    fi
  fi

  if [ -z "$staged_proj" ] || ! verify_zhao_tool_dir "${staged_proj}/HuEm_stable_reference_projection_tool"; then
    echo "ERROR: Unpacked ${ZHAO_ARCHIVE_NAME} failed verification (${ZHAO_VERIFY_ERR:-HuEm_stable_reference_projection_tool not found})." >&2
    exit 1
  fi

  rm -rf "$target_proj"
  mv "$staged_proj" "$target_proj"
  rm -rf "$extract_tmp"
  ZHAO_EXTRACT_TMP=""

  if [ "$KEEP_ARCHIVE" -eq 0 ] && [ "$reused_archive" -eq 0 ]; then
    rm -f "$archive"
  fi
  echo "OK (unpacked & verified 15 files): ${target_tool}"
}

echo "=== [1/3] Preimplantation embryo/blastoid references & MSigDB KEGG GMT ==="
fetch_single_file \
  "E-MTAB-3929_counts.txt" \
  "2e39a0f400b91b1058d6eca5a32dbf6c33a60c3eb41611c1e650183a0d96b35e" \
  "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/929/E-MTAB-3929/Files/counts.txt" \
  "${PRE_REF_CACHE_DIR:-}"

fetch_single_file \
  "E-MTAB-3929.sdrf.txt" \
  "f9484c3141391e5dd6a54dd97f60c8f6800ff3d0b2b825a8c9ddce8eb33296e4" \
  "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/929/E-MTAB-3929/Files/E-MTAB-3929.sdrf.txt" \
  "${PRE_REF_CACHE_DIR:-}"

fetch_single_file \
  "GSE177689_counts.RDS.gz" \
  "1960d5a1e3cd9d3e06615b6169d22ea4273e81f2a72a8a60be2b1196119903b9" \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE177nnn/GSE177689/suppl/GSE177689_blastoid.H9.okae_bts5__scRNAseq.unfiltered__counts.RDS.gz" \
  "${PRE_REF_CACHE_DIR:-}"

fetch_single_file \
  "GSE177689_meta.tsv.gz" \
  "905d38018340bac7d01ee5bc75f9eab1010eb85279db3a3bef766f39287fb713" \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE177nnn/GSE177689/suppl/GSE177689_blastoid.H9.okae_bts5__scRNAseq.unfiltered__metadata.tsv.gz" \
  "${PRE_REF_CACHE_DIR:-}"

fetch_single_file \
  "c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt" \
  "06a5d7f82d90a0a6a2e464579d049fc42d279fc23fa9f79a956e56c4a442447f" \
  "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt" \
  "${PRE_REF_CACHE_DIR:-}"

echo "=== [2/3] Postimplantation lineage marker spreadsheets (Xiang 2020, Zhao 2025) ==="
fetch_single_file \
  "41586_2019_1875_MOESM6_ESM.xlsx" \
  "9a75f5b18e709eebbe36bd7efab28affeee57e05b784358d35fb2e523f2860be" \
  "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1875-y/MediaObjects/41586_2019_1875_MOESM6_ESM.xlsx" \
  "${POST_REF_CACHE_DIR:-}"

fetch_single_file \
  "41592_2024_2493_MOESM5_ESM.xls" \
  "48e2ad056bb389d7b8d2de497a2216d82f8be3aafb008c9d43f18e5b2f214a39" \
  "https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-024-02493-2/MediaObjects/41592_2024_2493_MOESM5_ESM.xls" \
  "${POST_REF_CACHE_DIR:-}"

echo "=== [3/3] Human early embryo reference projection bundle (Zhao et al. 2025, Zenodo 12189592) ==="
fetch_zhao_reference

echo "All public references fetched and verified."
