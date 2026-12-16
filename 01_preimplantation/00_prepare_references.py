"""Verify fetched public reference datasets (Petropoulos E-MTAB-3929, Kagawa GSE177689, KEGG GMT) and build AnnData objects."""

from __future__ import annotations

import gzip
import hashlib
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helpers  # noqa: E402

REF_FILES = {
    "emtab_counts": "E-MTAB-3929_counts.txt",
    "emtab_sdrf": "E-MTAB-3929.sdrf.txt",
    "gse_counts": "GSE177689_counts.RDS.gz",
    "gse_meta": "GSE177689_meta.tsv.gz",
    "kegg_legacy_gmt": "c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt",
}
# Kagawa et al. (GSE177689) conditions retained for the 4-dataset integration.
GSE_TREATMENTS = {"PALLY_48_hours_LY_48_hours": "96h", "PXGL": "Naive_H9"}
CHECKSUM_FILE = Path(__file__).resolve().parent / "env" / "reference_checksums.sha256"


def resolve_ref_file(filename: str, logger) -> Path:
    path = helpers.REF_DIR / filename
    if path.is_file() and path.stat().st_size > 0:
        logger.info("Using reference file: %s (%d bytes)", path, path.stat().st_size)
        return path
    raise FileNotFoundError(
        f"Missing public reference {path}. "
        "Run ./fetch_references.sh (or ./run_all.sh --fetch-refs) first."
    )


def load_checksums(path: Path) -> dict[str, str]:
    sums = {}
    for line in path.read_text().splitlines():
        if line.strip():
            digest, name = line.split(maxsplit=1)
            sums[name.lstrip("*")] = digest
    return sums


def verify_checksum(path: Path, expected: dict[str, str], logger) -> None:
    if path.name not in expected:
        raise KeyError(f"No checksum recorded for {path.name} in {CHECKSUM_FILE}")
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != expected[path.name]:
        raise ValueError(
            f"{path}: SHA-256 {digest.hexdigest()} does not match {expected[path.name]} in {CHECKSUM_FILE.name}; "
            "re-run ./fetch_references.sh --force to fetch a clean copy"
        )
    logger.info("Checksum OK: %s", path.name)


def _is_int(arr: np.ndarray) -> bool:
    return bool(np.issubdtype(arr.dtype, np.integer) or np.all(np.isfinite(arr) & (arr == np.floor(arr))))


def _find_col(df: pd.DataFrame, target: str) -> str | None:
    cols = {str(c).lower(): c for c in df.columns}
    return target if target in df.columns else cols.get(target.lower())


def _parse_day(val: object) -> str:
    s = "" if pd.isna(val) else str(val).strip()
    m = re.search(r"(?:embryonic\s+)?day\s*([3-7])", s, re.I) or re.search(r"\b(E[3-7])\b", s, re.I)
    if not m:
        return "Unknown"
    return m.group(1).upper() if m.group(1).upper().startswith("E") else f"E{m.group(1)}"


def build_emtab3929(counts_path: Path, sdrf_path: Path, logger) -> tuple[ad.AnnData, bool]:
    # Transpose genes x cells counts to cells x genes and attach SDRF developmental stage.
    counts = pd.read_csv(counts_path, sep="\t", index_col=0)
    vals = counts.to_numpy()
    is_int = _is_int(vals)
    mat = sparse.csr_matrix(vals.T.astype(np.int32 if is_int else np.float32))
    adata = ad.AnnData(X=mat)
    adata.obs_names = counts.columns.astype(str)
    adata.var_names = counts.index.astype(str)
    adata.var_names_make_unique()
    adata.layers["counts"] = mat.copy()

    sdrf = pd.read_csv(sdrf_path, sep="\t", dtype=str)
    obs_set = set(adata.obs_names)
    cands = [c for c in ("Source Name", "Assay Name") if c in sdrf.columns] or list(sdrf.columns)
    id_col = max(cands, key=lambda c: len(set(sdrf[c].dropna().astype(str)) & obs_set))
    meta = sdrf.dropna(subset=[id_col]).drop_duplicates(subset=[id_col]).set_index(id_col).reindex(adata.obs_names)

    stage_col = _find_col(meta, "Characteristics[developmental stage]")
    if stage_col is None:
        raise KeyError("SDRF missing 'Characteristics[developmental stage]'")
    adata.obs["embryonic_day"] = meta[stage_col].map(_parse_day).astype(str)
    adata.obs["cell_type"] = adata.obs["embryonic_day"]
    lin_col = _find_col(meta, "Characteristics[inferred lineage]")
    if lin_col is not None:
        adata.obs["inferred_lineage"] = meta[lin_col].fillna("NA").astype(str)
    logger.info("E-MTAB-3929: %d cells x %d genes (int=%s)", adata.n_obs, adata.n_vars, is_int)
    return adata, is_int


def build_gse177689(rds_path: Path, meta_path: Path, logger) -> tuple[ad.AnnData, bool]:
    os.environ.setdefault("RENV_CONFIG_AUTOLOADER_ENABLED", "FALSE")
    import rpy2.rinterface_lib.embedded as r_embedded

    if not r_embedded.isinitialized():
        r_embedded.set_initoptions(("rpy2", "--quiet", "--no-save", "--no-restore", "--no-init-file"))
    import rpy2.robjects as ro

    with tempfile.TemporaryDirectory() as tmpdir:
        with open(rds_path, "rb") as fh:
            is_gz = fh.read(2) == b"\x1f\x8b"
        if is_gz:
            inner_path = Path(tmpdir) / "gse_counts.RDS"
            with gzip.open(rds_path, "rb") as src, open(inner_path, "wb") as dst:
                shutil.copyfileobj(src, dst)
            ro.globalenv["rds_path"] = str(inner_path)
        else:
            ro.globalenv["rds_path"] = str(rds_path)
        ro.r("""
        suppressPackageStartupMessages(library(Matrix))
        m <- readRDS(rds_path)
        if (is.data.frame(m)) {
          if (ncol(m) >= 2L && !is.numeric(m[[1]])) {
            rn <- as.character(m[[1]])
            m <- as.matrix(m[, -1, drop = FALSE])
            rownames(m) <- make.unique(rn)
          } else {
            m <- as.matrix(m)
          }
        }
        if (is.matrix(m)) {
          storage.mode(m) <- "double"
          m <- Matrix::Matrix(m, sparse = TRUE)
        }
        if (!inherits(m, "dgCMatrix")) {
          m <- methods::as(methods::as(m, "CsparseMatrix"), "dgCMatrix")
        }
        """)
    # Load the R RDS matrix via rpy2; R CSC (genes x cells) maps directly to Python CSR (cells x genes).
    genes, cells = [str(x) for x in ro.r("rownames(m)")], [str(x) for x in ro.r("colnames(m)")]
    nrow, ncol = map(int, ro.r("dim(m)"))
    x = np.asarray(ro.r("m@x"))
    is_int = _is_int(x)
    mat = sparse.csr_matrix(
        (x.astype(np.int32 if is_int else np.float32), np.asarray(ro.r("m@i"), dtype=np.int32), np.asarray(ro.r("m@p"), dtype=np.int32)),
        shape=(ncol, nrow),
    )
    mat.sort_indices()

    meta = pd.read_csv(meta_path, sep="\t", dtype=str)
    cell_set = set(cells)
    overlaps = {c: len(set(meta[c].dropna().astype(str)) & cell_set) for c in meta.columns}
    best_col = max(overlaps, key=overlaps.get, default=None)
    if best_col is not None and overlaps[best_col] > len(set(meta.index.astype(str)) & cell_set):
        meta = meta.dropna(subset=[best_col]).drop_duplicates(subset=[best_col]).set_index(best_col)
    meta.index = meta.index.astype(str)

    treat_col = _find_col(meta, "treatment")
    if treat_col is None:
        raise KeyError("GSE177689 table missing 'treatment' column")
    meta = meta[meta[treat_col].isin(GSE_TREATMENTS)].copy()
    meta["cell_type"] = meta[treat_col].map(GSE_TREATMENTS)
    pos = {c: i for i, c in enumerate(cells)}
    keep = [c for c in cells if c in meta.index]
    if not keep:
        raise RuntimeError("No overlapping cells between GSE177689 RDS colnames and filtered table")
    mat = mat[[pos[c] for c in keep], :].tocsr()

    # Strip Ensembl ID prefixes (e.g. ENSG..._SYMBOL) to match gene symbols.
    ensg_re = re.compile(r"^ENSG[0-9]+(?:\.[0-9]+)?[_-]")
    if genes and float(np.mean([bool(ensg_re.match(g)) for g in genes])) > 0.5:
        genes = [ensg_re.sub("", g) for g in genes]
    adata = ad.AnnData(X=mat, obs=meta.loc[keep].fillna("NA").astype(str))
    adata.obs_names, adata.var_names = pd.Index(keep, dtype=str), pd.Index(genes, dtype=str)
    adata.var_names_make_unique()
    adata.layers["counts"] = mat.copy()
    logger.info("GSE177689: %d cells x %d genes (int=%s)", adata.n_obs, adata.n_vars, is_int)
    return adata, is_int


def checkpoint_dataset(name: str, adata: ad.AnnData, is_int: bool) -> list[dict]:
    rows = []

    def rec(sec: str, fld: str, val: object) -> None:
        rows.append({"dataset": name, "section": sec, "field": fld, "value": val})
    rec("shape", "n_obs", adata.n_obs)
    rec("shape", "n_vars", adata.n_vars)
    rec("counts", "dtype", str(adata.X.dtype))
    rec("counts", "is_integer", bool(is_int))
    for col in ("cell_type", "embryonic_day", "inferred_lineage", "treatment"):
        if col in adata.obs.columns:
            rec("labels", f"{col}_counts", adata.obs[col].value_counts().to_dict())
    return rows


def main() -> None:
    logger, log_fh = helpers.setup_script_env("00_prepare_references")
    try:
        helpers.set_seeds(0)
        paths = {key: resolve_ref_file(fname, logger) for key, fname in REF_FILES.items()}
        checksums = load_checksums(CHECKSUM_FILE)
        for path in paths.values():
            verify_checksum(path, checksums, logger)

        emtab_ad, emtab_int = build_emtab3929(paths["emtab_counts"], paths["emtab_sdrf"], logger)
        emtab_ad.write_h5ad(helpers.OUT_OBJECTS / "00_E-MTAB-3929.h5ad", compression="gzip")
        gse_ad, gse_int = build_gse177689(paths["gse_counts"], paths["gse_meta"], logger)
        gse_ad.write_h5ad(helpers.OUT_OBJECTS / "00_GSE177689.h5ad", compression="gzip")
        rows = checkpoint_dataset("E-MTAB-3929", emtab_ad, emtab_int)
        rows += checkpoint_dataset("GSE177689", gse_ad, gse_int)
        pd.DataFrame(rows).to_csv(helpers.OUT_TABLES / "00_reference_checkpoint.csv", index=False)
        logger.info("00_prepare_references completed successfully.")
    except Exception:
        logger.exception("00_prepare_references failed")
        raise
    finally:
        helpers.log_session_info()
        log_fh.flush()


if __name__ == "__main__":
    main()
