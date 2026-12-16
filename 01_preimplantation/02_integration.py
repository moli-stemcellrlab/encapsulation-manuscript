"""Pre-integration lineage labels and 4-dataset fastMNN integration."""

from __future__ import annotations

import logging
import os
import sys
from pathlib import Path

os.environ.setdefault("RENV_CONFIG_AUTOLOADER_ENABLED", "FALSE")

import anndata as ad
import numpy as np
import pandas as pd
import rpy2.robjects as ro
import scanpy as sc
import scipy.sparse as sp
from rpy2.robjects import default_converter, numpy2ri
from rpy2.robjects.conversion import localconverter

sys.path.insert(0, str(Path(__file__).resolve().parent))
from helpers import (  # noqa: E402
    BATCH_ORDER,
    MARKERS_INTEGRATED,
    OUT_OBJECTS,
    OUT_TABLES,
    log_session_info,
    set_seeds,
    setup_script_env,
)

CAP_UNCAP_ORDER = ["capsuled", "uncapsuled"]
VALID_CAP_UNCAP_LABELS = {"EPI", "PrE", "TE", "Polar_TE"}
PETROPOULOS_LINEAGE_MAP = {
    "epiblast": "EPI",
    "primitive endoderm": "PrE",
    "trophectoderm": "TE",
    "not applicable": "Unknown",
}
GSE_MIN_COUNTS = 200

FASTMNN_R_SCRIPT = """
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SeuratWrappers)
  library(Matrix)
})
build_dgc <- function(x, idx, ptr, genes, cells) {
  if (length(x) == 0L) {
    m <- Matrix::Matrix(0, nrow = length(genes), ncol = length(cells), sparse = TRUE)
    dimnames(m) <- list(genes, cells)
    return(methods::as(m, "dgCMatrix"))
  }
  Matrix::sparseMatrix(
    i = as.integer(idx) + 1L,
    p = as.integer(ptr),
    x = as.numeric(x),
    dims = c(length(genes), length(cells)),
    dimnames = list(genes, cells)
  )
}
counts_mat <- build_dgc(cnt_x, cnt_i, cnt_p, orig_genes, orig_cells)
logcounts_mat <- build_dgc(log_x, log_i, log_p, orig_genes, orig_cells)
meta_df <- data.frame(row.names = orig_cells, stringsAsFactors = FALSE)
meta_df[[batch_col]] <- as.character(batch_vals)

sc <- SeuratObject::CreateSeuratObject(
  counts = counts_mat, meta.data = meta_df, min.cells = 0, min.features = 0
)
SeuratObject::DefaultAssay(sc) <- "RNA"
if (!inherits(sc[["RNA"]], "Assay5")) sc[["RNA"]] <- as(sc[["RNA"]], "Assay5")
sc[["RNA"]] <- SeuratObject::JoinLayers(sc[["RNA"]])
# Seurat rewrites '_' to '-' in feature names; align logcounts and map back after MNN.
seurat_genes <- rownames(sc[["RNA"]])
if (!identical(rownames(logcounts_mat), seurat_genes)) {
  if (length(seurat_genes) == length(orig_genes) &&
      identical(seurat_genes, make.unique(gsub("_", "-", orig_genes)))) {
    rownames(logcounts_mat) <- seurat_genes
  } else {
    stop("Row name mismatch when populating logcounts layer in Seurat object")
  }
}
sc[["RNA"]] <- SeuratObject::SetAssayData(sc[["RNA"]], layer = "data", new.data = logcounts_mat)
sc$orig.ident <- sc@meta.data[[batch_col]]
SeuratObject::VariableFeatures(sc) <- rownames(sc)

# Run fastMNN directly on pre-computed logcounts without re-normalizing.
set.seed(0)
sc <- SeuratWrappers::RunFastMNN(
  object.list = Seurat::SplitObject(sc, split.by = batch_col),
  features = rownames(sc)
)

mnn_assay <- sc[["mnn.reconstructed"]]
mat <- if (inherits(mnn_assay, "Assay5")) {
  SeuratObject::LayerData(mnn_assay, layer = "data")
} else {
  mnn_assay@data
}
mat <- mat[rownames(mnn_assay), colnames(sc), drop = FALSE]
expr_mnn <- t(as.matrix(mat))
ret_cells <- colnames(mat)
if (length(seurat_genes) == length(orig_genes) && all(rownames(mat) %in% seurat_genes)) {
  gene_map <- stats::setNames(orig_genes, seurat_genes)
  ret_genes <- unname(gene_map[rownames(mat)])
} else {
  ret_genes <- rownames(mat)
}
"""


def load_and_validate(path: Path, batch_name: str, logger: logging.Logger) -> ad.AnnData:
    """Load an input h5ad and verify raw non-negative integer counts."""
    adata = sc.read_h5ad(path)
    adata.var_names_make_unique()
    if not adata.obs_names.is_unique:
        raise ValueError(f"{batch_name}: duplicate obs_names detected in {path.name}")
    if "counts" not in adata.layers:
        raise KeyError(f"{batch_name}: missing layers['counts'] in {path.name}")

    mat = adata.layers["counts"]
    vals = mat.data if sp.issparse(mat) else np.asarray(mat).ravel()
    if vals.size == 0 or np.any(vals < 0) or not np.isfinite(vals).all():
        raise ValueError(f"{batch_name}: layers['counts'] contains negative or non-finite values")
    nz = vals[vals != 0]
    if nz.size == 0 or not np.allclose(nz, np.rint(nz), rtol=0.0, atol=1e-6):
        raise ValueError(f"{batch_name}: layers['counts'] must contain raw integer counts")

    if "orig_barcode" not in adata.obs.columns:
        adata.obs["orig_barcode"] = adata.obs_names.astype(str)
    else:
        adata.obs["orig_barcode"] = adata.obs["orig_barcode"].astype(str)
    per_sample_cols = ["EPI", "PrE", "TE", "Polar TE"] + [c for c in adata.obs.columns if c.startswith("leiden_")]
    adata.obs = adata.obs.drop(columns=per_sample_cols, errors="ignore")
    logger.info("Loaded %s: %d cells x %d genes", batch_name, adata.n_obs, adata.n_vars)
    return adata


def run_fastmnn(adata_hvg: ad.AnnData, batch_col: str, logger: logging.Logger) -> sp.csr_matrix:
    """Run SeuratWrappers::RunFastMNN on single-logged logcounts without re-normalizing."""
    counts_csr = sp.csr_matrix(adata_hvg.layers["counts"], dtype=np.float64, copy=True)
    counts_csr.sum_duplicates()
    counts_csr.sort_indices()
    log_csr = sp.csr_matrix(adata_hvg.layers["logcounts"], dtype=np.float64, copy=True)
    log_csr.sum_duplicates()
    log_csr.sort_indices()

    with localconverter(default_converter + numpy2ri.converter):
        ro.globalenv["cnt_x"] = np.asarray(counts_csr.data, dtype=np.float64)
        ro.globalenv["cnt_i"] = np.asarray(counts_csr.indices, dtype=np.int32)
        ro.globalenv["cnt_p"] = np.asarray(counts_csr.indptr, dtype=np.int32)
        ro.globalenv["log_x"] = np.asarray(log_csr.data, dtype=np.float64)
        ro.globalenv["log_i"] = np.asarray(log_csr.indices, dtype=np.int32)
        ro.globalenv["log_p"] = np.asarray(log_csr.indptr, dtype=np.int32)
        ro.globalenv["orig_genes"] = ro.StrVector(adata_hvg.var_names.astype(str))
        ro.globalenv["orig_cells"] = ro.StrVector(adata_hvg.obs_names.astype(str))
        ro.globalenv["batch_vals"] = ro.StrVector(adata_hvg.obs[batch_col].astype(str))
        ro.globalenv["batch_col"] = batch_col
        ro.r(FASTMNN_R_SCRIPT)

    with localconverter(default_converter + numpy2ri.converter):
        expr_mnn = np.asarray(ro.globalenv["expr_mnn"], dtype=np.float64)
        ret_cells = list(map(str, ro.globalenv["ret_cells"]))
        ret_genes = list(map(str, ro.globalenv["ret_genes"]))

    cell_idx = pd.Index(ret_cells).get_indexer(adata_hvg.obs_names)
    gene_idx = pd.Index(ret_genes).get_indexer(adata_hvg.var_names)
    if (cell_idx < 0).any() or (gene_idx < 0).any():
        raise ValueError("RunFastMNN alignment failed")
    logger.info("RunFastMNN aligned %d cells x %d genes", len(cell_idx), len(gene_idx))
    return sp.csr_matrix(expr_mnn[np.ix_(cell_idx, gene_idx)], dtype=np.float64)


def normalize_hvg_fastmnn(adata_in: ad.AnnData, batch_key: str, logger: logging.Logger) -> ad.AnnData:
    adata_norm = adata_in.copy()
    adata_norm.X = adata_norm.layers["counts"].astype(np.float64).copy()
    sc.pp.normalize_total(adata_norm, target_sum=1e4)
    sc.pp.log1p(adata_norm)
    adata_norm.layers["logcounts"] = adata_norm.X.copy()
    sc.pp.highly_variable_genes(adata_norm, n_top_genes=3000, batch_key=batch_key, flavor="cell_ranger")

    adata_mnn = adata_norm[:, adata_norm.var["highly_variable"]].copy()
    expr_mnn = run_fastmnn(adata_mnn, batch_col=batch_key, logger=logger)
    adata_mnn.layers["mnn"] = expr_mnn
    adata_mnn.X = expr_mnn.copy()

    sc.pp.pca(adata_mnn, random_state=0)
    sc.pp.neighbors(adata_mnn, random_state=0)
    sc.tl.umap(adata_mnn, random_state=0)
    return adata_mnn


def annotate_pre_integration(raw_adatas: dict[str, ad.AnnData], logger: logging.Logger) -> None:
    """Assign manual_celltype on each dataset prior to integration."""
    # 01_preprocessing.py labels for Hatched/Uncapsuled, published labels for E-MTAB-3929, marker-scored clusters for GSE177689.
    score_cols = list(MARKERS_INTEGRATED.keys())
    records: list[dict[str, object]] = []

    def add_record(
        dataset: str,
        source_group: str,
        n_cells: int,
        assigned: str,
        method: str,
        scores: pd.Series | None = None,
    ) -> None:
        row: dict[str, object] = {
            "dataset": dataset,
            "source_group": source_group,
            "n_cells": n_cells,
            "assigned_manual_celltype": assigned,
            "assignment_method": method,
        }
        for col in score_cols:
            row[col] = round(float(scores[col]), 4) if scores is not None else np.nan
        records.append(row)

    for name in BATCH_ORDER:
        adata = raw_adatas[name]
        if name in CAP_UNCAP_ORDER:
            ct = adata.obs["cell_type"].astype(str).str.strip().replace({"Polar TE": "Polar_TE"})
            bad = set(ct.unique()) - VALID_CAP_UNCAP_LABELS
            if bad:
                raise ValueError(f"{name}: unexpected 01_preprocessing.py cell_type values: {sorted(bad)}")
            adata.obs["manual_celltype"] = ct
            for orig_lbl, sub in adata.obs.groupby("cell_type", observed=True):
                add_record(
                    name,
                    str(orig_lbl).strip(),
                    int(len(sub)),
                    str(sub["manual_celltype"].iloc[0]),
                    "preprocessing_cell_type",
                )

        elif name == "E-MTAB-3929":
            lin = adata.obs["inferred_lineage"].astype(str).str.strip()
            bad = set(lin.unique()) - set(PETROPOULOS_LINEAGE_MAP)
            if bad:
                raise ValueError(f"{name}: unexpected inferred_lineage values: {sorted(bad)}")
            adata.obs["manual_celltype"] = lin.map(PETROPOULOS_LINEAGE_MAP).astype(str)
            for orig_lbl, cnt_val in lin.value_counts().items():
                add_record(
                    name,
                    str(orig_lbl),
                    int(cnt_val),
                    PETROPOULOS_LINEAGE_MAP[str(orig_lbl)],
                    "petropoulos_inferred_lineage",
                )

        elif name == "GSE177689":
            cnt = sp.csr_matrix(adata.layers["counts"], dtype=np.float64)
            tot_counts = np.asarray(cnt.sum(axis=1)).ravel()
            keep_mask = tot_counts >= GSE_MIN_COUNTS
            manual = pd.Series("Unknown", index=adata.obs_names, dtype=object)

            n_low = int((~keep_mask).sum())
            if n_low > 0:
                add_record(
                    name,
                    f"total_counts<{GSE_MIN_COUNTS}",
                    n_low,
                    "Unknown",
                    f"low_umi_lt{GSE_MIN_COUNTS}",
                )

            tmp = adata[keep_mask].copy()
            tmp.X = tmp.layers["counts"].astype(np.float64).copy()
            sc.pp.filter_genes(tmp, min_cells=5)
            sc.pp.normalize_total(tmp, target_sum=1e4)
            sc.pp.log1p(tmp)
            sc.pp.highly_variable_genes(tmp, n_top_genes=3000, flavor="seurat")
            sc.pp.pca(tmp, svd_solver="arpack", use_highly_variable=True, random_state=0)
            sc.pp.neighbors(tmp, metric="cosine", random_state=0)
            sc.tl.leiden(tmp, resolution=0.5, key_added="leiden_r0.5", random_state=0)

            for ct_name, genes in MARKERS_INTEGRATED.items():
                present = [g for g in genes if g in tmp.var_names]
                sc.tl.score_genes(tmp, gene_list=present, score_name=ct_name, use_raw=False, random_state=0)

            cluster_scores = tmp.obs.groupby("leiden_r0.5", observed=True)[score_cols].mean()
            score_argmax = cluster_scores.round(2).idxmax(axis=1)
            manual.loc[tmp.obs_names] = tmp.obs["leiden_r0.5"].map(score_argmax.to_dict()).astype(str).values
            adata.obs["manual_celltype"] = manual.astype(str)

            for cl in tmp.obs["leiden_r0.5"].cat.categories:
                cl_mask = tmp.obs["leiden_r0.5"] == cl
                add_record(
                    name,
                    f"leiden_r0.5_{cl}",
                    int(cl_mask.sum()),
                    str(score_argmax.loc[cl]),
                    "pre_integration_marker_argmax",
                    scores=cluster_scores.loc[cl],
                )

        logger.info("Pre-integration manual_celltype (%s): %s", name, adata.obs["manual_celltype"].value_counts().to_dict())

    pd.DataFrame(records).to_csv(OUT_TABLES / "02_cluster_annotation_table.csv", index=False)


def main() -> None:
    logger, log_fh = setup_script_env("02_integration")
    try:
        set_seeds(0)
        sc.settings.verbosity = 2

        inputs = {
            "capsuled": OUT_OBJECTS / "01_adata_cap_annotated.h5ad",
            "uncapsuled": OUT_OBJECTS / "01_adata_uncap_annotated.h5ad",
            "E-MTAB-3929": OUT_OBJECTS / "00_E-MTAB-3929.h5ad",
            "GSE177689": OUT_OBJECTS / "00_GSE177689.h5ad",
        }
        raw_adatas = {k: load_and_validate(p, k, logger) for k, p in inputs.items()}
        annotate_pre_integration(raw_adatas, logger)

        # Concatenate all 4 datasets on shared genes; numeric concat batch codes preserve fastMNN merge order.
        common_genes = sorted(set.intersection(*(set(ad_i.var_names) for ad_i in raw_adatas.values())))
        if len(common_genes) < 5000:
            raise ValueError(f"Unexpectedly small common gene overlap: {len(common_genes)}")
        adata_4_raw = sc.concat(
            [raw_adatas[k][:, common_genes].copy() for k in BATCH_ORDER],
            label="batch",
            join="outer",
            merge="same",
        )
        batch_map = {str(i): name for i, name in enumerate(BATCH_ORDER)}
        adata_4_raw.obs["samples"] = pd.Categorical(
            adata_4_raw.obs["batch"].astype(str).map(batch_map),
            categories=BATCH_ORDER,
            ordered=True,
        )
        adata_mnn = normalize_hvg_fastmnn(adata_4_raw, batch_key="batch", logger=logger)

        adata_mnn.obs["manual_celltype"] = adata_mnn.obs["manual_celltype"].astype("category")
        out_path = OUT_OBJECTS / "02_integration_4datasets_mnn.h5ad"
        adata_mnn.write_h5ad(out_path, compression="gzip")
        logger.info("Saved %s (%d cells x %d HVGs)", out_path.name, adata_mnn.n_obs, adata_mnn.n_vars)

        # Build 2-sample Hatched + Uncapsuled objects: unbatched counts (05_de_and_enrichment.R,
        # 06_hdwgcna.R, 07_comparative_figures.R) and fastMNN embedding (06_hdwgcna.R).
        common_cu = sorted(
            set(raw_adatas["capsuled"].var_names) & set(raw_adatas["uncapsuled"].var_names)
        )
        ad_cu = sc.concat(
            [raw_adatas[k][:, common_cu].copy() for k in CAP_UNCAP_ORDER],
            label="samples",
            keys=CAP_UNCAP_ORDER,
            join="outer",
            merge="same",
        )
        ad_cu.obs = ad_cu.obs.drop(columns=["manual_celltype"], errors="ignore")
        ad_cu.obs["samples"] = pd.Categorical(
            ad_cu.obs["samples"].astype(str), categories=CAP_UNCAP_ORDER, ordered=True
        )
        if ad_cu.obs["cell_type"].isna().any() or (ad_cu.obs["cell_type"].astype(str) == "Unknown").any():
            raise ValueError("Unexpected missing or Unknown cell_type in Cap+Uncap object")
        for req_layer in ("counts", "soupX_counts"):
            if req_layer not in ad_cu.layers:
                raise KeyError(f"Missing required layer '{req_layer}' in Cap+Uncap concatenated object")
        ad_cu.obs["cell_type"] = ad_cu.obs["cell_type"].astype("category")

        cu_unbatch_path = OUT_OBJECTS / "02_cap_uncap_unbatch.h5ad"
        ad_cu.write_h5ad(cu_unbatch_path, compression="gzip")
        logger.info("Saved %s (%d cells x %d genes)", cu_unbatch_path.name, ad_cu.n_obs, ad_cu.n_vars)

        ad_cu_mnn = normalize_hvg_fastmnn(ad_cu, batch_key="samples", logger=logger)
        cu_mnn_path = OUT_OBJECTS / "02_cap_uncap_mnn.h5ad"
        ad_cu_mnn.write_h5ad(cu_mnn_path, compression="gzip")
        logger.info("Saved %s (%d cells x %d HVGs)", cu_mnn_path.name, ad_cu_mnn.n_obs, ad_cu_mnn.n_vars)
    except Exception:
        logger.exception("02_integration failed")
        raise
    finally:
        log_session_info()
        log_fh.flush()


if __name__ == "__main__":
    main()
