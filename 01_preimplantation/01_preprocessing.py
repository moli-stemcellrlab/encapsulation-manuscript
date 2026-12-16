"""Per-sample preprocessing, SoupX ambient removal, doublet filtering, and clustering."""

from __future__ import annotations

import argparse
import gzip
import os
import sys
from pathlib import Path

os.environ.setdefault("RENV_CONFIG_AUTOLOADER_ENABLED", "FALSE")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmread
from scipy.stats import median_abs_deviation

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helpers  # noqa: E402

SAMPLES = {
    "cap": {"dir": "capsuled", "leiden_resolution": 1.0},
    "uncap": {"dir": "uncapsuled", "leiden_resolution": 0.25},
}
N_DEVIANT_GENES = 4000
LINEAGE_ORDER = list(helpers.MARKERS_SAMPLE.keys())

ro = None


def _init_r() -> None:
    """Initialize embedded R / rpy2 / anndata2ri lazily."""
    global ro
    if ro is not None:
        return
    import rpy2.rinterface_lib.embedded as r_embedded

    if not r_embedded.isinitialized():
        r_embedded.set_initoptions(("rpy2", "--quiet", "--no-save", "--no-restore", "--no-init-file"))
    import anndata2ri
    import rpy2.robjects as ro_mod

    anndata2ri.activate()
    ro = ro_mod


def _res_key(res: float) -> str:
    return f"leiden_r{float(res)}"


def matrix_file(matrix_dir: Path, name: str) -> Path:
    """Return `name` in `matrix_dir`, or its single GEO-prefixed copy (`GSM*_<library>_<name>`)."""
    exact = matrix_dir / name
    if exact.is_file():
        return exact
    # Skip dot files: archives unpacked on macOS leave `._*` resource forks that also match the glob.
    hits = sorted(p for p in matrix_dir.glob(f"*_{name}") if p.is_file() and not p.name.startswith("."))
    if len(hits) != 1:
        found = ", ".join(p.name for p in hits) or "none"
        raise FileNotFoundError(f"Expected one {name} (or *_{name}) in {matrix_dir}; found {found}")
    return hits[0]


def load_counts(matrix_dir: Path, sample: str) -> ad.AnnData:
    """Load a DNBelab MTX matrix with sample-prefixed cell barcodes."""
    matrix_dir = Path(matrix_dir)
    with gzip.open(matrix_file(matrix_dir, "matrix.mtx.gz"), "rb") as fh:
        mat = mmread(fh).tocsr()
    barcodes = pd.read_csv(matrix_file(matrix_dir, "barcodes.tsv.gz"), header=None, sep="\t")[0].astype(str).to_numpy()
    genes = pd.read_csv(matrix_file(matrix_dir, "features.tsv.gz"), header=None, sep="\t")[0].astype(str).to_numpy()
    adata = sc.AnnData(mat.T.tocsr())
    adata.obs_names = [f"{sample}_{bc}" for bc in barcodes]
    adata.obs["orig_barcode"] = barcodes
    adata.obs["sample"] = sample
    adata.var_names = genes
    adata.var_names_make_unique()
    return adata


def is_outlier(adata: ad.AnnData, metric: str, nmads: float) -> pd.Series:
    x = adata.obs[metric]
    mad = median_abs_deviation(x)
    return (x < np.median(x) - nmads * mad) | (x > np.median(x) + nmads * mad)


def quality_control(adata: ad.AnnData, logger) -> ad.AnnData:
    # Filter cells by MAD/fixed count, gene, and mitochondrial thresholds; keep raw counts in layers["counts"].
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], percent_top=[10, 20, 50], log1p=True, inplace=True)
    adata.obs["outlier"] = (
        is_outlier(adata, "total_counts", 3) | (adata.obs["total_counts"] < 2000)
        | is_outlier(adata, "n_genes_by_counts", 3) | (adata.obs["n_genes_by_counts"] < 1500)
        | is_outlier(adata, "pct_counts_in_top_20_genes", 5)
    )
    adata.obs["mt_outlier"] = is_outlier(adata, "pct_counts_mt", 8) | (adata.obs["pct_counts_mt"] > 5)
    n_before = adata.n_obs
    adata = adata[~adata.obs["outlier"] & ~adata.obs["mt_outlier"]].copy()
    logger.info("QC: %d -> %d cells", n_before, adata.n_obs)
    adata.layers["counts"] = adata.X.copy()
    return adata


def soupx(adata: ad.AnnData, droplets: ad.AnnData, seed: int, logger) -> ad.AnnData:
    """Estimate and remove ambient RNA contamination with SoupX."""
    # Quick clustering for SoupX ambient-RNA estimation; store corrected counts in X and layers["soupX_counts"].
    tmp = adata.copy()
    sc.pp.normalize_total(tmp)
    sc.pp.log1p(tmp)
    sc.pp.pca(tmp, random_state=0)
    sc.pp.neighbors(tmp, random_state=0)
    sc.tl.leiden(tmp, key_added="soupx_groups", random_state=0)
    ro.globalenv["data_filt"] = ro.conversion.py2rpy(adata.X.T.tocsr())
    ro.globalenv["data_raw"] = ro.conversion.py2rpy(droplets[:, adata.var_names].X.T.tocsr())
    ro.globalenv["genes"] = ro.StrVector(adata.var_names)
    ro.globalenv["cells"] = ro.StrVector(adata.obs_names)
    ro.globalenv["groups"] = ro.StrVector(tmp.obs["soupx_groups"])
    ro.globalenv["soupx_seed"] = int(seed)
    ro.r("""
    suppressPackageStartupMessages(library(SoupX))
    rownames(data_filt) <- genes; colnames(data_filt) <- cells; rownames(data_raw) <- genes
    sc <- SoupChannel(tod = data_raw, toc = data_filt)
    sc <- setClusters(sc, groups)
    sc <- autoEstCont(sc, doPlot = FALSE)
    set.seed(soupx_seed); adj <- adjustCounts(sc, roundToInt = TRUE); rho <- sc$metaData$rho[1]
    """)
    logger.info("SoupX rho: %.4f", float(ro.r("rho")[0]))
    adata.layers["soupX_counts"] = sparse.csr_matrix(ro.conversion.rpy2py(ro.r("adj")).T)
    adata.X = adata.layers["soupX_counts"].copy()
    return adata


def detect_doublets(adata: ad.AnnData, logger) -> ad.AnnData:
    counts = adata.layers["soupX_counts"].copy()
    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(counts)
    counts.data = np.rint(counts.data).astype(np.int32)
    ro.globalenv["data_mat"] = ro.conversion.py2rpy(counts.T.tocsc())
    ro.r("""
    suppressMessages({library(Matrix); library(SingleCellExperiment); library(scDblFinder)})
    set.seed(123)
    sce <- scDblFinder(SingleCellExperiment(list(counts = data_mat)))
    dbl_score <- sce$scDblFinder.score; dbl_class <- as.character(sce$scDblFinder.class)
    """)
    adata.obs["scDblFinder_score"] = np.asarray(ro.conversion.rpy2py(ro.r("dbl_score")), dtype=np.float64)
    adata.obs["scDblFinder_class"] = np.asarray(ro.conversion.rpy2py(ro.r("dbl_class")), dtype=str)
    logger.info("scDblFinder: %s", adata.obs["scDblFinder_class"].value_counts().to_dict())
    return adata


def normalize(adata: ad.AnnData) -> ad.AnnData:
    norm = sc.pp.normalize_total(adata, target_sum=None, inplace=False)
    log_norm = sc.pp.log1p(norm["X"], copy=True)
    # SoupX-adjusted counts keep explicit zeros where counts were rounded down to 0.
    if sparse.issparse(log_norm):
        log_norm.eliminate_zeros()
    adata.layers["log1p_norm"] = log_norm
    return adata


def select_features(adata: ad.AnnData) -> ad.AnnData:
    # Select top deviant genes on raw pre-SoupX counts (layers["counts"]).
    ro.globalenv["counts"] = ro.conversion.py2rpy(adata.layers["counts"].T.tocsc())
    ro.globalenv["gene_names"] = ro.StrVector(adata.var_names)
    ro.r("""
    suppressMessages({library(scry); library(SingleCellExperiment)})
    sce <- SingleCellExperiment(list(counts = counts)); rownames(sce) <- gene_names
    sce <- devianceFeatureSelection(sce); binom_dev <- rowData(sce)$binomial_deviance
    """)
    deviance = np.asarray(ro.conversion.rpy2py(ro.r("binom_dev")), dtype=np.float64)
    mask = np.zeros(adata.n_vars, dtype=bool)
    mask[np.argsort(np.nan_to_num(deviance, nan=-np.inf))[-min(N_DEVIANT_GENES, adata.n_vars):]] = True
    adata.var["highly_deviant"] = mask
    adata.var["binomial_deviance"] = deviance
    return adata


def embed_and_cluster(adata: ad.AnnData, resolution: float, logger) -> ad.AnnData:
    # Compute PCA, cosine kNN graph, UMAP, and Leiden clusters on SoupX-corrected log-normalized counts.
    adata.X = adata.layers["log1p_norm"]
    adata.var["highly_variable"] = adata.var["highly_deviant"]
    sc.pp.pca(adata, svd_solver="arpack", use_highly_variable=True, random_state=0)
    sc.pp.neighbors(adata, metric="cosine", random_state=0)
    sc.tl.umap(adata, init_pos="spectral", random_state=0)
    sc.tl.leiden(adata, resolution=float(resolution), key_added=_res_key(resolution), random_state=0)
    logger.info("Computed Leiden clustering: %s", _res_key(resolution))
    return adata


def score_lineages(adata: ad.AnnData) -> ad.AnnData:
    for lineage, genes in helpers.MARKERS_SAMPLE.items():
        sc.tl.score_genes(
            adata,
            gene_list=[g for g in genes if g in adata.var_names],
            score_name=lineage,
            use_raw=False,
            random_state=0,
        )
    return adata


def predict_lineages_for_key(adata: ad.AnnData, cluster_key: str) -> pd.Series:
    # Assign each cluster the lineage with the highest mean marker score.
    scores_raw = adata.obs.groupby(cluster_key, observed=True)[LINEAGE_ORDER].mean()
    scores_raw.index = scores_raw.index.astype(str)
    cluster_to_lineage = scores_raw.round(2).idxmax(axis=1).to_dict()
    return adata.obs[cluster_key].astype(str).map(cluster_to_lineage)


def annotate(adata: ad.AnnData, cluster_key: str, logger) -> ad.AnnData:
    score_lineages(adata)
    cell_lineages = predict_lineages_for_key(adata, cluster_key)
    adata.obs["cell_type"] = cell_lineages.astype("category")
    adata.uns["annotation_cluster_key"] = cluster_key
    logger.info("Annotated (%s): %s", cluster_key, adata.obs["cell_type"].value_counts().to_dict())
    return adata


def run_sample(sample: str, soupx_seed: int, logger) -> dict[str, int]:
    _init_r()
    if not helpers.PRE_INPUT_DIR:
        raise RuntimeError(
            "PRE_INPUT_DIR is not set. Export PRE_INPUT_DIR (or define it in encapsulation_paths.sh) "
            "pointing to the Preimplantation input directory containing capsuled/ and uncapsuled/."
        )
    cfg = SAMPLES[sample]
    count_dir = Path(helpers.PRE_INPUT_DIR) / cfg["dir"] / "output"
    adata = load_counts(count_dir / "filter_matrix", sample)
    adata.raw = adata
    droplets = load_counts(count_dir / "raw_matrix", sample)
    logger.info("All-droplet matrix (%s): %d droplets x %d genes", sample, droplets.n_obs, droplets.n_vars)
    adata = quality_control(adata, logger)
    adata = soupx(adata, droplets, soupx_seed, logger)
    del droplets
    sc.pp.filter_genes(adata, min_cells=20)
    adata = detect_doublets(adata, logger)
    adata = adata[adata.obs["scDblFinder_class"] == "singlet"].copy()
    adata = normalize(adata)
    adata = select_features(adata)
    cluster_key = _res_key(cfg["leiden_resolution"])
    adata = embed_and_cluster(adata, cfg["leiden_resolution"], logger)
    adata = annotate(adata, cluster_key, logger)

    out_path = helpers.OUT_OBJECTS / f"01_adata_{sample}_annotated.h5ad"
    adata.write_h5ad(out_path, compression="gzip")
    logger.info("Wrote %s (%d cells x %d genes)", out_path.name, adata.n_obs, adata.n_vars)
    return {str(k): int(v) for k, v in adata.obs["cell_type"].value_counts().items()}


def main() -> None:
    parser = argparse.ArgumentParser(description="Preimplantation preprocessing (Cap & Uncap).")
    parser.add_argument("--sample", choices=(*SAMPLES, "all"), default="all")
    parser.add_argument("--soupx-seed", type=int, default=123)
    args = parser.parse_args()

    logger, log_fh = helpers.setup_script_env("01_preprocessing")
    try:
        helpers.set_seeds(0)
        sc.settings.verbosity = 2
        count_rows: list[dict[str, object]] = []
        for sample in (list(SAMPLES) if args.sample == "all" else [args.sample]):
            vc = run_sample(sample, args.soupx_seed, logger)
            tot = sum(vc.values())
            for ct in LINEAGE_ORDER:
                n_ct = vc.get(ct, 0)
                count_rows.append({
                    "sample": sample,
                    "cell_type": ct,
                    "n_cells": n_ct,
                    "total_cells": tot,
                    "pct_cells": round(100.0 * n_ct / max(tot, 1), 2),
                })
        pd.DataFrame(count_rows).to_csv(helpers.OUT_TABLES / "01_lineage_counts.csv", index=False)
        logger.info("01_preprocessing completed successfully.")
    except Exception:
        logger.exception("01_preprocessing failed")
        raise
    finally:
        helpers.log_session_info()
        log_fh.flush()


if __name__ == "__main__":
    main()
