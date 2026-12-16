#!/usr/bin/env Rscript
# Cluster SoupX counts, verify and remove low-complexity cluster 0, and re-cluster.
# Usage: Rscript 02_cluster.R --sample <hatched|uncapsuled>

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))
configure_post_sample(parse_post_sample_arg())

suppressPackageStartupMessages({
  library(dplyr)
  library(Seurat)
})

cluster_summary <- function(obj, cluster_col) {
  obj@meta.data %>%
    dplyr::count(cluster = .data[[cluster_col]], sample = as.character(condition), name = "n_cells") %>%
    dplyr::mutate(pct = round(100 * n_cells / sum(n_cells), 1))
}

cluster_qc <- function(obj, cluster_col) {
  obj@meta.data %>%
    dplyr::group_by(cluster = as.character(.data[[cluster_col]])) %>%
    dplyr::summarise(
      n_cells = dplyr::n(),
      median_nFeature = median(nFeature_RNA),
      median_nCount = median(nCount_RNA),
      median_pct_mt = median(percent.mt),
      median_scDblFinder_score = median(scDblFinder.score.random),
      pct_scDblFinder_doublet = 100 * mean(scDblFinder.class.random == "doublet"),
      .groups = "drop"
    ) %>%
    dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 2))) %>%
    dplyr::arrange(suppressWarnings(as.numeric(cluster)))
}

cluster_soupx <- function(seu, nfeatures, ndims, res, run_umap = FALSE) {
  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu <- Seurat::FindVariableFeatures(seu, selection.method = "vst", nfeatures = nfeatures, verbose = FALSE)
  seu <- Seurat::ScaleData(seu, verbose = FALSE)
  seu <- Seurat::RunPCA(seu, verbose = FALSE)
  seu <- Seurat::FindNeighbors(seu, dims = 1:ndims, verbose = FALSE)
  seu <- Seurat::FindClusters(seu, resolution = res, verbose = FALSE)
  if (run_umap) {
    seu <- Seurat::RunUMAP(seu, dims = 1:ndims, verbose = FALSE)
  }
  seu
}

main <- function() {
  con <- init_script_log("02_cluster")
  on.exit(close_script_log(con), add = TRUE)

  hvg.nfeatures <- 2000L
  ndims <- 15L
  cluster.res <- 0.5
  set.seed(1234)

  seu <- readRDS(file.path(OUT_OBJECTS, "01_import_qc.rds"))
  SeuratObject::DefaultAssay(seu) <- "SoupX"

  seu <- cluster_soupx(seu, hvg.nfeatures, ndims, cluster.res, run_umap = FALSE)

  init_counts <- cluster_summary(seu, "seurat_clusters")
  init_qc <- cluster_qc(seu, "seurat_clusters")
  write.csv(init_counts, file.path(OUT_TABLES, "02_initial_cluster_counts.csv"), row.names = FALSE)
  write.csv(init_qc, file.path(OUT_TABLES, "02_initial_cluster_qc.csv"), row.names = FALSE)
  message("Initial cluster QC summary:")
  print(init_qc)
  message("Initial cluster counts summary:")
  print(init_counts)

  # Verify cluster 0 is the lowest-complexity cluster before dropping it.
  c0 <- dplyr::filter(init_qc, cluster == "0")
  lowest_nfeat <- min(init_qc$median_nFeature)
  if (nrow(c0) != 1L || c0$median_nFeature >= 2000 || c0$median_nCount >= 3000 || c0$median_nFeature > lowest_nfeat) {
    stop(sprintf(
      "Cluster 0 failed low-complexity sanity check (n=%s, median_nFeature=%s, median_nCount=%s). Re-check clustering!",
      ifelse(nrow(c0) == 1L, c0$n_cells, NA),
      ifelse(nrow(c0) == 1L, c0$median_nFeature, NA),
      ifelse(nrow(c0) == 1L, c0$median_nCount, NA)
    ))
  }

  n_before <- ncol(seu)
  SeuratObject::Idents(seu) <- seu$seurat_clusters
  seu <- subset(seu, idents = "0", invert = TRUE)
  n_after <- ncol(seu)

  writeLines(
    c(
      paste("Cells before removing cluster 0:", n_before),
      paste("Cells after removing cluster 0:", n_after),
      paste("Cells dropped:", n_before - n_after),
      sprintf("Cluster 0 QC: median_nFeature=%.2f, median_nCount=%.2f",
              c0$median_nFeature, c0$median_nCount)
    ),
    file.path(OUT_TABLES, "02_cluster0_removal.log")
  )

  # Re-cluster after removing low-complexity cluster 0.
  set.seed(1234)
  seu$initial_clusters <- seu$seurat_clusters
  seu <- cluster_soupx(seu, hvg.nfeatures, ndims, cluster.res, run_umap = TRUE)

  write.csv(cluster_summary(seu, "seurat_clusters"), file.path(OUT_TABLES, "02_cluster_counts.csv"), row.names = FALSE)
  write.csv(cluster_qc(seu, "seurat_clusters"), file.path(OUT_TABLES, "02_cluster_qc.csv"), row.names = FALSE)

  saveRDS(seu, file.path(OUT_OBJECTS, "02_cluster.rds"))
  message("02_cluster completed successfully.")
}

main()
