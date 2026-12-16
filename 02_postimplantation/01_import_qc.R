#!/usr/bin/env Rscript
# Import Cell Ranger counts, score doublets (scDblFinder), apply CGA-guided SoupX, and filter QC.
# Usage: Rscript 01_import_qc.R --sample <hatched|uncapsuled>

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
  library(BiocParallel)
  library(scDblFinder)
  library(SoupX)
})

run_soupx_sample <- function(seu_sub, toc, raw_sample_dir, sample_id) {
  tod <- read_10x_counts(file.path(raw_sample_dir, "sample_raw_feature_bc_matrix"))
  sc <- SoupX::SoupChannel(tod, toc)

  clust_vec <- stats::setNames(as.character(seu_sub$initial_clusters), colnames(seu_sub))
  full_clusters <- clust_vec[rownames(sc$metaData)]
  if (anyNA(full_clusters)) {
    stop(sprintf("[%s] Missing initial cluster IDs for %d barcodes in SoupX channel.",
                 sample_id, sum(is.na(full_clusters))))
  }
  sc <- SoupX::setClusters(sc, full_clusters)

  # Estimate ambient RNA contamination using CGA, an STB-specific marker.
  gl <- list(CGA = "CGA")
  use <- SoupX::estimateNonExpressingCells(sc, nonExpressedGeneList = gl)
  sc <- SoupX::calculateContaminationFraction(sc, gl, useToEst = use)
  rho <- sc$metaData$rho[1]
  message(sprintf("[%s] SoupX rho (CGA-guided): %.4f", sample_id, rho))

  out_counts <- SoupX::adjustCounts(sc)
  seu_sub[["SoupX"]] <- SeuratObject::CreateAssayObject(out_counts[, colnames(seu_sub)])
  list(seu = seu_sub, rho = rho)
}

summarize_qc <- function(obj, label) {
  obj@meta.data %>%
    dplyr::group_by(sample = as.character(condition)) %>%
    dplyr::summarise(
      n_cells = dplyr::n(),
      median_nFeature = median(nFeature_RNA),
      mean_nFeature = mean(nFeature_RNA),
      median_nCount = median(nCount_RNA),
      mean_nCount = mean(nCount_RNA),
      median_pct_mt = median(percent.mt),
      mean_pct_mt = mean(percent.mt),
      .groups = "drop"
    ) %>%
    dplyr::mutate(qc_step = label, .before = 1) %>%
    dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 2)))
}

main <- function() {
  con <- init_script_log("01_import_qc")
  on.exit(close_script_log(con), add = TRUE)

  post_input_dir <- trimws(Sys.getenv("POST_INPUT_DIR", unset = ""))
  if (!nzchar(post_input_dir) || !dir.exists(post_input_dir)) {
    stop(
      "POST_INPUT_DIR is not set or does not exist. Export POST_INPUT_DIR (or set it in encapsulation_paths.sh) ",
      "pointing to the Cell Ranger per_sample_outs directory."
    )
  }

  message(sprintf("Postimplantation sample = %s (raw=%s, label=%s)",
                  POST_SAMPLE, POST_SAMPLE_RAW, POST_SAMPLE_LABEL))

  min.cells <- 3L
  min.features <- 200L
  max.pctmt <- 10
  set.seed(1234)

  filt_dir <- file.path(post_input_dir, POST_SAMPLE_RAW, "sample_filtered_feature_bc_matrix")
  mat <- read_10x_counts(filt_dir)
  seu_full <- Seurat::CreateSeuratObject(
    counts = mat, project = POST_SAMPLE_RAW, min.cells = min.cells, min.features = min.features
  )
  seu_full$condition <- factor(rep(POST_SAMPLE_LABEL, ncol(seu_full)), levels = POST_SAMPLE_LABEL)
  seu_full[["percent.mt"]] <- Seurat::PercentageFeatureSet(seu_full, pattern = "^MT-")

  # Score putative doublets for the cluster QC tables in 02_cluster.R (not used to filter cells).
  sce <- Seurat::as.SingleCellExperiment(seu_full)
  bp <- BiocParallel::MulticoreParam(3, RNGseed = 1234)
  sce <- scDblFinder::scDblFinder(sce, BPPARAM = bp, verbose = FALSE)
  seu_full$scDblFinder.score.random <- sce$scDblFinder.score
  seu_full$scDblFinder.class.random <- sce$scDblFinder.class

  # Initial clustering to define SoupX cluster structure.
  set.seed(1234)
  seu_full <- Seurat::NormalizeData(seu_full, verbose = FALSE)
  seu_full <- Seurat::FindVariableFeatures(seu_full, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu_full <- Seurat::ScaleData(seu_full, verbose = FALSE)
  seu_full <- Seurat::RunPCA(seu_full, verbose = FALSE)
  seu_full <- Seurat::FindNeighbors(seu_full, dims = 1:15, reduction = "pca", verbose = FALSE)
  seu_full <- Seurat::FindClusters(seu_full, resolution = 0.5, verbose = FALSE)
  seu_full$initial_clusters <- seu_full$seurat_clusters

  SeuratObject::Idents(seu_full) <- "orig.ident"
  set.seed(1234)
  res <- run_soupx_sample(seu_full, mat, file.path(post_input_dir, POST_SAMPLE_RAW), POST_SAMPLE_LABEL)
  seu_soupx <- res$seu

  rho_tbl <- data.frame(Sample = POST_SAMPLE_LABEL, rho = res$rho, stringsAsFactors = FALSE)
  write.csv(rho_tbl, file.path(OUT_TABLES, "01_soupX_contamination_estimates.csv"), row.names = FALSE)

  # Keep cells with more than min.features genes and less than max.pctmt % mitochondrial counts.
  seu_filtered <- subset(seu_soupx, subset = nFeature_RNA > min.features & percent.mt < max.pctmt)
  qc_tbl <- dplyr::bind_rows(summarize_qc(seu_soupx, "Raw"), summarize_qc(seu_filtered, "Filtered"))
  write.csv(qc_tbl, file.path(OUT_TABLES, "01_qc_summary_table.csv"), row.names = FALSE)

  saveRDS(seu_filtered, file.path(OUT_OBJECTS, "01_import_qc.rds"))
  message("01_import_qc completed successfully.")
}

main()
