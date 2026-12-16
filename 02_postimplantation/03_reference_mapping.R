#!/usr/bin/env Rscript
# Project cells onto the Zhao et al. (2025) embryo reference and export plotting data for 05_figures.R.
# Usage: Rscript 03_reference_mapping.R --sample <hatched|uncapsuled>

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))
configure_post_sample(parse_post_sample_arg())

# Most of these are attached only because the Zhao projection tool calls them unqualified.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(data.table)
  library(Matrix)
  library(miloR)
  library(SingleCellExperiment)
  library(scater)
  library(scran)
  library(igraph)
  library(batchelor)
  library(uwot)
  library(Seurat)
})

MIN_SUPPORTING_NHOODS <- 2L
MIN_LINEAGE_FRAC      <- 0.02

# Checksums for Zenodo 10.5281/zenodo.12189592 (HumanEarlyEmbryoRefProjection).
ZHAO_PROJECTION_MD5 <- c(
  "main.function.R"                                  = "5fb746bf9a7545225d0a09189937f7e8",
  "model/model.preload.Rdata"                        = "d99c49e0b5c4edb781460ee1bafe1885",
  "model/ref.mnn.correct.cal.Rdata"                  = "b1bd375139fe8cb5185133149c563394",
  "model/ref.raw.data.Rdata"                         = "759a895a247c8103ca72531f2e1eafe7",
  "model/ref.sce.ob.CS7.rds"                         = "b375be41bf21a5299c7f60751f72695c",
  "model/ref.sce.ob.D3post.rds"                      = "7a5192ab263e8798703b4e35fdb1f6d8",
  "model/ref.sce.ob.Meistermann_2021.rds"            = "99aac9c5411ec46f67ef4c4207ea4bdb",
  "model/ref.sce.ob.SPH2016.rds"                     = "6b610076c0c6238cedce3ac7a7e46307",
  "model/ref.sce.ob.Yan2013.rds"                     = "d6160e64279d7e691f4805b33db14b7c",
  "model/ref.sce.ob.nBGuo.rds"                       = "34449d3063a49a673825223437e7f3fd",
  "model/ref.sce.ob.rds"                             = "70e5766151479936b1fe67e6961f9e46",
  "model/ref.sce.ob.related.Rdata"                   = "932c949ac65fd5b77f0ceb6654eb8be1",
  "model/stable.ref.fastMNN.umap.model"              = "fe602326a4da289d3ceab1d9986c29c2",
  "model/stable.ref.fastMNN.umap.nDim.svm.model.rds" = "a52f6ba7283af77bdcee07936cfe7c8f",
  "model/stable.ref.fastMNN.umap.nDimN.model"        = "8bac98751d7cf4126208cd75d6ceb207"
)

verify_zhao_projection_tool <- function(tool_dir) {
  rel_paths <- names(ZHAO_PROJECTION_MD5)
  full_paths <- file.path(tool_dir, rel_paths)
  missing <- rel_paths[!file.exists(full_paths)]
  if (length(missing) > 0L) {
    stop(
      "Missing Zhao 2025 projection tool file(s) in ", tool_dir, ": ",
      paste(missing, collapse = ", "),
      ". Run ./fetch_references.sh (or ./run_all.sh --fetch-refs), or unpack HumanEarlyEmbryoRefProjection.tar.gz from Zenodo 10.5281/zenodo.12189592."
    )
  }
  actual <- tolower(unname(tools::md5sum(full_paths)))
  expected <- unname(ZHAO_PROJECTION_MD5)
  bad <- is.na(actual) | (actual != expected)
  if (any(bad)) {
    diffs <- sprintf("%s (expected %s, got %s)", rel_paths[bad], expected[bad], actual[bad])
    stop(
      "MD5 checksum mismatch in Zhao 2025 projection tool (", tool_dir, "): ",
      paste(diffs, collapse = "; "),
      ". Run ./fetch_references.sh --force, or re-unpack HumanEarlyEmbryoRefProjection.tar.gz from Zenodo 10.5281/zenodo.12189592."
    )
  }
  message(sprintf("Zhao 2025 projection tool checksums OK (%d files).", length(rel_paths)))
}

main <- function() {
  con <- init_script_log("03_reference_mapping")
  on.exit(close_script_log(con), add = TRUE)

  cor.cutoff <- 0.5
  set.seed(1234)

  seu_02 <- readRDS(file.path(OUT_OBJECTS, "02_cluster.rds"))
  SeuratObject::DefaultAssay(seu_02) <- "SoupX"

  tool_dir <- file.path(ZHAO_REF_DIR, "HumanEarlyEmbryoRefProjection", "HuEm_stable_reference_projection_tool")
  if (!dir.exists(tool_dir)) {
    stop(
      "Zhao reference projection tool directory not found: ", tool_dir,
      ". Run ./fetch_references.sh (or ./run_all.sh --fetch-refs) first, or point ZHAO_REF_DIR to an existing unpack."
    )
  }
  verify_zhao_projection_tool(tool_dir)

  orig_wd <- getwd()
  on.exit(setwd(orig_wd), add = TRUE)
  setwd(tool_dir)
  source(file.path(tool_dir, "main.function.R"))

  # Patch Zhao tool helper: BiocNeighbors 2.x requires matrices instead of data.frames.
  FunRestricted_knn_cdx <<- function(left.data, right.data, k = 20) {
    left.data <- as.matrix(left.data)
    right.data <- as.matrix(right.data)
    k <- min(k, nrow(left.data), nrow(right.data))
    Rindex.out <- data.frame(left = rownames(left.data)) %>%
      tibble::as_tibble() %>%
      dplyr::mutate(left = as.vector(left)) %>%
      tibble::rowid_to_column("Rindex")
    knns.out <- BiocNeighbors::queryKNN(
      left.data, right.data, k = k, get.index = TRUE, get.distance = FALSE
    ) %>%
      as.data.frame()
    rownames(knns.out) <- rownames(right.data)
    knns.out %>%
      tibble::rownames_to_column("right") %>%
      tibble::as_tibble() %>%
      tidyr::gather(index, Rindex, -right) %>%
      dplyr::left_join(Rindex.out, by = "Rindex") %>%
      dplyr::select(-c(Rindex, index)) %>%
      dplyr::select(left, right)
  }

  temp.counts <- as.data.frame(as.matrix(SeuratObject::GetAssayData(seu_02, assay = "SoupX", layer = "counts")))
  temp.counts.meta <- tibble::tibble(
    cell = colnames(temp.counts),
    EML = "query",
    group = "None",
    pj = "query"
  )

  # Zhao tool: aggregate cells into Milo neighborhoods, align them to the six reference
  # datasets (correlation + MNN), then project onto the reference UMAP and predict lineages.
  message(sprintf("Running FunMiloCal on %d cells (temp.cal = TRUE)...", ncol(seu_02)))
  milo_out <- FunMiloCal(temp.counts, temp.counts.meta, temp.cal = TRUE)
  message(sprintf("milo_out$info = '%s'; HS rows = %d, unique nhoods = %d",
                  milo_out$info, nrow(milo_out$HS), length(unique(milo_out$HS$Hcell))))
  if (!identical(milo_out$info, "neighborhood calculation")) {
    stop("Expected miloR neighborhood aggregation to run, got: ", milo_out$info)
  }

  sf_out <- FunCalSF(milo_out)
  sf_out$query.sce.cor.out <- FunCalCor(sf_out)
  sf_out$query.sce.cor.out.mean <- sf_out$query.sce.cor.out %>%
    tidyr::gather(ref_cell, cor, -query_cell) %>%
    dplyr::group_by(query_cell) %>%
    dplyr::top_n(20, cor) %>%
    dplyr::summarise(cor_top_mean = mean(cor), .groups = "drop")
  sf_out$NWIN <- FunNWIN(sf_out)

  mnn.pairs.list <- list()
  for (ref_name in c("SPH2016", "D3post", "Meistermann_2021", "CS7", "nBGuo", "Yan2013")) {
    mnn.pairs.list[[ref_name]] <- FunCalMNN_each(sf_out, ref_name)
  }

  predict_out <- FunProjCal(
    mnn.pairs.list,
    query.sce.ob = sf_out$query.sce.ob,
    query.sce.cor.out = sf_out$query.sce.cor.out,
    temp.max = sf_out$NWIN$temp.max,
    D2_umap_model = ref.umap,
    Dmulti_umap_model = ref_umap_nDim_model,
    cor.cutoff = cor.cutoff
  )
  predict_out$HS <- milo_out$HS
  predict_out$raw.meta <- milo_out$raw.meta
  predict_out$query.sce.cor.out.mean <- sf_out$query.sce.cor.out.mean
  predict_out <- FunPredAnno(predict_out, cor.cutoff = cor.cutoff)

  setwd(orig_wd)

  full_anno_unique <- predict_out$full.anno %>%
    dplyr::distinct(query_cell, .keep_all = TRUE)
  pred_meta <- tibble::column_to_rownames(full_anno_unique, "query_cell")
  seu <- SeuratObject::AddMetaData(seu_02, metadata = pred_meta)

  # Assign each cell the reference UMAP coordinates of one of its Milo neighborhoods (Hcell),
  # preferring a neighborhood whose predicted lineage matches the cell's final call.
  hcell_anno <- predict_out$anno %>%
    dplyr::select(Hcell = query_cell, Hcell_pred = pred_EML, Hcell_score = prediction_score_max)

  query_coords <- predict_out$HS %>%
    dplyr::inner_join(
      predict_out$umap %>% dplyr::filter(pj == "query") %>% dplyr::select(cell, UMAP_1, UMAP_2),
      by = c("Hcell" = "cell")
    ) %>%
    dplyr::rename(query_cell = Scell) %>%
    dplyr::inner_join(full_anno_unique, by = "query_cell") %>%
    dplyr::left_join(hcell_anno, by = "Hcell") %>%
    dplyr::mutate(match_pred = !is.na(Hcell_pred) & (Hcell_pred == pred_EML)) %>%
    dplyr::arrange(query_cell, dplyr::desc(match_pred), dplyr::desc(Hcell_score), Hcell) %>%
    dplyr::distinct(query_cell, .keep_all = TRUE) %>%
    dplyr::select(-Hcell_pred, -Hcell_score, -match_pred)

  full_cell_umap <- query_coords %>%
    dplyr::select(query_cell, UMAP_1, UMAP_2) %>%
    tibble::column_to_rownames("query_cell") %>%
    as.matrix()

  common_cells <- intersect(colnames(seu), rownames(full_cell_umap))
  seu <- seu[, common_cells]
  full_cell_umap <- full_cell_umap[common_cells, , drop = FALSE]
  seu[["ref_umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = full_cell_umap,
    key = "refUMAP_",
    assay = SeuratObject::DefaultAssay(seu)
  )

  ref_df <- predict_out$umap %>%
    dplyr::filter(pj != "query") %>%
    dplyr::select(cell, UMAP_1, UMAP_2, devTime, EML, pj)

  seu_meta_clean <- seu@meta.data %>%
    tibble::rownames_to_column("query_cell") %>%
    dplyr::select(-dplyr::any_of(setdiff(colnames(predict_out$full.anno), "query_cell")))

  query_df <- query_coords %>%
    dplyr::inner_join(seu_meta_clean, by = "query_cell") %>%
    dplyr::select(query_cell, Hcell, UMAP_1, UMAP_2, dplyr::everything())

  # Drop ambiguous calls and lineages below the Milo neighborhood (>=2) or cell-fraction (>=2%) thresholds.
  n_predicted <- nrow(query_df)
  query_df_valid <- query_df %>%
    dplyr::filter(!is.na(pred_EML) & !pred_EML %in% c("low_cor", "Ambiguous", "nb_failed"))
  n_valid <- nrow(query_df_valid)

  lin_support <- query_df_valid %>%
    dplyr::group_by(pred_EML) %>%
    dplyr::summarise(
      n_cells  = dplyr::n(),
      n_nhoods = dplyr::n_distinct(Hcell),
      .groups  = "drop"
    ) %>%
    dplyr::mutate(
      frac_cells   = n_cells / n_valid,
      lineage      = standardize_lineage_post(pred_EML),
      keep_lineage = (n_nhoods >= MIN_SUPPORTING_NHOODS) & (frac_cells >= MIN_LINEAGE_FRAC)
    ) %>%
    dplyr::arrange(dplyr::desc(n_cells), pred_EML)

  write.csv(lin_support, file.path(OUT_TABLES, "03_lineage_support_filter.csv"), row.names = FALSE)

  kept_raw_lineages <- lin_support$pred_EML[lin_support$keep_lineage]
  dropped_support_tbl <- dplyr::filter(lin_support, !keep_lineage)
  dropped_support_str <- if (nrow(dropped_support_tbl) > 0L) {
    paste(
      sprintf("%s (n=%d, %.2f%%, nhoods=%d)",
              dropped_support_tbl$pred_EML, dropped_support_tbl$n_cells,
              100 * dropped_support_tbl$frac_cells, dropped_support_tbl$n_nhoods),
      collapse = ", "
    )
  } else {
    "none"
  }

  query_df_filt <- query_df_valid %>%
    dplyr::filter(pred_EML %in% kept_raw_lineages)
  n_confident <- nrow(query_df_filt)

  writeLines(
    c(
      paste("Cells with a reference-mapping prediction:", n_predicted),
      paste("Cells with a non-Ambiguous Zhao call:", n_valid),
      sprintf("Cells retained after requiring >= %d supporting Milo neighborhoods and >= %g%% of mapped cells: %d",
              MIN_SUPPORTING_NHOODS, 100 * MIN_LINEAGE_FRAC, n_confident),
      paste("Lineages dropped (below support threshold):", dropped_support_str),
      paste("Total cells dropped as low-confidence / low-support:", n_predicted - n_confident)
    ),
    file.path(OUT_TABLES, "03_lowconf_removal.log")
  )

  seu$pred_EML_confident <- ifelse(
    colnames(seu) %in% query_df_filt$query_cell,
    seu$pred_EML,
    NA_character_
  )
  seu$lineage_std <- standardize_lineage_post(seu$pred_EML)
  seu$lineage_confident <- ifelse(
    !is.na(seu$pred_EML_confident),
    standardize_lineage_post(seu$pred_EML_confident),
    NA_character_
  )

  write.csv(query_df_filt, file.path(OUT_TABLES, "03_reference_mapping_predictions.csv"), row.names = FALSE)
  prop_tbl <- query_df_filt %>%
    dplyr::mutate(lineage = standardize_lineage_post(pred_EML)) %>%
    dplyr::count(condition, lineage, name = "n_cells") %>%
    dplyr::group_by(condition) %>%
    dplyr::mutate(pct_cells = round(100 * n_cells / sum(n_cells), 2)) %>%
    dplyr::ungroup()
  write.csv(prop_tbl, file.path(OUT_TABLES, "03_celltype_proportions.csv"), row.names = FALSE)

  # Save full Seurat object with reference-mapping metadata (used by 04_manual_annotation.R and 03_across_implantation).
  saveRDS(seu, file.path(OUT_OBJECTS, "03_reference_mapping.rds"))

  # Build compact plotting bundle for 05_figures.R.
  stopifnot(
    all(as.character(seu_02$condition) == POST_SAMPLE_LABEL),
    all(as.character(seu$condition) == POST_SAMPLE_LABEL)
  )
  ordered_lin <- order_lineages(seu$lineage_confident)

  soup_log_all <- SeuratObject::GetAssayData(seu_02, assay = "SoupX", layer = "data")
  cl_levels <- as.character(sort(as.numeric(unique(as.character(seu_02$seurat_clusters)))))

  # Per-cell coordinates and reference-mapping calls (all cells, including unmapped).
  q_emb_all <- SeuratObject::Embeddings(seu_02, "umap")
  ref_emb_sample <- SeuratObject::Embeddings(seu, "ref_umap")
  bc_all <- colnames(seu_02)

  cluster_query_df <- data.frame(
    barcode = bc_all,
    seurat_clusters = factor(as.character(seu_02$seurat_clusters), levels = cl_levels),
    UMAP1 = as.numeric(q_emb_all[, 1]),
    UMAP2 = as.numeric(q_emb_all[, 2]),
    ref_UMAP1 = NA_real_,
    ref_UMAP2 = NA_real_,
    pred_lineage_display = "Unmapped",
    lineage_confident = NA_character_,
    prediction_score_max = NA_real_,
    stringsAsFactors = FALSE
  )
  rownames(cluster_query_df) <- bc_all
  mapped_bc <- intersect(bc_all, colnames(seu))
  cluster_query_df[mapped_bc, "ref_UMAP1"] <- as.numeric(ref_emb_sample[mapped_bc, 1])
  cluster_query_df[mapped_bc, "ref_UMAP2"] <- as.numeric(ref_emb_sample[mapped_bc, 2])
  cluster_query_df[mapped_bc, "pred_lineage_display"] <- as.character(seu$lineage_std[mapped_bc])
  cluster_query_df[mapped_bc, "lineage_confident"] <- as.character(seu$lineage_confident[mapped_bc])
  cluster_query_df[mapped_bc, "prediction_score_max"] <- as.numeric(seu$prediction_score_max[mapped_bc])

  saveRDS(
    list(
      cluster_query_df = cluster_query_df,
      ref_df = ref_df,
      soup_log_mat = soup_log_all,
      ordered_lineages = ordered_lin
    ),
    file.path(OUT_OBJECTS, "03_postimp_plot_data.rds")
  )
  message("03_reference_mapping completed successfully.")
}

main()
