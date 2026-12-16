#!/usr/bin/env Rscript
# Reference projection of Preimplantation Hatched (Capsuled) and Uncapsuled onto
# Zhao et al. (2025), and compute Hatched lineage markers for the dotplot (Extended Data Fig 5c).

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))

source(file.path(SCRIPT_DIR, "..", "style", "marker_dotplot.R"))

MIN_SUPPORTING_NHOODS <- 2L
MIN_LINEAGE_FRAC <- 0.02
MARKER_LINEAGES <- c("EPI", "PrE", "TE", "Polar TE")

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

# Projected samples: output suffix -> 01_preprocessing.py object, sample key and display name.
PROJECTED_SAMPLES <- list(
  cap   = list(h5ad = "01_adata_cap_annotated.h5ad",   sample = "capsuled",   display = "Hatched"),
  uncap = list(h5ad = "01_adata_uncap_annotated.h5ad", sample = "uncapsuled", display = "Uncapsuled")
)

recode_zhao_lineage <- function(pred_eml) {
  vals <- as.character(pred_eml)
  dplyr::case_when(
    is.na(vals) ~ "Ambiguous",
    vals %in% c("Epiblast", "EPI") ~ "EPI",
    vals %in% c("Hypoblast", "HYO", "PrE") ~ "PrE",
    vals %in% c("Ambiguous", "low_cor", "nb_failed") ~ "Ambiguous",
    TRUE ~ vals
  )
}

project_sample <- function(h5ad_path, sample, sample_display, cor_cutoff = 0.5, seed = 1234L) {
  message(sprintf("=== Projecting Preimplantation %s from %s ===", sample_display, basename(h5ad_path)))
  sce <- read_h5ad_rhdf5(h5ad_path, layers = c("counts"), obsm = c("X_umap"))
  rownames(sce) <- make.unique(rownames(sce))
  colnames(sce) <- make.unique(colnames(sce))

  counts_mat <- SummarizedExperiment::assay(sce, "counts")
  temp.counts <- as.data.frame(as.matrix(counts_mat))
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  preprocessing_ct <- if ("cell_type" %in% colnames(cd)) as.character(cd$cell_type) else rep(NA_character_, ncol(sce))

  emb <- SingleCellExperiment::reducedDim(sce, "X_umap")
  preprocessing_meta <- data.frame(
    query_cell = colnames(sce),
    preprocessing_cell_type = trimws(preprocessing_ct),
    query_UMAP_1 = as.numeric(emb[, 1]),
    query_UMAP_2 = as.numeric(emb[, 2]),
    stringsAsFactors = FALSE
  )

  temp.counts.meta <- tibble::tibble(
    cell = colnames(temp.counts),
    EML = "query",
    group = "None",
    pj = "query"
  )

  set.seed(seed)
  milo_out <- FunMiloCal(temp.counts, temp.counts.meta, temp.cal = TRUE)
  if (!identical(milo_out$info, "neighborhood calculation")) {
    stop(sprintf("[%s] Expected miloR neighborhood aggregation to run, got: %s",
                 sample_display, milo_out$info))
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
    cor.cutoff = cor_cutoff
  )
  predict_out$HS <- milo_out$HS
  predict_out$raw.meta <- milo_out$raw.meta
  predict_out$query.sce.cor.out.mean <- sf_out$query.sce.cor.out.mean
  predict_out <- FunPredAnno(predict_out, cor.cutoff = cor_cutoff)

  ref_df <- predict_out$umap %>%
    dplyr::filter(pj != "query") %>%
    dplyr::select(cell, UMAP_1, UMAP_2, devTime, EML, pj)

  hcell_anno <- predict_out$anno %>%
    dplyr::select(Hcell = query_cell, Hcell_pred = pred_EML, Hcell_score = prediction_score_max)
  full_anno_unique <- predict_out$full.anno %>%
    dplyr::distinct(query_cell, .keep_all = TRUE)

  # Deduplicate cells in multiple Milo neighborhoods, preferring the neighborhood matching pred_EML with the highest score.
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
    dplyr::mutate(Hcell = as.character(Hcell)) %>%
    dplyr::select(-Hcell_pred, -Hcell_score, -match_pred)

  message(sprintf(
    "[Preimplantation %s] %d / %d single cells received Milo reference UMAP coordinates",
    sample_display, nrow(query_coords), ncol(sce)
  ))

  query_df <- query_coords %>%
    dplyr::left_join(preprocessing_meta, by = "query_cell") %>%
    dplyr::mutate(
      sample = .env$sample,
      sample_display = .env$sample_display,
      pred_lineage_display = recode_zhao_lineage(pred_EML)
    ) %>%
    dplyr::select(
      sample, sample_display, query_cell, Hcell, preprocessing_cell_type,
      pred_EML, sub_pred_EML, pred_lineage_display, stage,
      prediction_score_max, pred_psdt, UMAP_1, UMAP_2,
      query_UMAP_1, query_UMAP_2
    )

  unmapped_cells <- full_anno_unique %>%
    dplyr::filter(!(query_cell %in% query_coords$query_cell)) %>%
    dplyr::left_join(preprocessing_meta, by = "query_cell") %>%
    dplyr::mutate(
      sample = .env$sample,
      sample_display = .env$sample_display,
      pred_lineage_display = recode_zhao_lineage(pred_EML),
      Hcell = NA_character_,
      UMAP_1 = NA_real_,
      UMAP_2 = NA_real_
    ) %>%
    dplyr::select(dplyr::all_of(colnames(query_df)))

  list(
    ref_df = ref_df,
    query_df = query_df,
    full_table = dplyr::bind_rows(query_df, unmapped_cells),
    n_total_cells = ncol(sce),
    n_projected_coords = nrow(query_coords)
  )
}

# Keep lineages whose projected cells span at least MIN_SUPPORTING_NHOODS Milo neighbourhoods
# and represent at least MIN_LINEAGE_FRAC of non-Ambiguous mapped cells.
filter_supported_lineages <- function(query_df) {
  n_predicted <- nrow(query_df)
  valid <- dplyr::filter(query_df, !is.na(pred_EML) & !pred_EML %in% c("low_cor", "Ambiguous", "nb_failed"))
  support <- valid %>%
    dplyr::group_by(pred_EML) %>%
    dplyr::summarise(n_cells = dplyr::n(), n_nhoods = dplyr::n_distinct(Hcell), .groups = "drop") %>%
    dplyr::mutate(
      frac_cells   = n_cells / nrow(valid),
      lineage      = recode_zhao_lineage(pred_EML),
      keep_lineage = (n_nhoods >= MIN_SUPPORTING_NHOODS) & (frac_cells >= MIN_LINEAGE_FRAC)
    ) %>%
    dplyr::arrange(dplyr::desc(n_cells), pred_EML)

  dropped <- dplyr::filter(support, !keep_lineage)
  dropped_str <- if (nrow(dropped) > 0L) {
    paste(
      sprintf("%s (n=%d, %.2f%%, nhoods=%d)",
              dropped$pred_EML, dropped$n_cells, 100 * dropped$frac_cells, dropped$n_nhoods),
      collapse = ", "
    )
  } else {
    "none"
  }
  kept_cells <- valid$query_cell[valid$pred_EML %in% support$pred_EML[support$keep_lineage]]

  list(
    support = support,
    kept_cells = kept_cells,
    log = c(
      paste("Cells with a reference-mapping prediction:", n_predicted),
      paste("Cells with a non-Ambiguous Zhao call:", nrow(valid)),
      sprintf("Cells retained after requiring >= %d supporting Milo neighborhoods and >= %g%% of mapped cells: %d",
              MIN_SUPPORTING_NHOODS, 100 * MIN_LINEAGE_FRAC, length(kept_cells)),
      paste("Lineages dropped (below support threshold):", dropped_str),
      paste("Total cells dropped as low-confidence / low-support:", n_predicted - length(kept_cells))
    )
  )
}

# Applies the neighbourhood-support filter to one projected sample and writes its tables and
# projection object, each named with the sample's suffix (cap / uncap).
write_projection_outputs <- function(res, suffix) {
  out_table <- function(stem, ext = "csv") file.path(OUT_TABLES, sprintf("03_%s_%s.%s", stem, suffix, ext))

  supported <- filter_supported_lineages(res$query_df)
  write.csv(supported$support, out_table("lineage_support_filter"), row.names = FALSE)
  writeLines(supported$log, out_table("lowconf_removal", "log"))
  add_confident <- function(df) {
    dplyr::mutate(df, pred_lineage_confident = dplyr::if_else(
      query_cell %in% supported$kept_cells, pred_lineage_display, NA_character_
    ))
  }
  res$query_df <- add_confident(res$query_df)
  res$full_table <- add_confident(res$full_table)

  write.csv(res$full_table, out_table("zhao_reference_predictions"), row.names = FALSE)

  summary_out <- res$full_table %>%
    dplyr::group_by(sample, sample_display, pred_lineage_display) %>%
    dplyr::summarise(n_cells = dplyr::n(), n_confident = sum(!is.na(pred_lineage_confident)), .groups = "drop") %>%
    dplyr::mutate(pct_cells = round(100 * n_cells / sum(n_cells), 2)) %>%
    dplyr::relocate(n_confident, .after = pct_cells) %>%
    dplyr::arrange(dplyr::desc(n_cells), pred_lineage_display)
  write.csv(summary_out, out_table("zhao_summary_counts"), row.names = FALSE)

  confusion_tbl <- res$full_table %>%
    dplyr::group_by(preprocessing_cell_type, pred_lineage_display) %>%
    dplyr::summarise(n_cells = dplyr::n(), n_confident = sum(!is.na(pred_lineage_confident)), .groups = "drop") %>%
    dplyr::group_by(preprocessing_cell_type) %>%
    dplyr::mutate(pct_within_preprocessing = round(100 * n_cells / sum(n_cells), 2)) %>%
    dplyr::ungroup() %>%
    dplyr::relocate(n_confident, .after = pct_within_preprocessing) %>%
    dplyr::arrange(preprocessing_cell_type, dplyr::desc(n_cells), pred_lineage_display)
  write.csv(confusion_tbl, out_table("zhao_vs_preprocessing_confusion"), row.names = FALSE)

  saveRDS(
    list(
      ref_df = res$ref_df,
      query_df = res$query_df,
      full_table = res$full_table,
      summary = summary_out,
      confusion = confusion_tbl,
      n_total = res$n_total_cells,
      n_projected_coords = res$n_projected_coords
    ),
    file.path(OUT_OBJECTS, sprintf("03_zhao_projection_%s.rds", suffix))
  )
}

# Lineage markers on the 01_preprocessing.py annotation, using the log1p_norm layer as Seurat's data layer.
find_cap_markers <- function(h5ad_path) {
  sce <- read_h5ad_rhdf5(h5ad_path, layers = c("log1p_norm"))
  expr <- methods::as(SummarizedExperiment::assay(sce, "log1p_norm"), "dgCMatrix")
  lineage <- trimws(as.character(SummarizedExperiment::colData(sce)$cell_type))

  # Put the log1p_norm layer in the data layer so FindAllMarkers runs without re-normalizing.
  seu <- SeuratObject::CreateSeuratObject(counts = expr, min.cells = 0, min.features = 0)
  seu <- SeuratObject::SetAssayData(seu, layer = "data", new.data = expr)
  present <- intersect(MARKER_LINEAGES, unique(lineage))
  SeuratObject::Idents(seu) <- factor(lineage, levels = present)
  markers <- Seurat::FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)

  genes <- select_top_markers(markers, present, n = 6L)
  list(markers = markers, dotplot = build_marker_dot_table(expr, lineage, genes, present))
}

main <- function() {
  con <- init_script_log("03_reference_mapping")
  on.exit(close_script_log(con), add = TRUE)

  # Packages required here and by the sourced Zhao et al. (2025) main.function.R.
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(tibble)
    library(data.table)
    library(miloR)
    library(SingleCellExperiment)
    library(scater)
    library(scran)
    library(igraph)
    library(batchelor)
    library(uwot)
    library(caret)
    library(kernlab)
  })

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
  # main.function.R loads reference models via paths relative to tool_dir.
  setwd(tool_dir)
  source(file.path(tool_dir, "main.function.R"))

  # Override FunRestricted_knn_cdx from main.function.R: BiocNeighbors 2.x requires matrix input.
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

  projections <- lapply(PROJECTED_SAMPLES, function(smp) {
    project_sample(file.path(OUT_OBJECTS, smp$h5ad), smp$sample, smp$display, cor_cutoff = 0.5, seed = 1234L)
  })
  setwd(orig_wd)

  for (suffix in names(projections)) {
    write_projection_outputs(projections[[suffix]], suffix)
  }

  markers_cap <- find_cap_markers(file.path(OUT_OBJECTS, "01_adata_cap_annotated.h5ad"))
  write.csv(markers_cap$markers, file.path(OUT_TABLES, "03_cap_DEG_by_celltype.csv"), row.names = FALSE)
  write.csv(markers_cap$dotplot, file.path(OUT_TABLES, "03_cap_top6_markers_dotplot.csv"), row.names = FALSE)
  message(sprintf("Extended Data Fig 5c markers: %d genes", length(unique(markers_cap$dotplot$gene))))
  message("03_reference_mapping completed successfully.")
}

main()
