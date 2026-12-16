#!/usr/bin/env Rscript
# Manual lineage annotation and EVT subclustering for Postimplantation Hatched.
#
# Subclusters Cluster 1 (CTB vs EVT), scores cells against top-50 published lineage markers
# (Xiang et al. 2020; Zhao et al. 2025), and overlays the manual EVT subcluster onto
# the confident calls from 03_reference_mapping.R (`lineage_with_evt`), used by 05_figures.R and
# 03_across_implantation.

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))
assert_no_cli_args("04_manual_annotation")
source(file.path(REPO_ROOT, "style", "marker_dotplot.R"))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(readxl)
  library(dplyr)
  library(tibble)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

XIANG_LINEAGES <- c("Post-CTBs", "STBs", "EVTs")
ZHAO_LINEAGES  <- c("Epiblast", "Hypoblast", "TE")
MODULE_TOP_N   <- 50L

# Marker-signature name -> manual lineage label, in display order.
SIGNATURE_TO_MANUAL <- c(
  "EPI"       = "EPI",
  "Hypoblast" = "Hypoblast",
  "TE"        = "TE",
  "Post-CTBs" = "CTB",
  "STBs"      = "STB",
  "EVTs"      = "EVT"
)
SCORE_LINEAGES       <- names(SIGNATURE_TO_MANUAL)
MANUAL_LINEAGE_ORDER <- unname(SIGNATURE_TO_MANUAL)

# Extend LNCRNA_NAME_PATTERN (style/marker_dotplot.R) to also exclude miRNA, Rfam, and 5S rRNA IDs.
NONCODING_PATTERN <- paste(
  LNCRNA_NAME_PATTERN,
  "^RF[0-9]+",
  "^RNA5S",
  "^MIR[0-9]+",
  sep = "|"
)

safe_id <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

# Parse Xiang et al. (2020) Table S4.1 multi-block layout for selected trophoblast subtypes.
parse_xiang_s41 <- function(xlsx_path, keep_celltypes = XIANG_LINEAGES) {
  if (!file.exists(xlsx_path)) stop("Xiang et al. (2020) spreadsheet not found: ", xlsx_path)
  raw <- suppressMessages(
    readxl::read_excel(xlsx_path, sheet = "S4.1", col_names = FALSE, .name_repair = "minimal")
  )

  hdr_pattern <- "^Genes specific for (.+),\\s*No\\.of Genes=([0-9]+)$"
  hdr_row <- NA_integer_
  for (r in seq_len(min(10L, nrow(raw)))) {
    vals <- trimws(as.character(unlist(raw[r, ])))
    if (any(grepl(hdr_pattern, vals), na.rm = TRUE)) {
      hdr_row <- r
      break
    }
  }
  if (is.na(hdr_row)) stop("Could not locate block headers in sheet S4.1 of ", xlsx_path)

  hdr_vals <- trimws(as.character(unlist(raw[hdr_row, ])))
  start_cols <- which(grepl(hdr_pattern, hdr_vals))

  blocks <- lapply(start_cols, function(c0) {
    banner <- hdr_vals[c0]
    ct <- sub(hdr_pattern, "\\1", banner)
    if (!ct %in% keep_celltypes) return(NULL)

    n_expected <- as.integer(sub(hdr_pattern, "\\2", banner))
    sub_cols <- c0:min(c0 + 9L, ncol(raw))
    col_titles <- trimws(as.character(unlist(raw[hdr_row + 1L, sub_cols])))
    if (length(sub_cols) < 10L || !grepl("^Gene ENSEMBL", col_titles[1]) || !grepl("^Correlation", col_titles[2])) {
      stop(sprintf("Unexpected column layout under '%s' at column %d", banner, c0))
    }

    dat <- raw[(hdr_row + 2L):nrow(raw), sub_cols[1:3]]
    colnames(dat) <- c("ensembl_raw", "correlation", "published_gene")
    dat <- dat %>%
      dplyr::filter(!is.na(ensembl_raw) & nzchar(trimws(as.character(ensembl_raw)))) %>%
      dplyr::transmute(
        source_paper   = "Xiang et al. 2020",
        lineage        = ct,
        source_label   = ct,
        rank           = dplyr::row_number(),
        published_gene = trimws(as.character(published_gene)),
        ensembl_id     = sub("[._].*$", "", trimws(as.character(ensembl_raw))),
        correlation    = as.numeric(correlation)
      )
    if (nrow(dat) != n_expected) {
      stop(sprintf("Row count mismatch for Xiang '%s': parsed %d, expected %d", ct, nrow(dat), n_expected))
    }
    dat
  })

  out <- dplyr::bind_rows(blocks)
  missing_ct <- setdiff(keep_celltypes, unique(out$lineage))
  if (length(missing_ct) > 0L) stop("Missing Xiang S4.1 subtypes: ", paste(missing_ct, collapse = ", "))
  out
}

# Parse Zhao et al. (2025) marker sheet for selected embryonic lineages.
parse_zhao_xls <- function(xls_path, keep_clusters = ZHAO_LINEAGES) {
  if (!file.exists(xls_path)) stop("Zhao et al. (2025) spreadsheet not found: ", xls_path)
  sheets <- readxl::excel_sheets(xls_path)
  raw <- suppressMessages(readxl::read_excel(xls_path, sheet = sheets[1]))
  req_cols <- c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene", "ave_exp")
  miss_cols <- setdiff(req_cols, colnames(raw))
  if (length(miss_cols) > 0L) stop("Missing columns in Zhao .xls: ", paste(miss_cols, collapse = ", "))

  out <- raw %>%
    dplyr::mutate(cluster = trimws(as.character(cluster)), gene = trimws(as.character(gene))) %>%
    dplyr::filter(cluster %in% keep_clusters) %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(rank = dplyr::row_number()) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      source_paper   = "Zhao et al. 2025",
      lineage        = ifelse(cluster == "Epiblast", "EPI", cluster),
      source_label   = cluster,
      rank           = rank,
      published_gene = gene,
      ensembl_id     = NA_character_,
      avg_log2FC     = as.numeric(avg_log2FC)
    )
  missing_cl <- setdiff(keep_clusters, unique(out$source_label))
  if (length(missing_cl) > 0L) stop("Missing Zhao lineages: ", paste(missing_cl, collapse = ", "))
  out
}

# Match published symbols to Seurat features directly, then via unique Ensembl ID or HGNC alias.
resolve_seurat_genes <- function(df, seurat_genes) {
  pub <- df$published_gene
  matched <- ifelse(pub %in% seurat_genes, pub, NA_character_)
  match_type <- ifelse(!is.na(matched), "direct", "unmatched")

  lookup_unique_symbol <- function(keys_vec, keytype) {
    valid_keys <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = keytype)
    q_keys <- intersect(unique(keys_vec), valid_keys)
    if (length(q_keys) == 0L) return(stats::setNames(character(0), character(0)))
    tbl <- suppressMessages(
      AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = q_keys,
                            keytype = keytype, columns = "SYMBOL")
    ) %>%
      dplyr::filter(!is.na(SYMBOL), SYMBOL %in% seurat_genes) %>%
      dplyr::group_by(key = .data[[keytype]]) %>%
      dplyr::filter(dplyr::n_distinct(SYMBOL) == 1L) %>%
      dplyr::summarise(SYMBOL = dplyr::first(SYMBOL), .groups = "drop")
    stats::setNames(tbl$SYMBOL, tbl$key)
  }

  if ("ensembl_id" %in% colnames(df)) {
    need_ens <- which(is.na(matched) & !is.na(df$ensembl_id) & grepl("^ENSG", df$ensembl_id))
    if (length(need_ens) > 0L) {
      lk <- lookup_unique_symbol(df$ensembl_id[need_ens], "ENSEMBL")
      hit <- lk[df$ensembl_id[need_ens]]
      ok <- !is.na(hit)
      matched[need_ens[ok]] <- unname(hit[ok])
      match_type[need_ens[ok]] <- "ensembl_hgnc_update"
    }
  }

  need_alias <- which(is.na(matched) & !is.na(pub) & nzchar(pub))
  if (length(need_alias) > 0L) {
    lk <- lookup_unique_symbol(pub[need_alias], "ALIAS")
    hit <- lk[pub[need_alias]]
    ok <- !is.na(hit)
    matched[need_alias[ok]] <- unname(hit[ok])
    match_type[need_alias[ok]] <- "alias_hgnc_update"
  }

  chk <- ifelse(!is.na(matched), matched, pub)
  df$seurat_gene <- matched
  df$match_type  <- match_type
  df$in_object   <- !is.na(matched)
  df$is_lncrna_or_clone <- grepl("^ENSG", chk) | grepl(NONCODING_PATTERN, chk) |
    grepl("^ENSG", pub) | grepl(NONCODING_PATTERN, pub)
  df
}

summarize_scores_by_subcluster <- function(sc_mat, winners, grp_vec) {
  sig_order <- colnames(sc_mat)
  grp_lvls  <- levels(grp_vec)
  rows <- list()
  for (g in grp_lvls) {
    idx <- which(grp_vec == g)
    sub_m <- sc_mat[idx, , drop = FALSE]
    sub_w <- winners[idx]
    for (s in sig_order) {
      v <- sub_m[, s]
      rows[[length(rows) + 1L]] <- data.frame(
        subcluster     = g,
        signature      = s,
        n_cells        = length(idx),
        mean_score     = round(mean(v), 4),
        median_score   = round(stats::median(v), 4),
        p95_score      = round(as.numeric(stats::quantile(v, 0.95)), 4),
        n_top_winner   = sum(as.character(sub_w) == s),
        pct_top_winner = round(100 * mean(as.character(sub_w) == s), 1),
        stringsAsFactors = FALSE
      )
    }
  }
  dplyr::bind_rows(rows)
}

main <- function() {
  con <- init_script_log("04_manual_annotation")
  on.exit(close_script_log(con), add = TRUE)
  set.seed(1234)

  marker_paths <- resolve_marker_spreadsheets()
  xiang_path   <- marker_paths$xiang
  zhao_path    <- marker_paths$zhao

  message("1. Parsing Xiang et al. (2020) S4.1 (Post-CTBs, STBs, EVTs) and Zhao et al. (2025) (EPI, Hypoblast, TE)...")
  xiang_raw <- parse_xiang_s41(xiang_path, keep_celltypes = XIANG_LINEAGES)
  zhao_raw  <- parse_zhao_xls(zhao_path, keep_clusters = ZHAO_LINEAGES)

  message("2. Loading clustered object (02_cluster.R) and subclustering Cluster 1...")
  seu <- readRDS(file.path(OUT_OBJECTS, "02_cluster.rds"))
  SeuratObject::DefaultAssay(seu) <- "SoupX"

  if ("condition" %in% colnames(seu@meta.data) && !all(as.character(seu$condition) == "Hatched")) {
    stop("04_manual_annotation is defined only for Hatched; found non-Hatched cells in 02_cluster.rds.")
  }

  cl_levels <- as.character(sort(as.numeric(unique(as.character(seu$seurat_clusters)))))
  seu@meta.data$seurat_clusters <- factor(as.character(seu$seurat_clusters), levels = cl_levels)
  SeuratObject::Idents(seu) <- seu@meta.data$seurat_clusters

  # Subcluster Cluster 1 on the SNN graph to separate CTB (1_0) from EVT (1_1).
  snn_name <- grep("_snn$", names(seu@graphs), value = TRUE)[1]
  if (is.na(snn_name)) stop("No SNN graph in 02_cluster.rds; re-run 02_cluster.R.")
  seu <- Seurat::FindSubCluster(
    seu, cluster = "1", graph.name = snn_name,
    subcluster.name = "subcluster", resolution = 0.15, algorithm = 1
  )
  sub_levels <- c("0", "1_0", "1_1", setdiff(cl_levels, c("0", "1")))
  sub_levels <- intersect(sub_levels, unique(as.character(seu$subcluster)))
  seu@meta.data$subcluster <- factor(as.character(seu$subcluster), levels = sub_levels)

  # Attach reference UMAP coordinates and lineage calls from 03_reference_mapping.R.
  seu_03 <- readRDS(file.path(OUT_OBJECTS, "03_reference_mapping.rds"))

  q_emb <- SeuratObject::Embeddings(seu, "umap")
  seu@meta.data$UMAP1             <- as.numeric(q_emb[, 1])
  seu@meta.data$UMAP2             <- as.numeric(q_emb[, 2])
  seu@meta.data$ref_UMAP1         <- NA_real_
  seu@meta.data$ref_UMAP2         <- NA_real_
  seu@meta.data$refmap_raw_call  <- "Unmapped"
  seu@meta.data$refmap_confident <- NA_character_

  common_bc <- intersect(colnames(seu), colnames(seu_03))
  ref_emb <- SeuratObject::Embeddings(seu_03, "ref_umap")
  seu@meta.data[common_bc, "ref_UMAP1"]         <- as.numeric(ref_emb[common_bc, 1])
  seu@meta.data[common_bc, "ref_UMAP2"]         <- as.numeric(ref_emb[common_bc, 2])
  seu@meta.data[common_bc, "refmap_raw_call"]  <- as.character(seu_03@meta.data[common_bc, "lineage_std"])
  seu@meta.data[common_bc, "refmap_confident"] <- as.character(seu_03@meta.data[common_bc, "lineage_confident"])
  rm(seu_03)

  # Build reference-mapping status labels (including dropped low-support lineages) for the per-cell table.
  sup_csv <- file.path(OUT_TABLES, "03_lineage_support_filter.csv")
  if (!file.exists(sup_csv)) {
    stop("Missing reference-mapping lineage support table: ", sup_csv)
  }
  low_sup <- utils::read.csv(sup_csv, stringsAsFactors = FALSE) %>%
    dplyr::filter(!as.logical(keep_lineage)) %>%
    dplyr::group_by(lineage) %>%
    dplyr::summarise(n_nhoods = max(as.integer(n_nhoods)), .groups = "drop")
  low_sup_lbl <- stats::setNames(
    sprintf("%s (%d nhood%s)", low_sup$lineage, low_sup$n_nhoods, ifelse(low_sup$n_nhoods == 1L, "", "s")),
    low_sup$lineage
  )

  raw_call  <- as.character(seu@meta.data$refmap_raw_call)
  conf_call <- as.character(seu@meta.data$refmap_confident)
  seu@meta.data$refmap_status <- dplyr::case_when(
    !is.na(conf_call)                ~ conf_call,
    raw_call %in% names(low_sup_lbl) ~ unname(low_sup_lbl[raw_call]),
    raw_call == "Unmapped"           ~ "Unmapped",
    TRUE                             ~ "Ambiguous/Low_cor"
  )

  expr_mat <- SeuratObject::GetAssayData(seu, assay = "SoupX", layer = "data")
  rn <- rownames(expr_mat)

  # Resolve published symbols and select Top-50 marker sets across the 6 lineages
  xiang_df <- resolve_seurat_genes(xiang_raw, rn)
  zhao_df  <- resolve_seurat_genes(zhao_raw, rn)

  combined_markers <- dplyr::bind_rows(
    zhao_df %>% dplyr::transmute(
      source_paper, lineage, source_label, rank, published_gene, ensembl_id,
      seurat_gene, match_type, in_object, is_lncrna_or_clone,
      metric_name = "avg_log2FC", metric_value = avg_log2FC
    ),
    xiang_df %>% dplyr::transmute(
      source_paper, lineage, source_label, rank, published_gene, ensembl_id,
      seurat_gene, match_type, in_object, is_lncrna_or_clone,
      metric_name = "correlation", metric_value = correlation
    )
  ) %>%
    dplyr::mutate(lineage = factor(lineage, levels = SCORE_LINEAGES)) %>%
    dplyr::arrange(lineage, rank) %>%
    dplyr::group_by(lineage) %>%
    dplyr::mutate(
      is_unique_match = in_object & !duplicated(seurat_gene),
      clean_rank      = ifelse(is_unique_match & !is_lncrna_or_clone,
                               cumsum(is_unique_match & !is_lncrna_or_clone), NA_integer_),
      in_top50_set    = !is.na(clean_rank) & clean_rank <= MODULE_TOP_N
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(lineage = as.character(lineage))

  write.csv(combined_markers, file.path(OUT_TABLES, "04_curated_lineage_markers.csv"), row.names = FALSE)

  top50_sets <- stats::setNames(
    lapply(SCORE_LINEAGES, function(l) {
      combined_markers$seurat_gene[combined_markers$lineage == l & combined_markers$in_top50_set]
    }),
    SCORE_LINEAGES
  )

  message(sprintf(
    "3. Computing Top-%d module scores (%s)...",
    MODULE_TOP_N,
    paste(sprintf("%s=%d", SCORE_LINEAGES, sapply(top50_sets, length)), collapse = ", ")
  ))

  seu_sc <- Seurat::AddModuleScore(
    seu, features = top50_sets, assay = "SoupX", name = "MOD50_", seed = 1234
  )
  score_mat <- as.matrix(seu_sc@meta.data[, paste0("MOD50_", seq_along(SCORE_LINEAGES)), drop = FALSE])
  colnames(score_mat) <- SCORE_LINEAGES
  rm(seu_sc)

  module_winner <- factor(
    SCORE_LINEAGES[max.col(score_mat, ties.method = "first")],
    levels = SCORE_LINEAGES
  )
  for (lin in SCORE_LINEAGES) {
    seu@meta.data[[paste0("Score_", safe_id(lin))]] <- as.numeric(score_mat[, lin])
  }
  seu@meta.data$module_winner <- module_winner

  subcluster_scores_df <- summarize_scores_by_subcluster(score_mat, module_winner, seu@meta.data$subcluster)
  write.csv(subcluster_scores_df, file.path(OUT_TABLES, "04_module_scores_by_subcluster.csv"), row.names = FALSE)

  # Assign each subcluster to its top-scoring Top-50 lineage signature
  subcluster_top_sig <- subcluster_scores_df %>%
    dplyr::group_by(subcluster) %>%
    dplyr::slice_max(order_by = mean_score, n = 1L, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(assigned_lineage = unname(SIGNATURE_TO_MANUAL[signature]))

  sub_to_lin <- stats::setNames(subcluster_top_sig$assigned_lineage, subcluster_top_sig$subcluster)
  # Guard against clustering drift changing subcluster-to-lineage assignments.
  expected_map <- c(
    "0"   = "STB",
    "1_0" = "CTB",
    "1_1" = "EVT",
    "2"   = "TE",
    "3"   = "EPI",
    "4"   = "CTB",
    "5"   = "Hypoblast",
    "6"   = "TE",
    "7"   = "EPI",
    "8"   = "Hypoblast",
    "9"   = "STB"
  )
  if (!identical(sub_to_lin[names(expected_map)], expected_map)) {
    stop(
      "Unexpected Top-50 subcluster winner map: ",
      paste(sprintf("%s->%s", names(sub_to_lin), sub_to_lin), collapse = ", ")
    )
  }

  sub_chr <- as.character(seu@meta.data$subcluster)
  seu@meta.data$manual_lineage <- factor(unname(sub_to_lin[sub_chr]), levels = MANUAL_LINEAGE_ORDER)

  manual_summary_tbl <- seu@meta.data %>%
    dplyr::group_by(manual_lineage) %>%
    dplyr::summarise(
      n_cells            = dplyr::n(),
      pct_cells          = round(100 * dplyr::n() / ncol(seu), 2),
      source_subclusters = paste(sort(unique(as.character(subcluster)), method = "radix"), collapse = ", "),
      median_nFeature    = round(stats::median(nFeature_RNA), 1),
      mean_Score_EPI     = round(mean(Score_EPI), 3),
      mean_Score_Hypo    = round(mean(Score_Hypoblast), 3),
      mean_Score_TE      = round(mean(Score_TE), 3),
      mean_Score_PostCTB = round(mean(Score_Post_CTBs), 3),
      mean_Score_STB     = round(mean(Score_STBs), 3),
      mean_Score_EVT     = round(mean(Score_EVTs), 3),
      .groups = "drop"
    )
  write.csv(manual_summary_tbl, file.path(OUT_TABLES, "04_manual_lineage_summary.csv"), row.names = FALSE)
  message("Manual lineage summary:")
  print(manual_summary_tbl)

  # lineage_with_evt = confident reference-mapping call, with cells in the manual EVT subcluster relabelled EVT.
  # Its markers feed the Extended Data Fig 6b dot plot.
  message("4. Computing FindAllMarkers across reference-mapped lineages with EVT relabelled...")
  seu@meta.data$lineage_with_evt <- ifelse(
    !is.na(conf_call) & as.character(seu@meta.data$manual_lineage) == "EVT", "EVT", conf_call
  )
  mapped_bc <- colnames(seu)[!is.na(seu@meta.data$lineage_with_evt)]
  seu_mapped <- subset(seu, cells = mapped_bc)
  evt_lineage_order <- order_lineages(seu_mapped@meta.data$lineage_with_evt, preferred = MANUAL_LINEAGE_ORDER)
  SeuratObject::Idents(seu_mapped) <- factor(seu_mapped@meta.data$lineage_with_evt, levels = evt_lineage_order)
  evt_deg_df <- Seurat::FindAllMarkers(
    seu_mapped, assay = "SoupX", only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE
  )
  write.csv(evt_deg_df, file.path(OUT_TABLES, "04_hatched_DEG_by_lineage_with_evt.csv"), row.names = FALSE)

  evt_dot_genes <- select_top_markers(evt_deg_df, evt_lineage_order, n = 6L)
  evt_dotplot_top6_df <- build_marker_dot_table(
    expr_mat[, mapped_bc, drop = FALSE], seu_mapped@meta.data$lineage_with_evt, evt_dot_genes, evt_lineage_order
  )
  write.csv(evt_dotplot_top6_df, file.path(OUT_TABLES, "04_lineage_with_evt_marker_dotplot.csv"), row.names = FALSE)
  rm(seu_mapped)

  per_cell_out <- seu@meta.data %>%
    tibble::rownames_to_column("barcode") %>%
    dplyr::select(
      barcode, seurat_clusters, subcluster, manual_lineage,
      UMAP1, UMAP2, ref_UMAP1, ref_UMAP2,
      refmap_confident, refmap_status, lineage_with_evt, module_winner,
      Score_EPI, Score_Hypoblast, Score_TE, Score_Post_CTBs, Score_STBs, Score_EVTs
    )
  write.csv(per_cell_out, file.path(OUT_TABLES, "04_per_cell_manual_annotation.csv"), row.names = FALSE)

  message("04_manual_annotation completed successfully.")
}

main()
