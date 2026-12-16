#!/usr/bin/env Rscript
# Preimplantation Hatched vs Uncapsuled pseudobulk edgeR DEGs
# and ranked GSEA (KEGG, GO).

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))

suppressPackageStartupMessages({
  library(rhdf5)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
  library(edgeR)
  library(limma)
  library(clusterProfiler)
  library(fgsea)
  library(org.Hs.eg.db)
  library(DOSE)
  library(AnnotationDbi)
  library(BiocParallel)
  library(dplyr)
})

# Keep fgsea/clusterProfiler single-threaded for deterministic RNG reproducibility.
BiocParallel::register(BiocParallel::SerialParam())

KEGG_GMT_FILENAME <- "c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt"
KEGG_GMT_SHA256   <- "06a5d7f82d90a0a6a2e464579d049fc42d279fc23fa9f79a956e56c4a442447f"

resolve_kegg_gmt_path <- function() {
  p <- file.path(REF_DIR, KEGG_GMT_FILENAME)
  if (file.exists(p) && !dir.exists(p) && isTRUE(file.info(p)$size > 0)) return(p)
  stop(
    "Missing MSigDB KEGG legacy GMT (", p,
    "). Run ./fetch_references.sh (or ./run_all.sh --fetch-refs) first."
  )
}

# Randomly split cells in each condition x group into equal-sized pseudobulk replicates.
make_pseudobulk_r <- function(counts_mat, samples, groups, splits = 3L, min_cells = 10L) {
  conds <- sort(unique(as.character(samples)), method = "radix")
  ctypes <- sort(unique(as.character(groups)), method = "radix")
  mats <- list()
  meta_rows <- list()

  for (cond in conds) {
    for (ctype in ctypes) {
      idx <- which(samples == cond & groups == ctype)
      if (length(idx) < min_cells) next
      perm <- if (length(idx) == 1L) idx else sample(idx)
      n <- length(perm)
      q <- n %/% splits
      r <- n %% splits
      sizes <- rep(q, splits) + c(rep(1L, r), rep(0L, splits - r))
      chunks <- split(perm, rep(seq_len(splits), times = sizes))
      for (k in seq_along(chunks)) {
        pos <- chunks[[k]]
        if (length(pos) < min_cells) next
        pb_id <- sprintf("%s.%s.rep%d", cond, ctype, k)
        mats[[pb_id]] <- Matrix::rowSums(counts_mat[, pos, drop = FALSE])
        meta_rows[[pb_id]] <- data.frame(
          sample_id = pb_id,
          samples = cond,
          group = ctype,
          replicate = paste0("rep", k),
          n_cells = length(pos),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(mats) == 0L) stop("No pseudobulk replicates met min_cells = ", min_cells)
  pb_mat <- do.call(cbind, mats)
  rownames(pb_mat) <- rownames(counts_mat)
  meta_df <- do.call(rbind, meta_rows)
  rownames(meta_df) <- meta_df$sample_id
  list(counts = pb_mat, meta = meta_df)
}

fit_edger_ql <- function(pb_counts, grp_vec) {
  grp <- factor(grp_vec)
  y <- edgeR::DGEList(counts = pb_counts, group = grp)
  keep <- edgeR::filterByExpr(y)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)
  design <- stats::model.matrix(~0 + grp)
  colnames(design) <- levels(grp)
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)
  list(fit = fit, design = design)
}

write_contrast_tables <- function(fit_obj, contrast_str, ct_label, q_cut = 0.05, lfc_cut = 0.25) {
  con <- limma::makeContrasts(contrasts = contrast_str, levels = colnames(fit_obj$design))
  qlf <- edgeR::glmQLFTest(fit_obj$fit, contrast = con)
  tab <- edgeR::topTags(qlf, n = Inf)$table
  de_df <- data.frame(
    logfoldchanges = tab$logFC,
    scores = tab$logCPM,
    F = tab$F,
    pvals = tab$PValue,
    pvals_adj = tab$FDR,
    gene = rownames(tab),
    manual_celltype = ct_label,
    stringsAsFactors = FALSE
  )
  utils::write.csv(de_df, file.path(OUT_TABLES, sprintf("05_edgeR_%s.csv", ct_label)), row.names = FALSE)

  sig_mask <- !is.na(de_df$logfoldchanges) & !is.na(de_df$pvals_adj) &
    abs(de_df$logfoldchanges) > lfc_cut & de_df$pvals_adj < q_cut
  sub <- de_df[sig_mask, , drop = FALSE]
  sig_df <- data.frame(
    gene = sub$gene,
    log2FC = sub$logfoldchanges,
    FDR = sub$pvals_adj,
    direction = ifelse(sub$logfoldchanges > 0, "up", "down"),
    stringsAsFactors = FALSE
  )
  if (nrow(sig_df) > 0L) {
    sig_df <- sig_df[order(sig_df$FDR, -abs(sig_df$log2FC), sig_df$gene), , drop = FALSE]
  }
  utils::write.csv(
    sig_df,
    file.path(OUT_TABLES, sprintf("05_sig_%s_q%.2f_lfc%.2f.csv", ct_label, q_cut, lfc_cut)),
    row.names = FALSE
  )
  message(sprintf("[%s] tested=%d, sig=%d (up=%d, down=%d)", ct_label, nrow(de_df), nrow(sig_df),
                  sum(sig_df$direction == "up"), sum(sig_df$direction == "down")))
  list(de = de_df, sig = sig_df)
}

load_gmt_t2g <- function(gmt_path, collection, expected_sha256 = NULL) {
  if (!file.exists(gmt_path) || dir.exists(gmt_path) || !isTRUE(file.info(gmt_path)$size > 0)) {
    stop(
      "Missing MSigDB ", collection, " GMT at ", gmt_path,
      ". Run ./fetch_references.sh (or ./run_all.sh --fetch-refs) first."
    )
  }
  if (!is.null(expected_sha256)) {
    con <- file(gmt_path, open = "rb")
    on.exit(close(con), add = TRUE)
    actual <- tolower(paste0(as.character(openssl::sha256(con)), collapse = ""))
    if (!identical(actual, tolower(expected_sha256))) {
      stop(sprintf(
        "SHA-256 mismatch for %s: got %s, expected %s. Re-run ./fetch_references.sh --force.",
        gmt_path, actual, expected_sha256
      ))
    }
  }
  t2g <- clusterProfiler::read.gmt(gmt_path)
  colnames(t2g) <- c("term", "gene")
  t2g$term <- as.character(t2g$term)
  t2g$gene <- as.character(t2g$gene)
  message(sprintf("Loaded %s GMT (%s): %d pathways, %d gene-term pairs.",
                  collection, gmt_path, length(unique(t2g$term)), nrow(t2g)))
  t2g
}

# Rank genes by signed sqrt(F) from the edgeR quasi-likelihood F-test.
build_ranked_symbol_vec <- function(de_df) {
  df <- de_df %>%
    dplyr::filter(
      !is.na(gene), nzchar(gene),
      !is.na(logfoldchanges), is.finite(logfoldchanges),
      !is.na(F), is.finite(F), F >= 0
    ) %>%
    dplyr::mutate(rank_stat = sign(logfoldchanges) * sqrt(F)) %>%
    dplyr::arrange(dplyr::desc(abs(rank_stat)), dplyr::desc(abs(logfoldchanges)), gene) %>%
    dplyr::distinct(gene, .keep_all = TRUE) %>%
    dplyr::arrange(dplyr::desc(rank_stat), dplyr::desc(logfoldchanges), gene)

  stats::setNames(df$rank_stat, df$gene)
}

# Map symbols to Entrez IDs, keeping the strongest |rank_stat| on duplicates.
symbol_ranks_to_entrez <- function(sym_ranks) {
  syms <- names(sym_ranks)
  ids <- suppressMessages(suppressWarnings(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = syms,
      columns = c("ENTREZID", "SYMBOL"),
      keytype = "SYMBOL"
    )
  ))
  ids <- ids[!is.na(ids$ENTREZID) & nzchar(ids$ENTREZID), , drop = FALSE]
  ids$stat <- sym_ranks[ids$SYMBOL]
  ids <- ids[!duplicated(ids$SYMBOL), , drop = FALSE]
  ids <- ids[order(-abs(ids$stat), ids$ENTREZID, method = "radix"), , drop = FALSE]
  ids <- ids[!duplicated(ids$ENTREZID), , drop = FALSE]
  ids <- ids[order(-ids$stat, ids$ENTREZID, method = "radix"), , drop = FALSE]
  stats::setNames(ids$stat, as.character(ids$ENTREZID))
}

# Run MSigDB symbol GSEA, retaining FDR-significant pathways (matching gseGO).
run_symbol_gsea <- function(ranks, t2g, fdr_cut = 0.05) {
  set.seed(0)
  res <- suppressMessages(suppressWarnings(
    clusterProfiler::GSEA(
      geneList      = ranks,
      TERM2GENE     = t2g,
      minGSSize     = 10,
      maxGSSize     = 500,
      pvalueCutoff  = fdr_cut,
      pAdjustMethod = "BH",
      eps           = 0,
      by            = "fgsea",
      seed          = TRUE,
      verbose       = FALSE
    )
  ))
  if (is.null(res)) return(data.frame())
  as.data.frame(res)
}

annotate_gsea_df <- function(df, ct) {
  if (nrow(df) > 0L) {
    df$cell_type <- ct
    df$direction <- ifelse(df$NES > 0, "up", "down")
    df$leading_edge_n <- vapply(strsplit(as.character(df$core_enrichment), "/", fixed = TRUE), length, integer(1))
  }
  df
}

run_gsea_for_group <- function(ct, de_df, kegg_t2g, fdr_cut = 0.05) {
  sym_ranks <- build_ranked_symbol_vec(de_df)
  ent_ranks <- symbol_ranks_to_entrez(sym_ranks)

  message(sprintf("[%s] GSEA ranked genes: %d symbols, %d Entrez IDs", ct, length(sym_ranks), length(ent_ranks)))

  kegg_df <- annotate_gsea_df(run_symbol_gsea(sym_ranks, kegg_t2g, fdr_cut = fdr_cut), ct)

  # Run GO GSEA per ontology, retaining FDR-significant terms.
  go_dfs <- list()
  for (ont in c("BP", "CC", "MF")) {
    set.seed(0)
    g_go <- suppressMessages(suppressWarnings(
      clusterProfiler::gseGO(
        geneList      = ent_ranks,
        OrgDb         = org.Hs.eg.db::org.Hs.eg.db,
        keyType       = "ENTREZID",
        ont           = ont,
        minGSSize     = 10,
        maxGSSize     = 500,
        pvalueCutoff  = fdr_cut,
        pAdjustMethod = "BH",
        eps           = 0,
        by            = "fgsea",
        seed          = TRUE,
        verbose       = FALSE
      )
    ))
    gdf <- data.frame()
    if (!is.null(g_go) && nrow(as.data.frame(g_go)) > 0L) {
      g_go_read <- DOSE::setReadable(g_go, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID")
      gdf <- as.data.frame(g_go_read)
      gdf$ont <- ont
      gdf <- annotate_gsea_df(gdf, ct)
    }
    go_dfs[[ont]] <- gdf
  }

  summarize_db <- function(df, db_name) {
    if (nrow(df) == 0L) {
      return(data.frame(
        cell_type = ct, database = db_name, n_sig = 0L, n_up = 0L, n_down = 0L,
        stringsAsFactors = FALSE
      ))
    }
    sig <- df[!is.na(df$p.adjust) & df$p.adjust < fdr_cut, , drop = FALSE]
    data.frame(
      cell_type = ct, database = db_name,
      n_sig = nrow(sig),
      n_up = sum(sig$NES > 0),
      n_down = sum(sig$NES < 0),
      stringsAsFactors = FALSE
    )
  }

  sum_df <- dplyr::bind_rows(
    summarize_db(kegg_df, "KEGG"),
    summarize_db(go_dfs[["BP"]], "GO_BP"),
    summarize_db(go_dfs[["CC"]], "GO_CC"),
    summarize_db(go_dfs[["MF"]], "GO_MF")
  )

  list(
    KEGG    = kegg_df,
    GO_BP   = go_dfs[["BP"]],
    GO_CC   = go_dfs[["CC"]],
    GO_MF   = go_dfs[["MF"]],
    summary = sum_df
  )
}

main <- function() {
  con <- init_script_log("05_de_and_enrichment")
  on.exit(close_script_log(con), add = TRUE)

  in_h5ad <- file.path(OUT_OBJECTS, "02_cap_uncap_unbatch.h5ad")
  if (!file.exists(in_h5ad)) {
    stop("Missing Cap+Uncap object: ", in_h5ad, ". Run 02_integration.py first.")
  }

  sce <- read_h5ad_rhdf5(in_h5ad, layers = c("counts"), obsm = character(0))
  rownames(sce) <- make.unique(rownames(sce))
  stopifnot("counts" %in% SummarizedExperiment::assayNames(sce))
  counts_mat <- SummarizedExperiment::assay(sce, "counts")
  if (!is.matrix(counts_mat) && !inherits(counts_mat, "dgCMatrix")) {
    counts_mat <- methods::as(counts_mat, "dgCMatrix")
  }
  samples <- as.character(SummarizedExperiment::colData(sce)$samples)
  # Replace spaces with underscores so lineage names remain valid in makeContrasts() and filenames.
  cell_type <- gsub(" ", "_", trimws(as.character(SummarizedExperiment::colData(sce)$cell_type)))
  valid <- !is.na(samples) & !is.na(cell_type) & cell_type != "Unknown"
  if (!all(valid)) {
    counts_mat <- counts_mat[, valid, drop = FALSE]
    samples <- samples[valid]
    cell_type <- cell_type[valid]
  }
  message(sprintf("Loaded %d genes x %d cells from %s.", nrow(counts_mat), ncol(counts_mat), basename(in_h5ad)))

  # Part A: Pseudobulk edgeR DEGs (per-lineage + pooled)
  set.seed(0)
  pb_ct <- make_pseudobulk_r(counts_mat, samples, cell_type, splits = 3L, min_cells = 10L)
  fit_ct <- fit_edger_ql(pb_ct$counts, paste(pb_ct$meta$samples, pb_ct$meta$group, sep = "."))

  cell_types <- c("EPI", "Polar_TE", "PrE", "TE")
  de_results <- list()
  for (ct in cell_types) {
    de_results[[ct]] <- write_contrast_tables(fit_ct, paste0("capsuled.", ct, "-uncapsuled.", ct), ct)
  }

  pb_all <- make_pseudobulk_r(counts_mat, samples, rep("ALL", length(samples)), splits = 3L, min_cells = 1000L)
  fit_all <- fit_edger_ql(pb_all$counts, pb_all$meta$samples)
  de_results[["ALL"]] <- write_contrast_tables(fit_all, "capsuled-uncapsuled", "ALL")

  # Part B: Ranked GSEA (KEGG, GO) across pooled and per-lineage contrasts
  kegg_t2g <- load_gmt_t2g(resolve_kegg_gmt_path(), "KEGG legacy", expected_sha256 = KEGG_GMT_SHA256)

  gsea_groups <- c("ALL", "TE", "EPI", "PrE", "Polar_TE")
  kegg_list <- list()
  go_gsea_list <- list()
  sum_list <- list()

  for (ct in gsea_groups) {
    res <- run_gsea_for_group(ct, de_results[[ct]]$de, kegg_t2g, fdr_cut = 0.05)
    if (nrow(res$KEGG) > 0L) kegg_list[[ct]] <- res$KEGG
    for (ont in c("GO_BP", "GO_CC", "GO_MF")) {
      if (nrow(res[[ont]]) > 0L) go_gsea_list[[paste0(ct, "_", ont)]] <- res[[ont]]
    }
    sum_list[[ct]] <- res$summary
  }

  empty_gsea <- function(with_ont = FALSE) {
    df <- data.frame(
      ID = character(), Description = character(), setSize = integer(),
      enrichmentScore = numeric(), NES = numeric(), pvalue = numeric(),
      p.adjust = numeric(), qvalue = numeric(), rank = integer(),
      leading_edge = character(), core_enrichment = character(),
      cell_type = character(), direction = character(), leading_edge_n = integer(),
      stringsAsFactors = FALSE
    )
    if (with_ont) df$ont <- character()
    df
  }

  utils::write.csv(if (length(kegg_list) > 0L) dplyr::bind_rows(kegg_list) else empty_gsea(),
                   file.path(OUT_TABLES, "05_gsea_kegg_all_groups.csv"), row.names = FALSE)
  utils::write.csv(if (length(go_gsea_list) > 0L) dplyr::bind_rows(go_gsea_list) else empty_gsea(with_ont = TRUE),
                   file.path(OUT_TABLES, "05_gsea_go_all_groups.csv"), row.names = FALSE)
  utils::write.csv(dplyr::bind_rows(sum_list),
                   file.path(OUT_TABLES, "05_gsea_summary.csv"), row.names = FALSE)

  message("05_de_and_enrichment completed successfully.")
}

main()
