#!/usr/bin/env Rscript
# Pooled Hatched + Uncapsuled hdWGCNA co-expression network, hub-gene TOM edges,
# and GO GSEA on module connectivity (kME). Figures are drawn by 07_comparative_figures.R.

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
  # harmony is used by hdWGCNA::ModuleEigengenes for sample-harmonized eigengenes.
  library(harmony)
  library(dplyr)
  library(WGCNA)
  library(BiocParallel)
})

# Load hdWGCNA namespace without attaching enrichR (whose .onAttach() pings maayanlab.cloud).
stopifnot(requireNamespace("hdWGCNA", quietly = TRUE))

# Keep fgsea/clusterProfiler single-threaded for deterministic RNG reproducibility.
BiocParallel::register(BiocParallel::SerialParam())

N_HUB_GENES             <- 25L
HDWGCNA_SOFT_POWER      <- 8L
HDWGCNA_THREADS         <- 4L
HDWGCNA_HUB_MODULE      <- "turquoise"
HDWGCNA_ACTOMYOSIN_HUBS <- c("TIAM1", "PATJ", "TRIO", "ASAP1", "PTK2", "DOCK1")

# Rank clustered (non-grey) genes by module connectivity (kME) and run GO GSEA per module.
run_module_gsea_go <- function(modules_tbl, mods, onts = c("MF", "CC", "BP")) {
  clustered <- modules_tbl[modules_tbl$module != "grey", , drop = FALSE]
  rows <- list()
  for (ont in onts) {
    for (md in mods) {
      ranks <- sort(stats::setNames(clustered[[paste0("kME_", md)]], clustered$gene_name), decreasing = TRUE)
      set.seed(0)
      res <- suppressMessages(suppressWarnings(clusterProfiler::gseGO(
        geneList      = ranks,
        OrgDb         = org.Hs.eg.db::org.Hs.eg.db,
        keyType       = "SYMBOL",
        ont           = ont,
        minGSSize     = 10,
        maxGSSize     = 500,
        pvalueCutoff  = 1,
        pAdjustMethod = "BH",
        eps           = 0,
        by            = "fgsea",
        seed          = TRUE,
        verbose       = FALSE
      )))
      df <- as.data.frame(res)
      if (nrow(df) > 0L) {
        df$module <- md
        df$ont <- ont
        rows[[length(rows) + 1L]] <- df
      }
    }
  }
  dplyr::bind_rows(rows)
}

# Top hub genes per module (highest kME among the module's genes) and the TOM weight of every
# pair among them.
module_hub_network <- function(seurat_obj, modules_tbl, mods, n_hubs = N_HUB_GENES) {
  hubs <- dplyr::bind_rows(lapply(mods, function(md) {
    cur <- modules_tbl[modules_tbl$module == md, c("gene_name", paste0("kME_", md))]
    names(cur)[2] <- "kME"
    cur <- cur[order(-cur$kME, cur$gene_name, method = "radix"), , drop = FALSE]
    cur <- utils::head(cur, n_hubs)
    data.frame(module = md, hub_rank = seq_len(nrow(cur)), gene = cur$gene_name, kME = cur$kME)
  }))
  tom <- hdWGCNA::GetTOM(seurat_obj)
  edges <- dplyr::bind_rows(lapply(mods, function(md) {
    g <- hubs$gene[hubs$module == md]
    sub <- tom[g, g, drop = FALSE]
    idx <- which(upper.tri(sub), arr.ind = TRUE)
    data.frame(module = md, from = g[idx[, 1]], to = g[idx[, 2]], tom = sub[idx])
  }))
  list(hubs = hubs, edges = edges)
}

resolve_soft_power <- function(power_tbl) {
  soft_power <- HDWGCNA_SOFT_POWER
  if (!(soft_power %in% power_tbl$Power)) {
    stop("Fixed soft_power=", soft_power, " is missing from 06_soft_power_table.csv")
  }
  r2_val <- power_tbl$SFT.R.sq[match(soft_power, power_tbl$Power)]
  if (is.na(r2_val) || r2_val < 0.8) {
    stop(sprintf("Fixed soft_power = %d failed scale-free fit check (SFT.R.sq=%.4f < 0.8)", soft_power, r2_val))
  }
  message(sprintf("Using fixed soft_power = %d (SFT.R.sq=%.4f)", soft_power, r2_val))
  soft_power
}

main <- function() {
  con <- init_script_log("06_hdwgcna")
  on.exit(close_script_log(con), add = TRUE)

  unbatch_h5ad <- file.path(OUT_OBJECTS, "02_cap_uncap_unbatch.h5ad")
  mnn_h5ad     <- file.path(OUT_OBJECTS, "02_cap_uncap_mnn.h5ad")
  if (!file.exists(unbatch_h5ad) || !file.exists(mnn_h5ad)) {
    stop("Missing Cap+Uncap objects (02_cap_uncap_unbatch.h5ad / 02_cap_uncap_mnn.h5ad). Run 02_integration.py first.")
  }

  set.seed(123)
  options(future.globals.maxSize = 4 * 1024^3)
  n_threads <- suppressWarnings(as.integer(Sys.getenv("HDWGCNA_THREADS", unset = as.character(HDWGCNA_THREADS))))
  if (is.na(n_threads) || n_threads < 1L) n_threads <- HDWGCNA_THREADS
  WGCNA::enableWGCNAThreads(nThreads = n_threads)
  message(sprintf("hdWGCNA threads: %d", n_threads))

  sce     <- read_h5ad_rhdf5(unbatch_h5ad, layers = "counts", obsm = character(0))
  sce_mnn <- read_h5ad_rhdf5(mnn_h5ad, layers = character(0), obsm = c("X_pca", "X_umap"))
  if (!identical(colnames(sce), colnames(sce_mnn))) {
    stop("Cells differ between 02_cap_uncap_unbatch.h5ad and 02_cap_uncap_mnn.h5ad")
  }
  rownames(sce) <- make.unique(rownames(sce))
  cx <- SummarizedExperiment::assay(sce, "counts")
  meta_df <- as.data.frame(SummarizedExperiment::colData(sce))
  meta_df$samples <- factor(as.character(meta_df$samples), levels = c("capsuled", "uncapsuled"))
  meta_df$cell_type <- as.character(meta_df$cell_type)

  seu <- Seurat::CreateSeuratObject(
    counts = cx, assay = "RNA",
    meta.data = meta_df,
    min.cells = 0, min.features = 0
  )
  Seurat::DefaultAssay(seu) <- "RNA"
  seu <- Seurat::NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)

  for (rd in list(list(name = "X_pca", slot = "pca", key = "PC_"),
                  list(name = "X_umap", slot = "umap", key = "UMAP_"))) {
    if (rd$name %in% SingleCellExperiment::reducedDimNames(sce_mnn)) {
      emb <- SingleCellExperiment::reducedDim(sce_mnn, rd$name)
      mode(emb) <- "numeric"
      if (is.null(rownames(emb))) rownames(emb) <- colnames(seu)
      colnames(emb) <- paste0(rd$key, seq_len(ncol(emb)))
      seu[[rd$slot]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = rd$key, assay = "RNA")
    }
  }

  # Select expressed genes per lineage so minority lineages retain representation in the network.
  seu <- hdWGCNA::SetupForWGCNA(
    seu, gene_select = "fraction", fraction = 0.05,
    group.by = "cell_type", wgcna_name = "wgcna"
  )
  message("Network genes: ", length(hdWGCNA::GetWGCNAGenes(seu)))

  seu <- hdWGCNA::MetacellsByGroups(
    seurat_obj = seu, group.by = c("cell_type", "samples"),
    reduction = "umap", k = 25, max_shared = 10, ident.group = "samples"
  )
  seu <- hdWGCNA::NormalizeMetacells(seu)
  seu <- hdWGCNA::SetDatExpr(
    seu, group_name = c("capsuled", "uncapsuled"),
    group.by = "samples", assay = "RNA", layer = "data"
  )

  seu <- hdWGCNA::TestSoftPowers(seu, networkType = "signed")
  power_tbl <- hdWGCNA::GetPowerTable(seu)
  utils::write.csv(power_tbl, file.path(OUT_TABLES, "06_soft_power_table.csv"), row.names = FALSE)
  soft_power <- resolve_soft_power(power_tbl)

  # hdWGCNA stores TOM path relative to getwd()/tom_outdir, so run inside OUT_OBJECTS.
  owd <- getwd()
  on.exit(setwd(owd), add = TRUE)
  setwd(OUT_OBJECTS)
  seu <- hdWGCNA::ConstructNetwork(
    seu, soft_power = soft_power, overwrite_tom = TRUE, tom_outdir = "06_hdwgcna_TOM"
  )
  setwd(owd)

  seu <- Seurat::ScaleData(seu, features = hdWGCNA::GetWGCNAGenes(seu), verbose = FALSE)
  # Small modules (e.g., pink with 50 genes) trigger an expected irlba svd.function warning when
  # Seurat requests 50 PCs across <=50 features; only PC1 (ME) is retained.
  seu <- hdWGCNA::ModuleEigengenes(seu, group.by.vars = "samples")
  seu <- hdWGCNA::ModuleConnectivity(seu, group_name = c("capsuled", "uncapsuled"), group.by = "samples")

  modules_tbl <- hdWGCNA::GetModules(seu)
  utils::write.csv(modules_tbl, file.path(OUT_TABLES, "06_hdwgcna_modules.csv"), row.names = FALSE)

  mods <- if (is.factor(modules_tbl$module)) levels(modules_tbl$module) else sort(unique(as.character(modules_tbl$module)), method = "radix")
  mods <- mods[mods != "grey"]

  rds_path <- file.path(OUT_OBJECTS, "06_hdwgcna_pooled.rds")
  saveRDS(seu, rds_path)

  hub_net <- module_hub_network(seu, modules_tbl, mods)
  if (!(HDWGCNA_HUB_MODULE %in% mods)) {
    stop("Expected hub module '", HDWGCNA_HUB_MODULE, "' missing from WGCNA modules: ", paste(mods, collapse = ", "))
  }
  top_hubs <- hub_net$hubs$gene[hub_net$hubs$module == HDWGCNA_HUB_MODULE]
  missing_hubs <- setdiff(HDWGCNA_ACTOMYOSIN_HUBS, top_hubs)
  if (length(missing_hubs) > 0L) {
    stop("Expected actomyosin hub(s) missing from top-", N_HUB_GENES, " hubs of '",
         HDWGCNA_HUB_MODULE, "': ", paste(missing_hubs, collapse = ", "))
  }
  utils::write.csv(hub_net$hubs, file.path(OUT_TABLES, "06_hdwgcna_hub_genes.csv"), row.names = FALSE)
  utils::write.csv(hub_net$edges, file.path(OUT_TABLES, "06_hdwgcna_hub_network.csv"), row.names = FALSE)

  gsea_go <- run_module_gsea_go(modules_tbl, mods)
  if (nrow(gsea_go) == 0L) stop("Module GO GSEA returned no rows across all modules.")
  utils::write.csv(gsea_go, file.path(OUT_TABLES, "06_module_gsea_go.csv"), row.names = FALSE)

  message("06_hdwgcna completed successfully.")
}

main()
