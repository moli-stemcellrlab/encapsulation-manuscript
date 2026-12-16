#!/usr/bin/env Rscript
# Integrated Monocle3 pseudotime trajectory combining
# Preimplantation, Postimplantation, and Zhao et al. (2025) reference.
# Usage: Rscript 01_pseudotime_trajectory.R --variant <hatched|both>

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))
configure_across_variant(parse_across_variant_arg())

suppressPackageStartupMessages({
  library(monocle3)
  library(Seurat)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(batchelor)
  library(scran)
  library(Matrix)
  library(rhdf5)
  library(dplyr)
  library(igraph)
})

# Checksums for the Zenodo 10.5281/zenodo.12189592 (HumanEarlyEmbryoRefProjection) files
# supplying the 6-study Zhao et al. (2025) human embryo counts and lineage annotations.
ZHAO_REF_FILES_MD5 <- c(
  "model/ref.sce.ob.rds"      = "70e5766151479936b1fe67e6961f9e46",
  "model/model.preload.Rdata" = "d99c49e0b5c4edb781460ee1bafe1885"
)

# Study keys in model/ref.sce.ob.rds and their publication names; this order sets the
# batch order of the combined reference.
ZHAO_PJ_TO_PUBLICATION <- c(
  "Meistermann_2021" = "Meistermann et al",
  "SPH2016"          = "Petropoulos et al",
  "CS7"              = "Tyser et al",
  "D3post"           = "Xiang et al",
  "Yan2013"          = "Yan et al",
  "nBGuo"            = "Yanagida et al"
)

verify_zhao_ref_files <- function(tool_dir, expected_md5 = ZHAO_REF_FILES_MD5) {
  if (!dir.exists(tool_dir)) {
    stop(
      "Zhao reference projection tool directory not found: ", tool_dir,
      ". Run ./fetch_references.sh (or ./run_all.sh --fetch-refs), or unpack HumanEarlyEmbryoRefProjection.tar.gz from Zenodo 10.5281/zenodo.12189592 inside ZHAO_REF_DIR."
    )
  }
  rel_paths <- names(expected_md5)
  full_paths <- file.path(tool_dir, rel_paths)
  missing <- rel_paths[!file.exists(full_paths)]
  if (length(missing) > 0L) {
    stop(
      "Missing Zhao 2025 reference file(s) in ", tool_dir, ": ",
      paste(missing, collapse = ", "),
      ". Run ./fetch_references.sh (or ./run_all.sh --fetch-refs), or unpack HumanEarlyEmbryoRefProjection.tar.gz from Zenodo 10.5281/zenodo.12189592."
    )
  }
  actual <- tolower(unname(tools::md5sum(full_paths)))
  expected <- tolower(unname(expected_md5))
  bad <- is.na(actual) | (actual != expected)
  if (any(bad)) {
    diffs <- sprintf("%s (expected %s, got %s)", rel_paths[bad], expected[bad], actual[bad])
    stop(
      "MD5 checksum mismatch in Zhao 2025 reference file(s) (", tool_dir, "): ",
      paste(diffs, collapse = "; "),
      ". Run ./fetch_references.sh --force, or re-unpack HumanEarlyEmbryoRefProjection.tar.gz from Zenodo 10.5281/zenodo.12189592."
    )
  }
  message(sprintf("Zhao 2025 reference checksums OK (%d files).", length(rel_paths)))
}

load_zhao_ref_batches <- function(ref_root) {
  tool_dir <- file.path(ref_root, "HumanEarlyEmbryoRefProjection", "HuEm_stable_reference_projection_tool")
  verify_zhao_ref_files(tool_dir)

  ref_sce_list <- readRDS(file.path(tool_dir, "model", "ref.sce.ob.rds"))
  preload_env <- new.env(parent = emptyenv())
  load(file.path(tool_dir, "model", "model.preload.Rdata"), envir = preload_env)
  ref_meta <- preload_env$ref.meta

  if (!setequal(names(ref_sce_list), names(ZHAO_PJ_TO_PUBLICATION))) {
    stop("Unexpected study names in model/ref.sce.ob.rds: ", paste(names(ref_sce_list), collapse = ", "))
  }
  if (!is.data.frame(ref_meta) || !all(c("cell", "rename_EML") %in% colnames(ref_meta))) {
    stop("Expected ref.meta with columns 'cell' and 'rename_EML' in model/model.preload.Rdata.")
  }

  eml_lookup <- stats::setNames(as.character(ref_meta$rename_EML), as.character(ref_meta$cell))

  batches <- lapply(names(ZHAO_PJ_TO_PUBLICATION), function(pj) {
    sce <- ref_sce_list[[pj]]
    raw_cells <- colnames(sce)
    eml <- unname(eml_lookup[raw_cells])
    if (anyNA(eml)) {
      stop(sprintf("[%s] Missing rename_EML labels for %d reference cells in ref.meta.", pj, sum(is.na(eml))))
    }
    keep <- !eml %in% c("Unknown", "Ambiguous")
    mat <- methods::as(SingleCellExperiment::counts(sce)[, keep, drop = FALSE], "dgCMatrix")
    clean_cells <- sub("^ref_", "", raw_cells[keep])
    colnames(mat) <- clean_cells
    pub <- unname(ZHAO_PJ_TO_PUBLICATION[[pj]])
    SingleCellExperiment::SingleCellExperiment(
      assays = list(counts = mat),
      colData = S4Vectors::DataFrame(
        batch = rep(pub, ncol(mat)),
        cell_type = harmonize_cell_type(eml[keep]),
        row.names = clean_cells
      )
    )
  })
  names(batches) <- unname(ZHAO_PJ_TO_PUBLICATION)
  batches
}

# Map each dataset's lineage names onto one shared label set.
harmonize_cell_type <- function(x) {
  vals <- trimws(as.character(x))
  dplyr::recode(
    vals,
    "Epiblast"  = "EPI",
    "Hypoblast" = "PrE",
    "Polar_TE"  = "Polar TE",
    .default    = vals
  )
}

# Read raw integer counts and cell_type from an AnnData .h5ad file via rhdf5.
read_pre_h5ad_counts_sce <- function(h5ad_path, sample_label) {
  on.exit(rhdf5::h5closeAll(), add = TRUE)
  info <- rhdf5::h5ls(h5ad_path, recursive = TRUE)

  decode_vec <- function(grp_name, col_name) {
    full_path <- paste0(grp_name, "/", col_name)
    row_match <- info[info$group == paste0("/", grp_name) & info$name == col_name, , drop = FALSE]
    if (nrow(row_match) > 0L && identical(as.character(row_match$otype[1]), "H5I_GROUP")) {
      sub_names <- info$name[info$group == paste0("/", full_path)]
      if (all(c("categories", "codes") %in% sub_names)) {
        cats <- as.character(rhdf5::h5read(h5ad_path, paste0(full_path, "/categories")))
        codes <- as.integer(rhdf5::h5read(h5ad_path, paste0(full_path, "/codes")))
        out <- rep(NA_character_, length(codes))
        valid <- !is.na(codes) & codes >= 0L
        out[valid] <- cats[codes[valid] + 1L]
        return(out)
      }
    }
    as.vector(rhdf5::h5read(h5ad_path, full_path))
  }

  read_index <- function(grp) {
    attrs <- tryCatch(rhdf5::h5readAttributes(h5ad_path, grp), error = function(e) list())
    idx_key <- if (!is.null(attrs[["_index"]])) as.character(attrs[["_index"]])[1] else "_index"
    as.character(decode_vec(grp, idx_key))
  }

  obs_names <- read_index("obs")
  var_names <- read_index("var")
  n_cells <- length(obs_names)
  n_genes <- length(var_names)

  # Read raw counts from layers/counts (X stores log-normalized values).
  h5_key <- "layers/counts"
  attrs <- tryCatch(rhdf5::h5readAttributes(h5ad_path, h5_key), error = function(e) list())
  enc <- if (!is.null(attrs[["encoding-type"]])) as.character(attrs[["encoding-type"]])[1] else ""
  if (!enc %in% c("csr_matrix", "csc_matrix")) {
    stop("Expected sparse layers/counts in ", h5ad_path, ", got encoding: ", enc)
  }
  x <- as.numeric(rhdf5::h5read(h5ad_path, paste0(h5_key, "/data")))
  idx <- as.integer(rhdf5::h5read(h5ad_path, paste0(h5_key, "/indices")))
  ptr <- as.integer(rhdf5::h5read(h5ad_path, paste0(h5_key, "/indptr")))
  # AnnData stores cells x genes, so CSR reads directly as a genes x cells CSC matrix.
  mat <- if (identical(enc, "csr_matrix")) {
    Matrix::sparseMatrix(i = idx + 1L, p = ptr, x = x, dims = c(n_genes, n_cells))
  } else {
    Matrix::t(Matrix::sparseMatrix(i = idx + 1L, p = ptr, x = x, dims = c(n_cells, n_genes)))
  }
  mat <- methods::as(mat, "dgCMatrix")
  dimnames(mat) <- list(var_names, obs_names)

  if (length(mat@x) == 0L || any(mat@x < 0) || any(abs(mat@x - round(mat@x)) > 1e-6)) {
    stop(sprintf("[%s] layers/counts in %s does not contain raw non-negative integer counts!", sample_label, basename(h5ad_path)))
  }

  ct_std <- harmonize_cell_type(decode_vec("obs", "cell_type"))

  prefixed_names <- paste(gsub(" ", "_", sample_label), obs_names, sep = "_")
  colnames(mat) <- prefixed_names
  coldata <- S4Vectors::DataFrame(
    batch = rep(sample_label, n_cells),
    cell_type = ct_std,
    row.names = prefixed_names
  )
  SingleCellExperiment::SingleCellExperiment(assays = list(counts = mat), colData = coldata)
}

# Principal-graph vertex closest to the most cells of the root stage.
root_principal_node <- function(cds_obj, root_type = "Zygote") {
  cell_ids <- which(SummarizedExperiment::colData(cds_obj)[, "cell_type"] == root_type)
  if (length(cell_ids) == 0L) stop("Root stage not found in cell_type: ", root_type)
  closest_vertex <- cds_obj@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds_obj), , drop = FALSE])
  vertex_counts <- table(closest_vertex[cell_ids, ])
  if (length(vertex_counts) > 1L) {
    message(sprintf(
      "%s cells map to %d principal vertices (%s); rooting at the most frequent.",
      root_type, length(vertex_counts), paste(names(vertex_counts), vertex_counts, sep = ":", collapse = ", ")
    ))
  }
  top_vertex <- as.numeric(names(which.max(vertex_counts)))
  igraph::V(monocle3::principal_graph(cds_obj)[["UMAP"]])$name[top_vertex]
}

# Load a postimplantation Seurat object as an SCE, optionally relabelling manual EVT cells.
load_post_sce <- function(rds_path, expected_orig_ident, sample_label, evt_barcodes = character(0)) {
  if (!file.exists(rds_path)) {
    stop(
      "Missing Postimplantation reference-mapped object for ", sample_label, ": ", rds_path,
      ". Run 02_postimplantation into ", OUT_ROOT, " first."
    )
  }
  seu_post <- readRDS(rds_path)
  if (!any(seu_post$orig.ident == expected_orig_ident)) {
    stop("Expected orig.ident='", expected_orig_ident, "' not found in ", rds_path)
  }
  seu_post <- subset(seu_post, subset = orig.ident == expected_orig_ident & !is.na(pred_EML_confident))
  post_counts <- methods::as(SeuratObject::GetAssayData(seu_post, assay = "SoupX", layer = "counts"), "dgCMatrix")
  # SoupX counts are non-integer (roundToInt = FALSE), so check for positive count-scale values.
  if (length(post_counts@x) == 0L || any(post_counts@x < 0) || max(post_counts@x) <= 50) {
    stop(sample_label, " SoupX counts look empty, negative, or log-normalized!")
  }

  missing_evt <- setdiff(evt_barcodes, colnames(seu_post))
  if (length(missing_evt) > 0L) {
    stop(length(missing_evt), " EVT barcodes are not among the confident ", sample_label, " cells.")
  }

  post_names <- paste(gsub(" ", "_", sample_label), colnames(post_counts), sep = "_")
  post_ct <- harmonize_cell_type(seu_post$pred_EML_confident)
  post_ct[colnames(seu_post) %in% evt_barcodes] <- "EVT"
  colnames(post_counts) <- post_names
  SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = post_counts),
    colData = S4Vectors::DataFrame(
      batch = rep(sample_label, ncol(post_counts)),
      cell_type = post_ct,
      row.names = post_names
    )
  )
}

main <- function() {
  con <- init_script_log("01_pseudotime_trajectory")
  on.exit(close_script_log(con), add = TRUE)

  variant <- ACROSS_VARIANT

  # 1. Preimplantation samples (raw integer counts)
  sce_pre <- list(
    "Preimplantation Hatched" = read_pre_h5ad_counts_sce(
      file.path(PRE_OBJECTS, "01_adata_cap_annotated.h5ad"),
      "Preimplantation Hatched"
    )
  )
  if (variant == "both") {
    sce_pre[["Preimplantation Uncapsuled"]] <- read_pre_h5ad_counts_sce(
      file.path(PRE_OBJECTS, "01_adata_uncap_annotated.h5ad"),
      "Preimplantation Uncapsuled"
    )
  }

  # 2. Postimplantation samples (SoupX-adjusted counts, confident calls + manual EVT)
  manual_csv <- file.path(POST_TABLES, "04_per_cell_manual_annotation.csv")
  if (!file.exists(manual_csv)) {
    stop("Missing Postimplantation manual annotation table (04_manual_annotation.R): ", manual_csv, ". Run 02_postimplantation into ", OUT_ROOT, " first.")
  }
  manual_df <- utils::read.csv(manual_csv, stringsAsFactors = FALSE)
  hatched_evt <- manual_df$barcode[manual_df$lineage_with_evt %in% "EVT"]

  post_batches <- list(
    "Postimplantation Hatched" = load_post_sce(
      file.path(POST_OBJECTS, "03_reference_mapping.rds"),
      expected_orig_ident = "Treatment",
      sample_label = "Postimplantation Hatched",
      evt_barcodes = hatched_evt
    )
  )
  if (variant == "both") {
    post_batches[["Postimplantation Uncapsuled"]] <- load_post_sce(
      file.path(POST_UNCAP_OBJECTS, "03_reference_mapping.rds"),
      expected_orig_ident = "Control",
      sample_label = "Postimplantation Uncapsuled"
    )
  }

  # 3. Reference dataset (Zhao et al. 2025, from Zenodo 10.5281/zenodo.12189592)
  ref_batches <- load_zhao_ref_batches(ZHAO_REF_DIR)

  # Combine batches on shared genes without correction, then normalize across batches for HVG selection.
  sce_list <- c(ref_batches, post_batches, sce_pre)
  sce_list_aligned <- batchelor::intersectRows(sce_list)
  sce_combined <- batchelor::correctExperiments(
    sce_list_aligned,
    assay.type = "counts",
    PARAM = batchelor::NoCorrectParam()
  )
  sce_combined <- batchelor::multiBatchNorm(sce_combined, batch = sce_combined$batch)

  # Monocle3 on raw counts: PCA on 2,000 HVGs, MNN alignment by batch, UMAP, principal graph rooted at the zygote.
  expr_mat <- SingleCellExperiment::counts(sce_combined)
  cell_meta <- SummarizedExperiment::colData(sce_combined)
  gene_meta <- SummarizedExperiment::rowData(sce_combined)
  gene_meta$gene_short_name <- rownames(sce_combined)

  cds <- monocle3::new_cell_data_set(expr_mat, cell_metadata = cell_meta, gene_metadata = gene_meta)
  genevar_ref <- scran::modelGeneVar(sce_combined, block = sce_combined$batch)
  hvgs_ref <- scran::getTopHVGs(genevar_ref, n = 2000)

  set.seed(42)
  cds <- monocle3::preprocess_cds(cds, use_genes = hvgs_ref, num_dim = 20)
  cds <- monocle3::align_cds(cds, num_dim = 15, alignment_group = "batch")
  cds <- monocle3::reduce_dimension(cds, reduction_method = "UMAP")
  cds <- monocle3::cluster_cells(cds, resolution = 2e-4, random_seed = 42)
  cds <- monocle3::learn_graph(cds, use_partition = FALSE)
  cds <- monocle3::order_cells(cds, root_pr_nodes = root_principal_node(cds))

  # Save trajectory object and per-batch cell-type counts.
  obj_dir <- file.path(OUT_OBJECTS, "01_trajectory_object_w_ref")
  monocle3::save_monocle_objects(
    cds = cds,
    directory_path = obj_dir,
    comment = sprintf("Across-implantation pseudotime trajectory (%s)", variant)
  )

  cnt_tbl <- as.data.frame(SummarizedExperiment::colData(cds)) %>%
    dplyr::count(batch = as.character(batch), cell_type = as.character(cell_type), name = "n_cells") %>%
    dplyr::arrange(batch, dplyr::desc(n_cells), cell_type)
  write.csv(cnt_tbl, file.path(OUT_TABLES, "01_trajectory_cell_counts.csv"), row.names = FALSE)

  message("01_pseudotime_trajectory completed successfully.")
}

main()
