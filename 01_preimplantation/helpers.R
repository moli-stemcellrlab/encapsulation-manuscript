# Shared helpers for the 01_preimplantation R scripts (03-07)

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)))
  }
  normalizePath(getwd(), mustWork = FALSE)
}

SCRIPT_DIR <- get_script_dir()
REPO_ROOT  <- normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE)

out_root_env <- Sys.getenv("OUT_ROOT", unset = "")
OUT_ROOT     <- if (nzchar(out_root_env)) out_root_env else file.path(REPO_ROOT, "output")
log_dir_env  <- Sys.getenv("LOG_DIR", unset = "")
LOG_DIR      <- if (nzchar(log_dir_env)) log_dir_env else file.path(REPO_ROOT, "logs")
ref_dir_env  <- Sys.getenv("REF_DIR", unset = "")
REF_DIR      <- if (nzchar(ref_dir_env)) ref_dir_env else file.path(REPO_ROOT, "references")
zhao_env     <- Sys.getenv("ZHAO_REF_DIR", unset = "")
ZHAO_REF_DIR <- if (nzchar(zhao_env)) zhao_env else file.path(REF_DIR, "zhao_2025")

OUT_OBJECTS <- file.path(OUT_ROOT, "01_preimplantation", "objects")
OUT_TABLES  <- file.path(OUT_ROOT, "01_preimplantation", "tables")
OUT_FIGS    <- file.path(OUT_ROOT, "01_preimplantation", "figs")

init_script_log <- function(script_name) {
  for (d in c(OUT_OBJECTS, OUT_TABLES, OUT_FIGS, LOG_DIR)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  log_path <- file.path(LOG_DIR, paste0("01_preimplantation_", script_name, ".log"))
  con <- file(log_path, open = "wt")
  sink(con, type = "output")
  sink(con, type = "message")
  message(sprintf("[%s] Started: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), script_name))
  con
}

close_script_log <- function(con) {
  try({
    cat("\n== Session info ==\n")
    print(utils::sessionInfo())
  }, silent = TRUE)
  try(sink(type = "message"), silent = TRUE)
  try(sink(type = "output"), silent = TRUE)
  try(close(con), silent = TRUE)
}

# Read an AnnData .h5ad file via rhdf5 into a SingleCellExperiment (genes x cells).
read_h5ad_rhdf5 <- function(path, layers = NULL, obsm = NULL) {
  on.exit(rhdf5::h5closeAll(), add = TRUE)
  info <- rhdf5::h5ls(path, recursive = TRUE)
  top_groups <- info$name[info$group == "/"]

  decode_vec <- function(grp_name, col_name) {
    full_path <- paste0(grp_name, "/", col_name)
    row_match <- info[info$group == paste0("/", grp_name) & info$name == col_name, , drop = FALSE]
    if (nrow(row_match) > 0L && identical(as.character(row_match$otype[1]), "H5I_GROUP")) {
      sub_names <- info$name[info$group == paste0("/", full_path)]
      # AnnData categorical encoding uses 0-based codes; -1 denotes NA.
      if (all(c("categories", "codes") %in% sub_names)) {
        cats <- as.character(rhdf5::h5read(path, paste0(full_path, "/categories")))
        codes <- as.integer(rhdf5::h5read(path, paste0(full_path, "/codes")))
        out <- rep(NA_character_, length(codes))
        valid <- !is.na(codes) & codes >= 0L
        out[valid] <- cats[codes[valid] + 1L]
        return(out)
      }
      # AnnData nullable array encoding stores values alongside a boolean NA mask.
      if ("values" %in% sub_names) {
        vals <- as.vector(rhdf5::h5read(path, paste0(full_path, "/values")))
        if ("mask" %in% sub_names) {
          msk <- as.logical(rhdf5::h5read(path, paste0(full_path, "/mask")))
          vals[msk] <- NA
        }
        return(vals)
      }
    }
    as.vector(rhdf5::h5read(path, full_path))
  }

  get_index_key <- function(grp_name) {
    attrs <- tryCatch(rhdf5::h5readAttributes(path, grp_name), error = function(e) list())
    if (!is.null(attrs[["_index"]])) as.character(attrs[["_index"]])[1] else "_index"
  }

  obs_idx_key <- get_index_key("obs")
  var_idx_key <- get_index_key("var")
  obs_names <- as.character(decode_vec("obs", obs_idx_key))
  var_names <- as.character(decode_vec("var", var_idx_key))
  n_cells <- length(obs_names)
  n_genes <- length(var_names)

  obs_cols <- info$name[info$group == "/obs"]
  obs_cols <- obs_cols[!(obs_cols %in% c(obs_idx_key, "__categories"))]
  obs_list <- stats::setNames(vector("list", length(obs_cols)), obs_cols)
  for (col in obs_cols) {
    v <- tryCatch(decode_vec("obs", col), error = function(e) NULL)
    if (!is.null(v) && length(v) == n_cells) obs_list[[col]] <- v else obs_list[[col]] <- NULL
  }
  obs_list <- obs_list[!vapply(obs_list, is.null, logical(1))]
  obs_df <- if (length(obs_list) > 0L) {
    df <- as.data.frame(obs_list, stringsAsFactors = FALSE, check.names = FALSE)
    rownames(df) <- obs_names
    df
  } else {
    data.frame(row.names = obs_names)
  }

  read_h5_matrix <- function(h5_key) {
    attrs <- tryCatch(rhdf5::h5readAttributes(path, h5_key), error = function(e) list())
    enc <- if (!is.null(attrs[["encoding-type"]])) as.character(attrs[["encoding-type"]])[1] else ""
    if (identical(enc, "csr_matrix") || identical(enc, "csc_matrix")) {
      x <- as.numeric(rhdf5::h5read(path, paste0(h5_key, "/data")))
      idx <- as.integer(rhdf5::h5read(path, paste0(h5_key, "/indices")))
      ptr <- as.integer(rhdf5::h5read(path, paste0(h5_key, "/indptr")))
      if (length(x) == 0L) {
        m <- methods::as(Matrix::Matrix(0, nrow = n_genes, ncol = n_cells, sparse = TRUE), "dgCMatrix")
      } else if (identical(enc, "csr_matrix")) {
        # AnnData CSR (cells x genes) maps directly to R dgCMatrix (genes x cells).
        m <- Matrix::sparseMatrix(i = idx + 1L, p = ptr, x = x, dims = c(n_genes, n_cells))
      } else {
        m <- Matrix::t(Matrix::sparseMatrix(i = idx + 1L, p = ptr, x = x, dims = c(n_cells, n_genes)))
      }
      dimnames(m) <- list(var_names, obs_names)
      return(m)
    }
    m <- as.matrix(rhdf5::h5read(path, h5_key))
    if (nrow(m) == n_cells && ncol(m) == n_genes && n_cells != n_genes) m <- t(m)
    storage.mode(m) <- "double"
    dimnames(m) <- list(var_names, obs_names)
    m
  }

  avail_layers <- if ("layers" %in% top_groups) info$name[info$group == "/layers"] else character(0)
  target_layers <- if (is.null(layers)) avail_layers else intersect(layers, avail_layers)
  assay_list <- list()
  if ((is.null(layers) || "X" %in% layers) && ("X" %in% top_groups)) {
    assay_list[["X"]] <- read_h5_matrix("X")
  }
  for (ly in target_layers) {
    assay_list[[ly]] <- read_h5_matrix(paste0("layers/", ly))
  }

  avail_obsm <- if ("obsm" %in% top_groups) info$name[info$group == "/obsm"] else character(0)
  target_obsm <- if (is.null(obsm)) avail_obsm else intersect(obsm, avail_obsm)
  red_list <- list()
  for (nm in target_obsm) {
    raw_emb <- rhdf5::h5read(path, paste0("obsm/", nm))
    if (is.matrix(raw_emb)) {
      # rhdf5 reads row-major HDF5 embeddings transposed relative to cells x dims.
      emb <- t(raw_emb)
      if (nrow(emb) != n_cells && ncol(emb) == n_cells) emb <- t(emb)
      if (nrow(emb) == n_cells) {
        mode(emb) <- "numeric"
        rownames(emb) <- obs_names
        red_list[[nm]] <- emb
      }
    }
  }

  SingleCellExperiment::SingleCellExperiment(
    assays = assay_list,
    colData = obs_df,
    reducedDims = red_list
  )
}
