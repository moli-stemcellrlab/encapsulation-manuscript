# Smoke check for the 02_postimplantation renv library: loads the key packages, runs a toy Seurat PCA, and reads plain and GEO-prefixed 10x file names.
pkgs <- c(
  "dplyr", "tidyr", "tibble", "data.table", "Matrix", "Seurat", "BiocParallel",
  "scDblFinder", "SoupX", "miloR", "SingleCellExperiment", "scater", "scran",
  "igraph", "batchelor", "uwot"
)
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0L) stop("Missing package(s) in 02_postimplantation: ", paste(missing, collapse = ", "))
set.seed(42)
counts <- Matrix::Matrix(matrix(stats::rpois(40L * 30L, lambda = 4), nrow = 40L, ncol = 30L), sparse = TRUE)
rownames(counts) <- paste0("Gene", seq_len(40L))
colnames(counts) <- paste0("Cell", seq_len(30L))
seu <- Seurat::CreateSeuratObject(counts = counts, min.cells = 1L, min.features = 1L)
seu <- Seurat::NormalizeData(seu, verbose = FALSE)
seu <- Seurat::FindVariableFeatures(seu, nfeatures = 20L, verbose = FALSE)
seu <- Seurat::ScaleData(seu, verbose = FALSE)
seu <- Seurat::RunPCA(seu, npcs = 5L, verbose = FALSE)
stopifnot("pca" %in% names(seu@reductions))
message("02_postimplantation Seurat PCA smoke check OK (16 namespaces + 30x40 PCA)")

test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(test_dir, "..", "02_postimplantation", "helpers.R"))
write_gz_lines <- function(lines, path) {
  con <- gzfile(path, "w")
  writeLines(lines, con)
  close(con)
}
write_10x <- function(d, prefix = "") {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  mtx <- tempfile(fileext = ".mtx")
  Matrix::writeMM(counts, mtx)
  write_gz_lines(readLines(mtx), file.path(d, paste0(prefix, "matrix.mtx.gz")))
  write_gz_lines(colnames(counts), file.path(d, paste0(prefix, "barcodes.tsv.gz")))
  write_gz_lines(paste(rownames(counts), rownames(counts), "Gene Expression", sep = "\t"),
                 file.path(d, paste0(prefix, "features.tsv.gz")))
}
plain_dir <- file.path(tempdir(), "plain")
geo_dir <- file.path(tempdir(), "geo")
write_10x(plain_dir)
write_10x(geo_dir, "GSM0000003_post_hatched_filtered_")
stopifnot(identical(read_10x_counts(plain_dir), read_10x_counts(geo_dir)))
write_10x(geo_dir, "GSM0000004_post_hatched_filtered_")
stopifnot(inherits(tryCatch(read_10x_counts(geo_dir), error = function(e) e), "error"))
message("02_postimplantation read_10x_counts reads plain and GEO-prefixed 10x names OK")
