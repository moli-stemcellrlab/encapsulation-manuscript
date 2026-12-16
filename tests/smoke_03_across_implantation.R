# Smoke check for the 03_across_implantation renv library: loads the key packages and learns a toy Monocle3 graph.
pkgs <- c(
  "monocle3", "Seurat", "SingleCellExperiment", "SummarizedExperiment",
  "batchelor", "scran", "Matrix", "rhdf5", "dplyr", "igraph"
)
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0L) stop("Missing package(s) in 03_across_implantation: ", paste(missing, collapse = ", "))
set.seed(42)
counts <- Matrix::Matrix(matrix(stats::rpois(50L * 40L, lambda = 4), nrow = 50L, ncol = 40L), sparse = TRUE)
rownames(counts) <- paste0("Gene", seq_len(50L))
colnames(counts) <- paste0("Cell", seq_len(40L))
cell_meta <- data.frame(group = rep(c("A", "B"), each = 20L), row.names = colnames(counts))
gene_meta <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
cds <- monocle3::new_cell_data_set(counts, cell_metadata = cell_meta, gene_metadata = gene_meta)
cds <- monocle3::preprocess_cds(cds, num_dim = 5L, verbose = FALSE)
cds <- monocle3::reduce_dimension(cds, reduction_method = "UMAP", preprocess_method = "PCA", verbose = FALSE)
cds <- monocle3::cluster_cells(cds, verbose = FALSE)
cds <- monocle3::learn_graph(cds, use_partition = FALSE, verbose = FALSE)
stopifnot(inherits(SingleCellExperiment::reducedDim(cds, "UMAP"), "matrix"))
message("03_across_implantation Monocle3 smoke check OK (10 namespaces + 40x50 learn_graph)")
