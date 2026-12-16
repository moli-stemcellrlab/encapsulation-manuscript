# Lineage marker selection and dotplot tables shared by Extended Data Fig 5c (01_preimplantation)
# and 6b (02_postimplantation). Both sections run the same differential expression first:
#   Seurat::FindAllMarkers(only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# Name pattern matching lncRNA and unnamed clone-based transcripts to exclude from marker lists.
LNCRNA_NAME_PATTERN <- paste(
  "^[A-Z]{1,2}[0-9]{5,6}\\.[0-9]+$", "^LINC[0-9]+$", "-AS[0-9]+$", "-DT$", "^LNC",
  "-IT[0-9]+$", "-OT[0-9]+$", "^MIR[0-9]+[A-Z]?HG$", "^SNHG[0-9]+$",
  sep = "|"
)

# Usage: select_top_markers(markers, lineage_order, n = 6)
# Select top-n unique non-lncRNA significant markers per lineage, ordered by avg_log2FC.
select_top_markers <- function(markers, lineage_order, n = 6L) {
  top <- markers %>%
    dplyr::mutate(cluster = as.character(cluster)) %>%
    dplyr::filter(
      p_val_adj < 0.05, pct.1 > 0.25,
      !grepl("^ENSG", gene), !grepl(LNCRNA_NAME_PATTERN, gene)
    ) %>%
    dplyr::arrange(cluster, dplyr::desc(avg_log2FC), gene) %>%
    dplyr::group_by(cluster) %>%
    dplyr::slice_head(n = n) %>%
    dplyr::ungroup()
  genes <- character(0)
  for (lin in lineage_order) {
    genes <- c(genes, setdiff(top$gene[top$cluster == lin], genes))
  }
  genes
}

# Usage: build_marker_dot_table(expr, lineage, genes, lineage_order)
# Summarise per-lineage mean, min-max scaled mean, and percent expressed for each marker gene.
build_marker_dot_table <- function(expr, lineage, genes, lineage_order) {
  lineage <- as.character(lineage)
  rows <- lapply(seq_along(genes), function(i) {
    vals <- as.numeric(expr[genes[i], ])
    means <- vapply(lineage_order, function(ct) mean(vals[lineage == ct]), numeric(1))
    pcts <- vapply(lineage_order, function(ct) 100 * mean(vals[lineage == ct] > 0), numeric(1))
    rng <- max(means) - min(means)
    scaled <- if (rng > 0) (means - min(means)) / rng else rep(0, length(means))
    data.frame(
      cell_type = lineage_order,
      gene = genes[i],
      gene_order = i,
      mean_expr = unname(means),
      scaled_expr = pmin(pmax(unname(scaled), 0), 1),
      pct_expr = unname(pcts),
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(rows)
}
