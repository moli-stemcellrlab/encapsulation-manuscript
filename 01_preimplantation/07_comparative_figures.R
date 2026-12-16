#!/usr/bin/env Rscript
# Comparative & hdWGCNA Publication Figures for 01_preimplantation (Fig 5a-g, Extended Data Fig 8a-b).
# Emits 9 panel stems (.png, .pdf, editable US Letter .pptx) via style/palette_and_theme.R:
#   - fig5a_gsea_curated_compact
#   - fig5b_deg_volcano
#   - fig5c_hdwgcna_lineage_umap
#   - fig5d_hdwgcna_turquoise_me_umap
#   - fig5e_actb_lineage_violin
#   - fig5f_hdwgcna_turquoise_hubs
#   - fig5g_hdwgcna_turquoise_hub_lfc
#   - ed8a_hdwgcna_turquoise_go_gsea
#   - ed8b_hdwgcna_modules
#
# Usage: Rscript --vanilla 07_comparative_figures.R

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))
source(file.path(SCRIPT_DIR, "..", "style", "palette_and_theme.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggrepel)
  library(patchwork)
})

# ============================================================================
# 1. Figure 5: Hatched vs Uncapsuled DEGs, Curated Enrichment & ACTB
# ============================================================================

build_volcano_panel <- function(edger_all_csv) {
  # Genes highlighted in red when significant.
  focal_genes <- c(
    "MSMO1", "KRT18", "ACTB", "MYH9", "MYOF", "S100A6", "AMOTL2", "SMAD5", "AMOT", "CCNA1", "ITGA2", "ACTG2", "COL1A2",
    "ITGA6", "SMAD1", "ACTN1", "TJP1", "ROCK1"
  )
  df <- utils::read.csv(edger_all_csv, stringsAsFactors = FALSE) %>%
    dplyr::mutate(
      gene = as.character(gene),
      logfoldchanges = as.numeric(logfoldchanges),
      pvals_adj = as.numeric(pvals_adj),
      neg_log10_fdr = -log10(pmax(pvals_adj, 1e-300)),
      x_plot = pmin(pmax(logfoldchanges, -3.0), 3.0)
    ) %>%
    dplyr::filter(!is.na(logfoldchanges), !is.na(pvals_adj))

  lfc_cut <- 0.25
  q_cut <- 0.05
  is_sig_box <- abs(df$logfoldchanges) > lfc_cut & df$pvals_adj < q_cut
  df_nonsig <- df[!is_sig_box, , drop = FALSE]
  df_sig    <- df[is_sig_box, , drop = FALSE]
  df_focal  <- df[is_sig_box & df$gene %in% focal_genes, , drop = FALSE]

  clone_id_pat <- "^[A-Z]{1,2}[0-9]{5,6}\\.[0-9]+$"
  pick_top_labels <- function(sub_df, n = 10L) {
    sub_df %>%
      dplyr::filter(!grepl("^MT-", gene), !grepl(clone_id_pat, gene)) %>%
      dplyr::mutate(abs_lfc = abs(logfoldchanges)) %>%
      dplyr::arrange(dplyr::desc(abs_lfc), pvals_adj) %>%
      utils::head(n)
  }

  top_per_side <- dplyr::bind_rows(
    pick_top_labels(dplyr::filter(df_sig, logfoldchanges > 0), 10L),
    pick_top_labels(dplyr::filter(df_sig, logfoldchanges < 0), 10L)
  )
  df_black <- dplyr::filter(top_per_side, !(gene %in% focal_genes))
  df_lab <- dplyr::bind_rows(
    dplyr::mutate(df_black, is_focal = FALSE),
    dplyr::mutate(df_focal, is_focal = TRUE)
  )
  y_max <- max(df$neg_log10_fdr, 5, na.rm = TRUE)

  ggplot2::ggplot() +
    ggrastr::rasterise(
      ggplot2::geom_point(data = df_nonsig, ggplot2::aes(x = x_plot, y = neg_log10_fdr), color = "#DCDCDC", size = 0.42, alpha = 0.70, shape = 16),
      dpi = RASTER_DPI
    ) +
    ggrastr::rasterise(
      ggplot2::geom_point(data = df_sig, ggplot2::aes(x = x_plot, y = neg_log10_fdr), color = "#B5B5B5", size = 0.50, alpha = 0.85, shape = 16),
      dpi = RASTER_DPI
    ) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "#777777", linewidth = 0.30) +
    ggplot2::geom_hline(yintercept = -log10(q_cut), linetype = "dashed", color = "#777777", linewidth = 0.30) +
    ggplot2::geom_point(data = df_black, ggplot2::aes(x = x_plot, y = neg_log10_fdr), color = "black", size = 0.90, shape = 16) +
    ggplot2::geom_point(data = df_focal, ggplot2::aes(x = x_plot, y = neg_log10_fdr), fill = "#E41A1C", color = "black", size = 1.25, stroke = 0.25, shape = 21) +
    ggrepel::geom_text_repel(
      data = df_lab,
      ggplot2::aes(
        x = x_plot, y = neg_log10_fdr, label = gene,
        color = ifelse(is_focal, "#D91616", "black")
      ),
      # Shift far-right non-focal labels rightward to reduce overlap with focal genes.
      nudge_x = ifelse(!df_lab$is_focal & df_lab$x_plot > 1.2, 0.25, 0),
      size = PT_REPEL / ggplot2::.pt,
      family = FIG_FONT,
      box.padding = 0.18,
      point.padding = 0.22,
      force = 2.5,
      min.segment.length = 0.08,
      segment.color = "#555555",
      segment.size = 0.22,
      max.overlaps = Inf,
      max.iter = 20000,
      seed = 42,
      max.time = 3600
    ) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_x_continuous(limits = c(-3.08, 3.08), breaks = -3:3) +
    ggplot2::scale_y_continuous(limits = c(0, y_max * 1.12), expand = ggplot2::expansion(mult = c(0.02, 0.02))) +
    ggplot2::labs(
      title = "Hatched vs Uncapsuled",
      x = "log\u2082FC",
      y = "\u2212log\u2081\u2080(FDR)"
    ) +
    ggplot2::theme_bw(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = PT_TITLE, margin = ggplot2::margin(b = 2)),
      panel.grid.major = ggplot2::element_line(linetype = "dashed", color = "#DCDCDC", linewidth = 0.25),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.45),
      axis.ticks = ggplot2::element_line(linewidth = 0.30),
      axis.ticks.length = grid::unit(1.8, "pt"),
      axis.title = ggplot2::element_text(size = PT_AXIS_TITLE, color = "black"),
      axis.text = ggplot2::element_text(size = PT_AXIS_TEXT, color = "black"),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin = ggplot2::margin(2, 3, 2, 2, unit = "pt")
    )
}

# Curated KEGG legacy and GO gene sets displayed in Fig 5a (with full-collection BH-adjusted FDRs).
CURATED_GENE_SETS <- as.data.frame(matrix(c(
  "KEGG",  "KEGG_TIGHT_JUNCTION",                     "Tight junction",
  "KEGG",  "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON",   "Regulation of actin cytoskeleton",
  "GO:BP", "GO:0007015", "Actin filament organization",
  "GO:BP", "GO:0010810", "Regulation of cell-substrate adhesion",
  "GO:BP", "GO:0048638", "Regulation of developmental growth",
  "GO:CC", "GO:0045177", "Apical part of cell",
  "GO:CC", "GO:0005925", "Focal adhesion",
  "GO:CC", "GO:0031252", "Cell leading edge",
  "GO:CC", "GO:0030055", "Cell-substrate junction",
  "GO:CC", "GO:0070160", "Tight junction",
  "GO:CC", "GO:0043296", "Apical junction complex",
  "GO:CC", "GO:0005912", "Adherens junction",
  "GO:CC", "GO:0098858", "Actin-based cell projection",
  "GO:CC", "GO:0045121", "Membrane raft",
  "GO:MF", "GO:0045296", "Cadherin binding",
  "GO:MF", "GO:0003779", "Actin binding"
), ncol = 3, byrow = TRUE, dimnames = list(NULL, c("Database", "ID", "Label"))), stringsAsFactors = FALSE)

GENE_SET_DB_PALETTE <- c("KEGG" = "#AA3377", "GO:BP" = "#EE6677", "GO:CC" = "#228833", "GO:MF" = "#0072B2")
GENE_SET_DB_STRIPS  <- c("KEGG" = "KEGG", "GO:BP" = "GO: BP", "GO:CC" = "GO: CC", "GO:MF" = "GO: MF")

# Join curated gene sets with the KEGG and GO GSEA statistics from 05_de_and_enrichment.R for one group.
curated_gsea_table <- function(kegg_csv, go_csv, group = "ALL") {
  kegg <- utils::read.csv(kegg_csv, stringsAsFactors = FALSE)
  kegg <- kegg[kegg$cell_type == group, , drop = FALSE]
  kegg$Database <- rep("KEGG", nrow(kegg))
  go <- utils::read.csv(go_csv, stringsAsFactors = FALSE)
  go <- go[go$cell_type == group, , drop = FALSE]
  go$Database <- if (nrow(go) > 0L) paste0("GO:", go$ont) else character(0)
  cols <- c("Database", "ID", "setSize", "NES", "pvalue", "p.adjust", "leading_edge_n")
  res <- merge(CURATED_GENE_SETS, rbind(kegg[, cols], go[, cols]), by = c("Database", "ID"), all.x = TRUE, sort = FALSE)
  res$Database <- factor(res$Database, levels = names(GENE_SET_DB_PALETTE))
  res[order(res$Database, -res$NES), , drop = FALSE]
}

# Approximate printed width (mm) of 6 pt Calibri text, from per-character width classes.
approx_text_mm <- function(txt) {
  chars <- strsplit(txt, "", fixed = TRUE)[[1]]
  sum(dplyr::case_when(
    chars %in% strsplit("ilIjtfr-,.:/ ", "")[[1]] ~ 0.65,
    chars %in% strsplit("mwMWGOQDHNRUK", "")[[1]] ~ 1.52,
    chars %in% strsplit("ABCEFPSVXYZbdghknopqu", "")[[1]] ~ 1.18,
    TRUE ~ 0.98
  ))
}

# Break a label wider than avail_mm into the two most evenly filled lines.
wrap_label_two_lines <- function(label, avail_mm) {
  words <- strsplit(label, " ", fixed = TRUE)[[1]]
  if (length(words) < 2L || approx_text_mm(label) <= avail_mm) return(label)
  splits <- lapply(seq_len(length(words) - 1L), function(k) {
    c(paste(utils::head(words, k), collapse = " "), paste(utils::tail(words, -k), collapse = " "))
  })
  widest <- vapply(splits, function(x) max(vapply(x, approx_text_mm, numeric(1))), numeric(1))
  paste(splits[[which.min(widest)]], collapse = "\n")
}

# Compact NES bars boxed by gene set collection, with the term names written inside the bars.
# terms needs Database, Label, NES, pvalue and p.adjust, with positive NES only.
build_compact_gsea_panel <- function(terms, title) {
  if (nrow(terms) == 0L) stop("No gene sets to plot for '", title, "'.")
  if (any(terms$NES <= 0)) stop("The compact GSEA panel only draws positive NES ('", title, "').")
  terms$Database <- as.character(terms$Database)
  terms$box <- match(terms$Database, intersect(names(GENE_SET_DB_PALETTE), terms$Database))
  terms <- terms[order(terms$box, -terms$NES, terms$p.adjust, terms$pvalue), , drop = FALSE]
  terms$fill_col <- unname(GENE_SET_DB_PALETTE[terms$Database])
  terms$neg_log10_fdr <- -log10(pmax(terms$p.adjust, 1e-300))

  x_max <- ceiling(max(terms$NES) * 5) / 5 + 0.16
  x_breaks <- seq(0, x_max, by = 0.5)
  # Estimate available bar width (mm) in print and wrap labels onto at most two lines.
  avail_mm <- pmax(16, terms$NES / x_max * 39.35 - 4.2)
  terms$label <- mapply(wrap_label_two_lines, terms$Label, avail_mm)

  # Stack rows downward from y = 0, expanding two-line rows and padding short collection boxes.
  terms$row_h <- ifelse(grepl("\n", terms$label, fixed = TRUE), 1.66, 1)
  box_gap <- 0.26
  box_pad <- as.numeric(tapply(terms$row_h, terms$box, function(h) max(0.18, (3.25 - sum(h)) / 2)))
  pad_above <- 2 * cumsum(box_pad) - box_pad
  terms$y <- -(cumsum(terms$row_h) - terms$row_h / 2 + pad_above[terms$box] + box_gap * (terms$box - 1))
  terms$bar_half <- (terms$row_h - 0.16) / 2
  boxes <- terms %>%
    dplyr::group_by(box, Database) %>%
    dplyr::summarise(ymin = min(y - row_h / 2) - box_pad[box[1]], ymax = max(y + row_h / 2) + box_pad[box[1]],
                     .groups = "drop")
  grid_df <- merge(boxes, data.frame(x = x_breaks[x_breaks > 0]))

  size_range <- c(0.95, 2.20)
  size_lim <- c(floor(min(terms$neg_log10_fdr) * 10), ceiling(max(terms$neg_log10_fdr) * 10)) / 10
  p <- ggplot2::ggplot(terms) +
    ggplot2::geom_segment(data = grid_df, ggplot2::aes(x = x, xend = x, y = ymin, yend = ymax),
                          colour = "grey90", linewidth = 0.22) +
    ggplot2::geom_rect(ggplot2::aes(xmin = 0, xmax = NES, ymin = y - bar_half, ymax = y + bar_half, fill = fill_col),
                       alpha = 0.20) +
    ggplot2::geom_point(ggplot2::aes(x = NES, y = y, size = neg_log10_fdr, fill = fill_col),
                        shape = 21, colour = "grey20", stroke = 0.24) +
    ggplot2::geom_text(ggplot2::aes(x = 0.025 * x_max, y = y, label = label), hjust = 0, lineheight = 0.80,
                       size = PT_AXIS_TEXT / ggplot2::.pt, family = FIG_FONT, colour = "black") +
    ggplot2::geom_rect(data = boxes, ggplot2::aes(xmin = 0, xmax = x_max, ymin = ymin, ymax = ymax),
                       fill = NA, colour = "grey55", linewidth = 0.40) +
    ggplot2::geom_text(data = boxes, ggplot2::aes(x = 1.052 * x_max, y = (ymin + ymax) / 2, label = GENE_SET_DB_STRIPS[Database]),
                       angle = -90, size = PT_AXIS_TITLE / ggplot2::.pt, family = FIG_FONT, colour = "black") +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_size_continuous(range = size_range, limits = size_lim, guide = "none") +
    ggplot2::scale_x_continuous(breaks = x_breaks, labels = format(x_breaks, drop0trailing = TRUE, trim = TRUE)) +
    ggplot2::coord_cartesian(xlim = c(0, x_max), ylim = c(min(boxes$ymin), 0), expand = FALSE, clip = "off") +
    ggplot2::labs(title = title, x = "NES", y = NULL) +
    theme_pub_text() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0, size = PT_TITLE, colour = "black", margin = ggplot2::margin(b = 1.5)),
      axis.title.x = ggplot2::element_text(size = PT_AXIS_TITLE, colour = "black", margin = ggplot2::margin(t = 1)),
      axis.text.x = ggplot2::element_text(size = PT_AXIS_TEXT, colour = "black", margin = ggplot2::margin(t = 1)),
      axis.ticks.x = ggplot2::element_line(colour = "grey55", linewidth = 0.30),
      axis.ticks.length.x = grid::unit(1.4, "pt"),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(1, 12.5, 0.5, 2.5, unit = "pt")
    )

  key <- data.frame(x = c(24.5, 34.5), size = size_lim, lx = c(22.5, 37), hjust = c(1, 0))
  p_key <- ggplot2::ggplot(key, ggplot2::aes(y = 0)) +
    ggplot2::geom_point(ggplot2::aes(x = x, size = size), shape = 21, fill = "grey45", colour = "grey20", stroke = 0.24) +
    ggplot2::geom_text(ggplot2::aes(x = lx, label = sprintf("%.1f", size), hjust = hjust),
                       size = PT_LEGEND_TXT / ggplot2::.pt, family = FIG_FONT) +
    ggplot2::annotate("text", x = 17.5, y = 0, label = "\u2212log\u2081\u2080(FDR)", hjust = 1,
                      size = PT_LEGEND_TTL / ggplot2::.pt, family = FIG_FONT) +
    ggplot2::annotate("segment", x = 26.7, xend = 32, y = 0, yend = 0, colour = "grey35", linewidth = 0.30,
                      arrow = grid::arrow(length = grid::unit(0.038, "in"), type = "closed")) +
    ggplot2::scale_size_continuous(range = size_range, limits = size_lim, guide = "none") +
    ggplot2::coord_cartesian(xlim = c(0, 45), ylim = c(-1, 1), expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_family = FIG_FONT) +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 12.5, 0, 2.5, unit = "pt"))

  patchwork::wrap_plots(p, p_key, ncol = 1, heights = grid::unit(c(1, 0.17), c("null", "in"))) &
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

# Panel dimensions (in) for Fig 5a (compact GSEA) and Fig 5b (volcano: 6.78 cm h x 5.97 cm w).
FIG5B_VOLC_W <- 5.97 / 2.54
FIG5B_VOLC_H <- 6.78 / 2.54

GSEA_COMPACT_W <- 4.5 / 2.54
GSEA_COMPACT_H <- 6.95 / 2.54

# ACTB split-violin panel dimensions (3.5 cm h x 5.5 cm w, including bottom legend).
ACTB_PANEL_W <- 5.5 / 2.54
ACTB_PANEL_H <- 3.5 / 2.54
ACTB_GROUPS  <- c("EPI", "PrE", "Polar TE", "TE", "All cells")
ACTB_CONDS   <- c("Uncapsuled", "Hatched")

fdr_to_stars <- function(p) {
  if (is.na(p) || p >= 0.05) return("ns")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  "*"
}

load_actb_expression <- function(h5_path, gene = "ACTB") {
  sce <- read_h5ad_rhdf5(h5_path, layers = c("counts"), obsm = character(0))
  rownames(sce) <- make.unique(rownames(sce))
  stopifnot(gene %in% rownames(sce))
  cts <- SummarizedExperiment::assay(sce, "counts")
  lib <- Matrix::colSums(cts)
  raw_g <- as.numeric(cts[gene, ])
  log_g <- log1p(raw_g / pmax(lib, 1) * 1e4)

  df <- data.frame(
    sample = as.character(SummarizedExperiment::colData(sce)$samples),
    cell_type = standardize_lineage(SummarizedExperiment::colData(sce)$cell_type),
    expr = log_g,
    detected = raw_g > 0,
    stringsAsFactors = FALSE
  )
  df <- df[!is.na(df$sample) & df$cell_type %in% c("EPI", "PrE", "Polar TE", "TE"), , drop = FALSE]
  df$condition <- factor(ifelse(df$sample == "capsuled", "Hatched", "Uncapsuled"), levels = ACTB_CONDS)
  df_all <- rbind(df, transform(df, cell_type = "All cells"))
  df_all$group <- factor(df_all$cell_type, levels = ACTB_GROUPS)
  df_all
}

load_edger_gene_stats <- function(gene) {
  file_map <- c(
    "EPI"       = "05_edgeR_EPI.csv",
    "PrE"       = "05_edgeR_PrE.csv",
    "Polar TE"  = "05_edgeR_Polar_TE.csv",
    "TE"        = "05_edgeR_TE.csv",
    "All cells" = "05_edgeR_ALL.csv"
  )
  rows <- lapply(names(file_map), function(grp) {
    tab <- utils::read.csv(file.path(OUT_TABLES, file_map[[grp]]), stringsAsFactors = FALSE)
    hit <- tab[tab$gene == gene, , drop = FALSE]
    stopifnot(nrow(hit) == 1L)
    data.frame(
      group = grp,
      log2FC = as.numeric(hit$logfoldchanges[1]),
      logCPM = as.numeric(hit$scores[1]),
      F_stat = as.numeric(hit$F[1]),
      pvalue = as.numeric(hit$pvals[1]),
      FDR = as.numeric(hit$pvals_adj[1]),
      stringsAsFactors = FALSE
    )
  })
  de <- dplyr::bind_rows(rows)
  de$group <- factor(de$group, levels = ACTB_GROUPS)
  de$x <- as.numeric(de$group)
  de$sig <- !is.na(de$FDR) & de$FDR < 0.05
  de$stars <- vapply(de$FDR, fdr_to_stars, character(1))
  de$lfc_lbl <- ifelse(de$log2FC >= 0,
                       sprintf("+%.2f", de$log2FC),
                       sprintf("\u2212%.2f", abs(de$log2FC)))
  de$stat_lbl <- paste0(de$stars, "\n", de$lfc_lbl)
  de
}

build_split_violin_polys <- function(df, half_width = 0.39, n_grid = 256L) {
  polys <- list()
  for (grp in ACTB_GROUPS) {
    x0 <- match(grp, ACTB_GROUPS)
    for (cond in ACTB_CONDS) {
      vals <- df$expr[df$group == grp & df$condition == cond]
      d <- stats::density(vals, from = min(vals), to = max(vals), n = n_grid, adjust = 1.0)
      y_seq <- d$x
      w_seq <- d$y / max(d$y) * half_width
      side <- if (cond == "Uncapsuled") -1 else 1
      polys[[paste(grp, cond, sep = "_")]] <- data.frame(
        group = grp,
        condition = cond,
        poly_id = paste(grp, cond, sep = "_"),
        x = c(rep(x0, length(y_seq)), rev(x0 + side * w_seq)),
        y = c(y_seq, rev(y_seq)),
        stringsAsFactors = FALSE
      )
    }
  }
  out <- dplyr::bind_rows(polys)
  out$condition <- factor(out$condition, levels = ACTB_CONDS)
  out
}

summarize_actb_expression <- function(df) {
  df %>%
    dplyr::group_by(group, condition) %>%
    dplyr::summarise(
      n = dplyr::n(),
      pct_det = mean(detected) * 100,
      mean_expr = mean(expr),
      q25 = as.numeric(stats::quantile(expr, 0.25)),
      med = as.numeric(stats::quantile(expr, 0.50)),
      q75 = as.numeric(stats::quantile(expr, 0.75)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      x_center = as.numeric(group),
      x_pos = x_center + ifelse(condition == "Uncapsuled", -0.065, 0.065)
    )
}

build_actb_violin_panel <- function(df, de, stats_df) {
  polys <- build_split_violin_polys(df, half_width = 0.39)
  y_brk <- 5.20
  y_tick <- 5.06
  brk_df <- de %>%
    dplyr::mutate(
      x_left = x - 0.18,
      x_right = x + 0.18,
      y_top = y_brk,
      y_bot = y_tick,
      y_txt = y_brk + 0.10
    )

  ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = 4.5, xmax = 5.55, ymin = -Inf, ymax = Inf, fill = "#F5F7FA", color = NA) +
    ggplot2::geom_vline(xintercept = 4.5, linetype = "dashed", color = "grey65", linewidth = 0.25) +
    ggplot2::geom_polygon(
      data = polys,
      ggplot2::aes(x = x, y = y, group = poly_id, fill = condition),
      color = "#2B2B2B", linewidth = 0.18, alpha = 0.82
    ) +
    ggplot2::geom_segment(
      data = stats_df,
      ggplot2::aes(x = x_pos, xend = x_pos, y = q25, yend = q75),
      color = "#1A1A1A", linewidth = 0.45, lineend = "round"
    ) +
    ggplot2::geom_point(
      data = stats_df,
      ggplot2::aes(x = x_pos, y = med),
      shape = 21, fill = "white", color = "#1A1A1A", size = 0.85, stroke = 0.32
    ) +
    ggplot2::geom_segment(
      data = brk_df,
      ggplot2::aes(x = x_left, xend = x_right, y = y_top, yend = y_top,
                   color = ifelse(sig, "#1A1A1A", "#9A9A9A")),
      linewidth = 0.24
    ) +
    ggplot2::geom_segment(
      data = brk_df,
      ggplot2::aes(x = x_left, xend = x_left, y = y_bot, yend = y_top,
                   color = ifelse(sig, "#1A1A1A", "#9A9A9A")),
      linewidth = 0.24
    ) +
    ggplot2::geom_segment(
      data = brk_df,
      ggplot2::aes(x = x_right, xend = x_right, y = y_bot, yend = y_top,
                   color = ifelse(sig, "#1A1A1A", "#9A9A9A")),
      linewidth = 0.24
    ) +
    ggplot2::geom_text(
      data = brk_df,
      ggplot2::aes(x = x, y = y_txt, label = stat_lbl, color = ifelse(sig, "#1A1A1A", "#6E6E6E")),
      fontface = "plain", vjust = 0, lineheight = 0.88,
      size = 5.0 / ggplot2::.pt, family = FIG_FONT
    ) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_fill_manual(values = PALETTE_CONDITION[ACTB_CONDS], breaks = ACTB_CONDS, name = NULL) +
    ggplot2::scale_x_continuous(breaks = seq_along(ACTB_GROUPS), labels = ACTB_GROUPS, limits = c(0.45, 5.55), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = 0:5, limits = c(0, 6.65), expand = ggplot2::expansion(mult = c(0.02, 0.02))) +
    ggplot2::labs(title = expression(italic("ACTB")), x = NULL, y = "Log-norm expression") +
    ggplot2::guides(fill = ggplot2::guide_legend(
      nrow = 1,
      override.aes = list(alpha = 1, color = "#2B2B2B", linewidth = 0.28)
    )) +
    ggplot2::theme_bw(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = PT_TITLE, color = "black", margin = ggplot2::margin(b = 1.5)),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(color = "#EAEAEA", linewidth = 0.20),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "grey35", fill = NA, linewidth = 0.32),
      axis.ticks = ggplot2::element_line(linewidth = 0.24, color = "grey35"),
      axis.ticks.length = grid::unit(1.4, "pt"),
      axis.text.x = ggplot2::element_text(size = PT_AXIS_TEXT, face = "plain", color = "black", margin = ggplot2::margin(t = 1.5)),
      axis.text.y = ggplot2::element_text(size = PT_AXIS_TEXT, face = "plain", color = "black"),
      axis.title.y = ggplot2::element_text(size = PT_AXIS_TITLE, face = "plain", color = "black", lineheight = 0.90, margin = ggplot2::margin(r = 2)),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.key = ggplot2::element_blank(),
      legend.key.width = grid::unit(0.32, "cm"),
      legend.key.height = grid::unit(0.085, "cm"),
      legend.key.spacing.x = grid::unit(0.45, "cm"),
      legend.text = ggplot2::element_text(size = PT_LEGEND_TXT, color = "black", margin = ggplot2::margin(l = 3, unit = "pt")),
      legend.margin = ggplot2::margin(t = 1, r = 0, b = 1, l = 0, unit = "pt"),
      legend.box.margin = ggplot2::margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"),
      legend.box.spacing = grid::unit(3, "pt"),
      legend.background = ggplot2::element_rect(fill = "transparent", color = NA),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin = ggplot2::margin(1.5, 2, 1.5, 1.5, unit = "pt")
    )
}

render_deg_group <- function() {
  edger_csv     <- file.path(OUT_TABLES, "05_edgeR_ALL.csv")
  kegg_gsea_csv <- file.path(OUT_TABLES, "05_gsea_kegg_all_groups.csv")
  go_gsea_csv   <- file.path(OUT_TABLES, "05_gsea_go_all_groups.csv")
  h5_path       <- file.path(OUT_OBJECTS, "02_cap_uncap_unbatch.h5ad")
  edger_lin_csv <- file.path(OUT_TABLES, paste0("05_edgeR_", c("EPI", "PrE", "Polar_TE", "TE"), ".csv"))
  req <- c(edger_csv, kegg_gsea_csv, go_gsea_csv, h5_path, edger_lin_csv)
  missing <- req[!file.exists(req)]
  if (length(missing) > 0L) {
    stop("Missing outputs of 02_integration.py / 05_de_and_enrichment.R: ", paste(missing, collapse = ", "))
  }

  message("Rendering Figure 5 DEG and curated enrichment panels...")
  p_vol <- build_volcano_panel(edger_csv)
  save_pub_panel(p_vol, OUT_FIGS, "fig5b_deg_volcano", width_in = FIG5B_VOLC_W, height_in = FIG5B_VOLC_H)

  curated <- curated_gsea_table(kegg_gsea_csv, go_gsea_csv)
  utils::write.csv(curated, file.path(OUT_TABLES, "07_gsea_curated_sets_ALL.csv"), row.names = FALSE)
  stopifnot(!anyNA(curated$p.adjust), all(curated$p.adjust < 0.05))
  save_pub_panel(build_compact_gsea_panel(curated, "Hatched vs Uncapsuled GSEA"), OUT_FIGS,
                 "fig5a_gsea_curated_compact", width_in = GSEA_COMPACT_W, height_in = GSEA_COMPACT_H, dpi = 450)

  message("Rendering ACTB split-violin panel (3.5 cm x 5.5 cm)...")
  actb_df    <- load_actb_expression(h5_path, gene = "ACTB")
  actb_de    <- load_edger_gene_stats("ACTB")
  actb_stats <- summarize_actb_expression(actb_df)
  actb_tbl   <- actb_stats %>%
    dplyr::left_join(
      actb_de %>% dplyr::select(group, log2FC, logCPM, F_stat, pvalue, FDR, sig, stars),
      by = "group"
    )
  utils::write.csv(actb_tbl, file.path(OUT_TABLES, "07_actb_lineage_summary.csv"), row.names = FALSE)

  p_actb <- build_actb_violin_panel(actb_df, actb_de, actb_stats)
  save_pub_panel(p_actb, OUT_FIGS, "fig5e_actb_lineage_violin", width_in = ACTB_PANEL_W, height_in = ACTB_PANEL_H, dpi = 600)
  invisible(TRUE)
}

# ============================================================================
# 2. hdWGCNA Panels (Fig 5c-d, 5f-g & Extended Data Fig 8a-b)
# ============================================================================

HDWGCNA_LINEAGES  <- c("EPI", "PrE", "TE", "Polar TE")
HDWGCNA_GRID_NCOL <- 4L
HDWGCNA_N_TOP_HUBS <- 10L
HDWGCNA_NET_EDGES  <- 100L
HDWGCNA_HUB_MODULE <- "turquoise"
HDWGCNA_ACTOMYOSIN_HUBS <- c("TIAM1", "PATJ", "TRIO", "ASAP1", "PTK2", "DOCK1")

# Panel dimensions (in) for hdWGCNA lineage & turquoise ME UMAPs, combined ED 8b (2 x 4 ME UMAPs
# over 2 x 4 hub networks), and turquoise hub-gene expression / log2FC panels.
HDWGCNA_LEFT_W   <- 2.10
HDWGCNA_LIN_H    <- 1.85
HDWGCNA_TURQ_W   <- 1.85
HDWGCNA_TURQ_H   <- HDWGCNA_LIN_H
HDWGCNA_GRID_W   <- 7.00
HDWGCNA_ME_H     <- 2.30
HDWGCNA_ED8B_GAP <- 0.25
HDWGCNA_NET_H    <- 3.00
HDWGCNA_HUB_W    <- 9 / 2.54
HDWGCNA_HUB_H    <- 6 / 2.54
HDWGCNA_LFC_W    <- 5.5 / 2.54
HDWGCNA_LFC_H    <- 6.5 / 2.54

# Modules are named after R colours; the lightest are darkened so points, gradients and network
# nodes stay visible on white.
hdwgcna_module_colours <- function(mods) {
  cols <- stats::setNames(mods, mods)
  darker <- c(yellow = "#E0B000", greenyellow = "#7FBF00", pink = "#E7608F")
  hit <- intersect(mods, names(darker))
  cols[hit] <- darker[hit]
  cols
}

theme_hdwgcna_dotplot <- function() {
  ggplot2::theme_bw(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = PT_TITLE, margin = ggplot2::margin(b = 1)),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, color = "grey25", margin = ggplot2::margin(b = 2)),
      plot.title.position = "plot",
      panel.grid.major = ggplot2::element_line(linewidth = 0.25, color = "grey90"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "grey45", linewidth = 0.40),
      axis.ticks = ggplot2::element_line(linewidth = 0.28),
      axis.ticks.length = grid::unit(1.5, "pt"),
      axis.text = ggplot2::element_text(color = "black"),
      legend.key.size = grid::unit(0.12, "in"),
      legend.margin = ggplot2::margin(0, 0, 0, 2, unit = "pt"),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin = ggplot2::margin(2, 2, 2, 2, unit = "pt")
    )
}

build_hdwgcna_lineage_umap <- function(cells) {
  df <- cells[order(match(as.character(cells$lineage), c("TE", "EPI", "PrE", "Polar TE"))), , drop = FALSE]
  ar <- build_corner_arrows(df, "UMAP1", "UMAP2", pad_left = 0.16, pad_bottom = 0.16, arrow_frac = 0.26)
  centroids <- df %>%
    dplyr::group_by(lineage) %>%
    dplyr::summarise(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2), .groups = "drop")
  p <- ggplot2::ggplot(df, ggplot2::aes(x = UMAP1, y = UMAP2, fill = lineage)) +
    geom_cells() +
    ggrepel::geom_text_repel(
      data = centroids,
      ggplot2::aes(x = UMAP1, y = UMAP2, label = lineage),
      inherit.aes = FALSE,
      size = PT_REPEL / ggplot2::.pt,
      fontface = "bold",
      family = FIG_FONT,
      color = "black",
      bg.color = "white",
      bg.r = 0.15,
      min.segment.length = Inf,
      seed = 42,
      max.time = 3600
    ) +
    ggplot2::scale_fill_manual(values = PALETTE_LINEAGE[HDWGCNA_LINEAGES], name = NULL) +
    ggplot2::coord_fixed(xlim = ar$xlim, ylim = ar$ylim, expand = FALSE) +
    ggplot2::guides(fill = cell_legend()) +
    ggplot2::labs(title = "Lineage") +
    theme_umap_clean()
  add_corner_umap_arrows(p, ar, arrow_lw = 0.30, arrow_len_cm = 0.065)
}

# Plot one module's unharmonized eigengene per cell, capped at its 99th percentile.
build_hdwgcna_me_umap <- function(cells, me, md, col, ar = NULL, barheight = grid::unit(0.38, "in")) {
  if (is.null(ar)) {
    ar <- build_corner_arrows(cells, "UMAP1", "UMAP2", pad_left = 0.03, pad_bottom = 0.03)
  }
  df <- cells
  df$me <- me[rownames(cells), md]
  df <- df[order(df$me), , drop = FALSE]
  hi <- signif(stats::quantile(df$me, 0.99, names = FALSE), 2)
  ggplot2::ggplot(df, ggplot2::aes(x = UMAP1, y = UMAP2, fill = me)) +
    geom_cells() +
    ggplot2::scale_fill_gradient(
      low = "grey88", high = col, limits = c(0, hi), breaks = c(0, hi),
      labels = c("0", format(hi, trim = TRUE)), oob = scales::squish, name = NULL
    ) +
    ggplot2::coord_fixed(xlim = ar$xlim, ylim = ar$ylim, expand = FALSE) +
    ggplot2::guides(fill = ggplot2::guide_colourbar(
      barwidth = grid::unit(0.05, "in"), barheight = barheight, ticks = FALSE
    )) +
    ggplot2::labs(title = md) +
    theme_umap_clean() +
    ggplot2::theme(legend.margin = ggplot2::margin(0, 0, 0, 1, unit = "pt"))
}

build_hdwgcna_me_umap_grid <- function(cells, me, mods, mod_cols) {
  ar <- build_corner_arrows(cells, "UMAP1", "UMAP2", pad_left = 0.03, pad_bottom = 0.03)
  plots <- lapply(mods, function(md) build_hdwgcna_me_umap(cells, me, md, mod_cols[[md]], ar = ar))
  patchwork::wrap_plots(plots, ncol = HDWGCNA_GRID_NCOL)
}

# Circular hub-gene network: genes ordered clockwise by kME (top 10 enlarged) with the strongest TOM edges.
build_hdwgcna_hub_network <- function(hubs, edges, md, col) {
  h <- hubs[hubs$module == md, , drop = FALSE]
  h <- h[order(h$hub_rank), , drop = FALSE]
  a <- pi / 2 - 2 * pi * (seq_len(nrow(h)) - 1) / nrow(h)
  nodes <- data.frame(gene = h$gene, x = cos(a), y = sin(a),
                      top = h$hub_rank <= HDWGCNA_N_TOP_HUBS)
  left <- cos(a) < -1e-9
  nodes$lx <- 1.10 * cos(a)
  nodes$ly <- 1.10 * sin(a)
  nodes$text_angle <- a * 180 / pi + ifelse(left, 180, 0)
  nodes$hjust <- ifelse(left, 1, 0)

  e <- edges[edges$module == md, , drop = FALSE]
  e <- utils::head(e[order(-e$tom), , drop = FALSE], HDWGCNA_NET_EDGES)
  i_from <- match(e$from, nodes$gene)
  i_to <- match(e$to, nodes$gene)
  e$x <- nodes$x[i_from]
  e$y <- nodes$y[i_from]
  e$xend <- nodes$x[i_to]
  e$yend <- nodes$y[i_to]
  e$w <- e$tom / max(e$tom)
  e <- e[order(e$w), , drop = FALSE]

  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = e, ggplot2::aes(x = x, y = y, xend = xend, yend = yend, alpha = w),
      colour = col, linewidth = 0.20
    ) +
    ggplot2::scale_alpha_continuous(range = c(0.10, 0.75), guide = "none") +
    ggplot2::geom_point(
      data = nodes, ggplot2::aes(x = x, y = y, size = top),
      shape = 21, fill = col, colour = "grey15", stroke = 0.25
    ) +
    ggplot2::scale_size_manual(values = c(`TRUE` = 1.5, `FALSE` = 0.9), guide = "none") +
    ggplot2::geom_text(
      data = nodes, ggplot2::aes(x = lx, y = ly, label = gene, angle = text_angle, hjust = hjust),
      vjust = 0.5, size = PT_REPEL / ggplot2::.pt, family = FIG_FONT, colour = "black"
    ) +
    ggplot2::coord_fixed(xlim = c(-1.85, 1.85), ylim = c(-1.85, 1.85), expand = FALSE, clip = "off") +
    ggplot2::labs(title = md) +
    ggplot2::theme_void(base_family = FIG_FONT) +
    theme_pub_text(axes = FALSE) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = PT_TITLE, margin = ggplot2::margin(b = 1)),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      plot.margin = ggplot2::margin(5, 2, 1, 2, unit = "pt")
    )
}

build_hdwgcna_network_grid <- function(hubs, edges, mods, mod_cols) {
  plots <- lapply(mods, function(md) build_hdwgcna_hub_network(hubs, edges, md, mod_cols[[md]]))
  patchwork::wrap_plots(plots, ncol = HDWGCNA_GRID_NCOL)
}

build_hdwgcna_ed8b_panel <- function(cells, me, hubs, edges, mods, mod_cols) {
  p_me  <- build_hdwgcna_me_umap_grid(cells, me, mods, mod_cols)
  p_net <- build_hdwgcna_network_grid(hubs, edges, mods, mod_cols)
  patchwork::wrap_plots(
    p_me, patchwork::plot_spacer(), p_net,
    ncol = 1,
    heights = c(HDWGCNA_ME_H, HDWGCNA_ED8B_GAP, HDWGCNA_NET_H)
  ) &
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "transparent", color = NA))
}

hdwgcna_hub_gene_axis <- function(genes) {
  face <- ifelse(genes %in% HDWGCNA_ACTOMYOSIN_HUBS, "bold.italic", "italic")
  # ggplot2 warns on vectorised element_text(), but it is the only way to set per-label faces.
  suppressWarnings(ggplot2::theme(axis.text.y = ggplot2::element_text(face = rev(face), colour = "black")))
}

# Ranked kME lollipop of one module's hubs; actomyosin regulators are bold with darker dots.
build_hdwgcna_hub_lollipop <- function(hubs, md, col) {
  h <- hubs[hubs$module == md, , drop = FALSE]
  h <- h[order(h$hub_rank), , drop = FALSE]
  h$gene_f <- factor(h$gene, levels = rev(h$gene))
  h$acto <- h$gene %in% HDWGCNA_ACTOMYOSIN_HUBS
  x0 <- floor(min(h$kME) * 50) / 50 - 0.01
  dark <- grDevices::colorRampPalette(c(col, "black"))(11)[5]
  ggplot2::ggplot(h, ggplot2::aes(y = gene_f)) +
    ggplot2::geom_segment(ggplot2::aes(x = x0, xend = kME, yend = gene_f), colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(x = kME, fill = acto), shape = 21, colour = "grey15", stroke = 0.25, size = 1.6) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = dark, `FALSE` = col), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(x0, NA), expand = ggplot2::expansion(mult = c(0, 0.04)),
                                breaks = seq(0, 1, 0.02)) +
    ggplot2::labs(title = paste(md, "hub genes"), x = "kME", y = NULL) +
    ggplot2::theme_classic(base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = PT_TITLE, margin = ggplot2::margin(b = 1)),
      axis.line = ggplot2::element_line(linewidth = 0.3),
      axis.ticks = ggplot2::element_line(linewidth = 0.28),
      axis.ticks.length = grid::unit(1.5, "pt"),
      axis.text = ggplot2::element_text(colour = "black"),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      plot.margin = ggplot2::margin(2, 4, 2, 2, unit = "pt")
    ) +
    hdwgcna_hub_gene_axis(h$gene)
}

# Seurat::DotPlot summary of the same hubs by lineage, sharing the lollipop's gene order.
build_hdwgcna_hub_dotplot <- function(dot, genes) {
  dot$gene_f <- factor(as.character(dot$features.plot), levels = rev(genes))
  ggplot2::ggplot(dot, ggplot2::aes(x = id, y = gene_f)) +
    ggplot2::geom_point(ggplot2::aes(size = pct.exp, colour = avg.exp.scaled)) +
    ggplot2::scale_colour_gradient2(low = "blue", mid = "grey95", high = "red", name = "Average\nExpression") +
    ggplot2::scale_radius(range = c(0, 2.5), name = "Percent\nExpressed") +
    ggplot2::guides(
      colour = ggplot2::guide_colourbar(order = 1, barwidth = grid::unit(0.07, "in"), barheight = grid::unit(0.50, "in")),
      size = ggplot2::guide_legend(order = 2)
    ) +
    ggplot2::labs(title = "Expression by lineage", x = NULL, y = NULL) +
    theme_hdwgcna_dotplot() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
}

build_hdwgcna_hub_panel <- function(hubs, dot, md, col) {
  genes <- hubs$gene[hubs$module == md][order(hubs$hub_rank[hubs$module == md])]
  patchwork::free(build_hdwgcna_hub_lollipop(hubs, md, col), type = "label", side = "b") +
    build_hdwgcna_hub_dotplot(dot, genes) +
    patchwork::plot_layout(widths = c(1, 0.75))
}

# gseGO descriptions are lower case; capitalise the first letter unless the term opens with a
# mixed-case symbol such as "mRNA".
go_term_label <- function(x) {
  cap <- grepl("^[a-z][a-z]", x)
  x[cap] <- paste0(toupper(substr(x[cap], 1L, 1L)), substr(x[cap], 2L, nchar(x[cap])))
  x
}

# Hatched vs Uncapsuled log2FC of the actomyosin hub genes per lineage and across all cells.
# Framed tiles with stars have FDR < 0.05; the others are faded.
build_hdwgcna_hub_lfc_heatmap <- function(hubs, md, col) {
  h <- hubs[hubs$module == md & hubs$gene %in% HDWGCNA_ACTOMYOSIN_HUBS, , drop = FALSE]
  genes <- h$gene[order(h$hub_rank)]
  stopifnot(setequal(genes, HDWGCNA_ACTOMYOSIN_HUBS))
  xpos <- c("TE" = 1, "Polar TE" = 2, "EPI" = 3, "PrE" = 4, "All cells" = 5.22)
  d <- dplyr::bind_rows(lapply(genes, function(g) cbind(gene = g, load_edger_gene_stats(g))))
  d$x <- xpos[as.character(d$group)]
  d$y <- match(d$gene, rev(genes))
  d$stars[!d$sig] <- ""
  d$value <- sub("^-", "\u2212", sprintf("%.2f", d$log2FC))
  d$txt_col <- dplyr::case_when(!d$sig ~ "grey45", abs(d$log2FC) > 0.72 ~ "white", TRUE ~ "black")

  top_y <- length(genes) + 0.50
  hdr <- data.frame(group = names(xpos), x = unname(xpos))
  bars <- hdr[hdr$group != "All cells", , drop = FALSE]
  txt <- PT_AXIS_TEXT / ggplot2::.pt
  ggplot2::ggplot(d) +
    ggplot2::annotate("rect", xmin = -1.52, xmax = -0.96, ymin = 0.54, ymax = top_y - 0.04, fill = col) +
    ggplot2::annotate("text", x = -1.24, y = (length(genes) + 1) / 2, angle = 90,
                      label = paste0(toupper(substr(md, 1L, 1L)), substring(md, 2L), " hub genes"),
                      size = (PT_AXIS_TITLE - 0.3) / ggplot2::.pt, family = FIG_FONT, colour = "black") +
    ggplot2::geom_text(data = data.frame(y = seq_along(genes), label = rev(genes)),
                       ggplot2::aes(x = 0.41, y = y, label = label), hjust = 1, size = txt,
                       family = FIG_FONT, fontface = "italic", colour = "black") +
    ggplot2::geom_tile(ggplot2::aes(x = x, y = y, fill = log2FC, alpha = ifelse(sig, 1, 0.26)), width = 0.94, height = 0.92) +
    ggplot2::geom_tile(data = d[d$sig, , drop = FALSE], ggplot2::aes(x = x, y = y),
                       fill = NA, colour = "grey25", linewidth = 0.25, width = 0.94, height = 0.92) +
    ggplot2::annotate("segment", x = 4.61, xend = 4.61, y = 0.54, yend = top_y + 0.52,
                      colour = "grey75", linewidth = 0.28, linetype = "dashed") +
    ggplot2::geom_text(ggplot2::aes(x = x, y = y + ifelse(sig, 0.14, 0), label = value, colour = txt_col),
                       size = txt, family = FIG_FONT) +
    ggplot2::geom_text(ggplot2::aes(x = x, y = y - 0.24, label = stars, colour = txt_col),
                       size = txt, family = FIG_FONT) +
    ggplot2::annotate("text", x = (0.53 + max(xpos) + 0.47) / 2, y = top_y + 0.80, label = "Hatched vs Uncapsuled",
                      size = PT_TITLE / ggplot2::.pt, family = FIG_FONT, colour = "black") +
    ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = x - 0.47, xmax = x + 0.47, ymin = top_y + 0.04, ymax = top_y + 0.16),
                       fill = PALETTE_LINEAGE[bars$group]) +
    ggplot2::geom_text(data = hdr, ggplot2::aes(x = x, y = top_y + 0.39, label = group),
                       size = txt, family = FIG_FONT, colour = "black") +
    ggplot2::scale_alpha_identity() +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", limits = c(-1.5, 1.5), oob = scales::squish,
      breaks = c(-1.5, -0.75, 0, 0.75, 1.5), labels = c("\u22121.5", "\u22120.75", "0", "0.75", "1.5"),
      name = "Log\u2082FC"
    ) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = c(0.05, 0))) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = c(0.04, 0.05))) +
    ggplot2::coord_fixed(ratio = 1.24, clip = "off", xlim = c(-1.54, max(xpos) + 0.49), ylim = c(0.46, top_y + 1)) +
    ggplot2::guides(fill = ggplot2::guide_colourbar(
      title.position = "top", title.hjust = 0.5,
      barwidth = grid::unit(0.075, "in"), barheight = grid::unit(1.40, "in"),
      ticks.colour = "black", frame.colour = "black", frame.linewidth = 0.25
    )) +
    ggplot2::theme_void(base_family = FIG_FONT) +
    theme_pub_text(axes = FALSE) +
    ggplot2::theme(
      legend.justification = c(0.5, 0.42),
      legend.title = ggplot2::element_text(size = PT_LEGEND_TXT, margin = ggplot2::margin(b = 3)),
      legend.text = ggplot2::element_text(size = PT_LEGEND_TXT, margin = ggplot2::margin(l = 2)),
      legend.margin = ggplot2::margin(0, 0, 0, 1, unit = "pt"),
      plot.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      plot.margin = ggplot2::margin(2, 2, 2, 2, unit = "pt")
    )
}

# One module's most significant positively enriched GO terms per collection.
build_hdwgcna_module_go_panel <- function(gsea, md, n_terms = 5L, fdr_cut = 0.05) {
  sig <- gsea[gsea$module == md & gsea$p.adjust < fdr_cut & gsea$NES > 0, , drop = FALSE]
  sig <- sig[order(sig$p.adjust, sig$pvalue, -sig$NES, sig$Description, method = "radix"), , drop = FALSE]
  top <- do.call(rbind, lapply(c("BP", "CC", "MF"), function(o) utils::head(sig[sig$ont == o, , drop = FALSE], n_terms)))
  top$Database <- paste0("GO:", top$ont)
  top$Label <- go_term_label(top$Description)
  build_compact_gsea_panel(top, paste0(toupper(substr(md, 1L, 1L)), substring(md, 2L), " Module GO GSEA"))
}

render_hdwgcna_group <- function() {
  rds_path  <- file.path(OUT_OBJECTS, "06_hdwgcna_pooled.rds")
  hubs_csv  <- file.path(OUT_TABLES, "06_hdwgcna_hub_genes.csv")
  edges_csv <- file.path(OUT_TABLES, "06_hdwgcna_hub_network.csv")
  gsea_csv  <- file.path(OUT_TABLES, "06_module_gsea_go.csv")
  edger_csv <- file.path(OUT_TABLES, paste0("05_edgeR_", c("ALL", "EPI", "PrE", "Polar_TE", "TE"), ".csv"))
  req <- c(rds_path, hubs_csv, edges_csv, gsea_csv, edger_csv)
  missing <- req[!file.exists(req)]
  if (length(missing) > 0L) {
    stop("Missing outputs of 05_de_and_enrichment.R / 06_hdwgcna.R: ", paste(missing, collapse = ", "))
  }

  suppressPackageStartupMessages(library(Seurat))
  # Load hdWGCNA namespace without attaching enrichR (enrichR:::.onAttach() pings maayanlab.cloud).
  stopifnot(requireNamespace("hdWGCNA", quietly = TRUE))
  message("Rendering hdWGCNA publication panels...")
  seurat_obj2 <- readRDS(rds_path)
  modules_tbl <- hdWGCNA::GetModules(seurat_obj2)
  mods <- if (is.factor(modules_tbl$module)) levels(modules_tbl$module) else sort(unique(as.character(modules_tbl$module)), method = "radix")
  mods <- mods[mods != "grey"]
  mod_cols <- hdwgcna_module_colours(mods)

  umap <- Seurat::Embeddings(seurat_obj2, "umap")
  cells <- data.frame(
    UMAP1 = umap[, 1],
    UMAP2 = umap[, 2],
    lineage = factor(standardize_lineage(seurat_obj2$cell_type), levels = HDWGCNA_LINEAGES),
    row.names = colnames(seurat_obj2)
  )
  stopifnot(!anyNA(cells$lineage))
  # Use unharmonized MEs because harmonized MEs regress out sample (condition).
  me <- hdWGCNA::GetMEs(seurat_obj2, harmonized = FALSE)
  hubs <- utils::read.csv(hubs_csv, stringsAsFactors = FALSE)
  hub_genes <- hubs$gene[hubs$module == HDWGCNA_HUB_MODULE]
  seurat_obj2$lineage <- cells$lineage
  hub_dot <- Seurat::DotPlot(seurat_obj2, assay = "RNA", features = hub_genes, group.by = "lineage")$data
  rm(seurat_obj2)
  invisible(gc())

  edges <- utils::read.csv(edges_csv, stringsAsFactors = FALSE)
  gsea <- utils::read.csv(gsea_csv, stringsAsFactors = FALSE)
  utils::write.csv(hub_dot, file.path(OUT_TABLES, paste0("07_hdwgcna_", HDWGCNA_HUB_MODULE, "_hubs_by_lineage.csv")),
                   row.names = FALSE)

  save_pub_panel(build_hdwgcna_lineage_umap(cells), OUT_FIGS, "fig5c_hdwgcna_lineage_umap",
                 width_in = HDWGCNA_LEFT_W, height_in = HDWGCNA_LIN_H)
  save_pub_panel(
    build_hdwgcna_me_umap(cells, me, HDWGCNA_HUB_MODULE, mod_cols[[HDWGCNA_HUB_MODULE]],
                          barheight = grid::unit(0.50, "in")),
    OUT_FIGS, paste0("fig5d_hdwgcna_", HDWGCNA_HUB_MODULE, "_me_umap"),
    width_in = HDWGCNA_TURQ_W, height_in = HDWGCNA_TURQ_H
  )
  save_pub_panel(
    build_hdwgcna_ed8b_panel(cells, me, hubs, edges, mods, mod_cols),
    OUT_FIGS, "ed8b_hdwgcna_modules",
    width_in = HDWGCNA_GRID_W, height_in = HDWGCNA_ME_H + HDWGCNA_ED8B_GAP + HDWGCNA_NET_H
  )
  save_pub_panel(build_hdwgcna_hub_panel(hubs, hub_dot, HDWGCNA_HUB_MODULE, mod_cols[[HDWGCNA_HUB_MODULE]]), OUT_FIGS,
                 paste0("fig5f_hdwgcna_", HDWGCNA_HUB_MODULE, "_hubs"),
                 width_in = HDWGCNA_HUB_W, height_in = HDWGCNA_HUB_H)
  save_pub_panel(build_hdwgcna_hub_lfc_heatmap(hubs, HDWGCNA_HUB_MODULE, mod_cols[[HDWGCNA_HUB_MODULE]]), OUT_FIGS,
                 paste0("fig5g_hdwgcna_", HDWGCNA_HUB_MODULE, "_hub_lfc"),
                 width_in = HDWGCNA_LFC_W, height_in = HDWGCNA_LFC_H)
  save_pub_panel(build_hdwgcna_module_go_panel(gsea, HDWGCNA_HUB_MODULE), OUT_FIGS,
                 paste0("ed8a_hdwgcna_", HDWGCNA_HUB_MODULE, "_go_gsea"),
                 width_in = GSEA_COMPACT_W, height_in = GSEA_COMPACT_H, dpi = 450)
  invisible(TRUE)
}

main <- function() {
  con <- init_script_log("07_comparative_figures")
  on.exit(close_script_log(con), add = TRUE)

  render_deg_group()
  render_hdwgcna_group()

  message("07_comparative_figures completed successfully.")
}

main()
