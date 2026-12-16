#!/usr/bin/env Rscript
# Publication figures for 02_postimplantation (Fig 3k-l, Extended Data Fig 6b-e).
# Emits 6 panels (png, pdf, editable pptx):
#   - fig3k_postimp_hatched_annotation_umap
#   - fig3l_postimp_hatched_refmap_umap
#   - ed6b_postimp_hatched_marker_dotplot
#   - ed6c_postimp_hatched_canonical_feature_umap
#   - ed6d_postimp_hatched_refmap_umap
#   - ed6e_postimp_uncapsuled_refmap_umap

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))
source(file.path(SCRIPT_DIR, "..", "style", "palette_and_theme.R"))
assert_no_cli_args("05_figures")

cm_to_in <- function(cm) cm / 2.54

# Shift corner UMAP arrows outward so they clear dense bottom-left cells.
shift_corner_arrows <- function(ar, df_xy, x_col = "UMAP1", y_col = "UMAP2", frac_x = 0, frac_y = 0) {
  sx <- diff(range(df_xy[[x_col]], na.rm = TRUE))
  sy <- diff(range(df_xy[[y_col]], na.rm = TRUE))
  if (!is.finite(sx) || sx <= 0) sx <- 1
  if (!is.finite(sy) || sy <= 0) sy <- 1
  dx <- frac_x * sx
  dy <- frac_y * sy
  ar$seg_df$x    <- ar$seg_df$x + dx
  ar$seg_df$xend <- ar$seg_df$xend + dx
  ar$seg_df$y    <- ar$seg_df$y + dy
  ar$seg_df$yend <- ar$seg_df$yend + dy
  ar$txt_df$x    <- ar$txt_df$x + dx
  ar$txt_df$y    <- ar$txt_df$y + dy
  ar
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggrepel)
  library(patchwork)
  library(RColorBrewer)
  library(Matrix)
})

# Canonical markers for Extended Data Fig 6c (6 lineage columns x 3 marker rows).
CANONICAL_MARKERS <- list(
  "EPI"       = c("POU5F1", "SOX2", "NANOG"),
  "Hypoblast" = c("APOA1", "COL4A1", "FN1"),
  "TE"        = c("GATA3", "LRP2", "CLDN4"),
  "CTB"       = c("TANC2", "CAV1", "FABP5"),
  "STB"       = c("CGA", "LGALS16", "ERVV-1"),
  "EVT"       = c("DIO2", "ASCL2", "HLA-G")
)

build_fig3k_annotation_umap <- function(q_df, ordered_lineages) {
  df_conf <- q_df %>%
    dplyr::filter(!is.na(lineage)) %>%
    dplyr::mutate(lineage_f = factor(lineage, levels = ordered_lineages))

  pal <- PALETTE_LINEAGE[ordered_lineages]
  stopifnot(!any(is.na(pal)))
  ar <- build_corner_arrows(df_conf, "UMAP1", "UMAP2", pad_left = 0.20, pad_bottom = 0.20)
  ar <- shift_corner_arrows(ar, df_conf, "UMAP1", "UMAP2", frac_x = -0.05, frac_y = -0.05)

  centroids <- df_conf %>%
    dplyr::group_by(lineage_f) %>%
    dplyr::summarise(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2), .groups = "drop")
  sx <- diff(range(df_conf$UMAP1, na.rm = TRUE))
  sy <- diff(range(df_conf$UMAP2, na.rm = TRUE))
  # Nudge the Hypoblast label inward so it clears the bottom-left UMAP arrows.
  centroids$nudge_x <- ifelse(as.character(centroids$lineage_f) == "Hypoblast", 0.11 * sx, 0)
  centroids$nudge_y <- ifelse(as.character(centroids$lineage_f) == "Hypoblast", 0.08 * sy, 0)

  p <- ggplot2::ggplot(df_conf, ggplot2::aes(x = UMAP1, y = UMAP2, fill = lineage_f)) +
    geom_cells() +
    ggrepel::geom_text_repel(
      data = centroids,
      ggplot2::aes(x = UMAP1, y = UMAP2, label = lineage_f),
      inherit.aes = FALSE,
      nudge_x = centroids$nudge_x,
      nudge_y = centroids$nudge_y,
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
    ggplot2::scale_fill_manual(values = pal, name = NULL) +
    ggplot2::coord_cartesian(xlim = ar$xlim, ylim = ar$ylim, expand = FALSE) +
    ggplot2::guides(fill = cell_legend()) +
    theme_umap_clean() +
    ggplot2::theme(plot.margin = ggplot2::margin(0.5, 1, 0.5, 0.5, unit = "pt"))
  add_corner_umap_arrows(p, ar)
}

# Query cells on the Zhao et al. (2025) reference UMAP, coloured and labelled by `lineage`.
build_refmap_umap <- function(ref_df, q_df, ordered_lineages) {
  df_conf <- q_df %>%
    dplyr::filter(!is.na(lineage), !is.na(ref_UMAP1), !is.na(ref_UMAP2)) %>%
    dplyr::mutate(lineage_f = factor(lineage, levels = ordered_lineages))

  pal <- PALETTE_LINEAGE[ordered_lineages]
  stopifnot(!any(is.na(pal)))
  xy_all <- dplyr::bind_rows(
    dplyr::select(ref_df, UMAP1 = UMAP_1, UMAP2 = UMAP_2),
    dplyr::select(df_conf, UMAP1 = ref_UMAP1, UMAP2 = ref_UMAP2)
  )
  ar <- build_corner_arrows(xy_all, "UMAP1", "UMAP2", pad_left = 0.14, pad_bottom = 0.14)

  centroids <- df_conf %>%
    dplyr::group_by(lineage_f) %>%
    dplyr::summarise(ref_UMAP1 = median(ref_UMAP1), ref_UMAP2 = median(ref_UMAP2), .groups = "drop")

  p <- ggplot2::ggplot() +
    geom_ref_background(ggplot2::aes(x = UMAP_1, y = UMAP_2), ref_df) +
    geom_cells(ggplot2::aes(x = ref_UMAP1, y = ref_UMAP2, fill = lineage_f), df_conf) +
    ggrepel::geom_text_repel(
      data = centroids,
      ggplot2::aes(x = ref_UMAP1, y = ref_UMAP2, label = lineage_f),
      inherit.aes = FALSE,
      size = PT_REPEL / ggplot2::.pt,
      fontface = "bold",
      family = FIG_FONT,
      color = "black",
      bg.color = "white",
      bg.r = 0.15,
      seed = 42,
      max.time = 3600
    ) +
    ggplot2::scale_fill_manual(values = pal, name = NULL) +
    ggplot2::coord_fixed(xlim = ar$xlim, ylim = ar$ylim, expand = FALSE) +
    ggplot2::guides(fill = cell_legend()) +
    theme_umap_clean() +
    theme_inset_legend()
  add_corner_umap_arrows(p, ar)
}

# Genes run down the rows (in marker-block order, first block at the top) and lineages across the
# columns, so the panel fits a tall, narrow slot.
build_ed6b_dotplot <- function(dot_df, ordered_lineages) {
  gene_levels <- dot_df %>%
    dplyr::distinct(gene, gene_order) %>%
    dplyr::arrange(gene_order) %>%
    dplyr::pull(gene)

  dot_df$gene_f <- factor(dot_df$gene, levels = rev(gene_levels))
  dot_df$ct_f   <- factor(dot_df$cell_type, levels = ordered_lineages)

  ggplot2::ggplot(dot_df, ggplot2::aes(x = ct_f, y = gene_f)) +
    ggplot2::geom_point(
      ggplot2::aes(size = pct_expr, fill = scaled_expr),
      shape = 21, color = "grey25", stroke = 0.25
    ) +
    ggplot2::scale_fill_gradientn(
      colors = RColorBrewer::brewer.pal(9, "Reds"),
      limits = c(0, 1),
      breaks = c(0.0, 0.5, 1.0),
      name = "Mean expression\nin group"
    ) +
    ggplot2::scale_size_area(
      max_size = 2.7,
      limits = c(0, 100),
      breaks = c(20, 60, 100),
      name = "Fraction of cells\nin group (%)"
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_colorbar(
        order = 1,
        direction = "horizontal",
        title.position = "top",
        title.hjust = 0.5,
        barwidth = grid::unit(0.42, "in"),
        barheight = grid::unit(0.065, "in"),
        frame.colour = "black",
        frame.linewidth = 0.35,
        ticks.colour = "black",
        ticks.linewidth = 0.3
      ),
      size = ggplot2::guide_legend(
        order = 2,
        direction = "horizontal",
        title.position = "top",
        title.hjust = 0.5,
        label.position = "bottom",
        keywidth = grid::unit(0.11, "in"),
        keyheight = grid::unit(0.11, "in"),
        override.aes = list(fill = "grey45", color = "grey25")
      )
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      panel.grid        = ggplot2::element_blank(),
      panel.border      = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.45),
      axis.ticks        = ggplot2::element_line(linewidth = 0.3),
      axis.ticks.length = grid::unit(1.8, "pt"),
      axis.text.x       = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, color = "black"),
      axis.text.y       = ggplot2::element_text(color = "black"),
      legend.position   = "bottom",
      legend.box        = "horizontal",
      legend.box.just   = "top",
      legend.spacing.x  = grid::unit(0.12, "cm"),
      legend.box.spacing = grid::unit(2, "pt"),
      legend.margin     = ggplot2::margin(0, 0, 0, 0, unit = "pt"),
      legend.box.margin = ggplot2::margin(1, 0, 0, 0, unit = "pt"),
      legend.title      = ggplot2::element_text(color = "black", lineheight = 0.90),
      legend.text       = ggplot2::element_text(color = "black"),
      legend.key        = ggplot2::element_blank(),
      plot.background   = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background  = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin       = ggplot2::margin(2, 3, 1.5, 2, unit = "pt")
    )
}

# 6x3 grid of canonical marker UMAPs (lineage headers across top, high-expressing cells plotted last).
build_ed6c_canonical_grid <- function(q_df, soup_log_mat) {
  rn <- rownames(soup_log_mat)
  lineages <- names(CANONICAL_MARKERS)
  umap_ratio <- 1.05 * (diff(range(q_df$UMAP1, na.rm = TRUE)) /
                        diff(range(q_df$UMAP2, na.rm = TRUE)))
  all_plots <- list()

  for (lineage in lineages) {
    lbl_plot <- ggplot2::ggplot() +
      ggplot2::annotate(
        "text", x = 0.5, y = 0.5, label = lineage, angle = 0,
        size = PT_AXIS_TITLE / ggplot2::.pt, family = FIG_FONT, color = "#222222"
      ) +
      ggplot2::theme_void() +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
        plot.margin     = ggplot2::margin(0, 0, 0, 0, unit = "pt")
      )
    all_plots[[length(all_plots) + 1L]] <- lbl_plot
  }

  grid_genes <- unlist(lapply(CANONICAL_MARKERS, `[`, 1:3), use.names = FALSE)
  absent <- setdiff(grid_genes, rn)
  if (length(absent) > 0L) {
    stop("Canonical marker gene(s) missing from the expression matrix: ",
         paste(absent, collapse = ", "), call. = FALSE)
  }

  for (r_idx in 1:3) {
    for (lineage in lineages) {
      gene <- CANONICAL_MARKERS[[lineage]][r_idx]
      vals <- as.numeric(soup_log_mat[gene, q_df$barcode])
      df_g <- data.frame(UMAP1 = q_df$UMAP1, UMAP2 = q_df$UMAP2, expr = vals)
      df_g <- df_g[order(df_g$expr), ]
      vmax <- max(max(df_g$expr, na.rm = TRUE), 1e-4)

      p <- ggplot2::ggplot(df_g, ggplot2::aes(x = UMAP1, y = UMAP2, fill = expr)) +
        geom_cells() +
        ggplot2::scale_fill_gradientn(
          colors = RColorBrewer::brewer.pal(9, "Reds"),
          limits = c(0, vmax),
          breaks = c(0, vmax),
          labels = c("0", sprintf("%.1f", vmax)),
          name = NULL
        ) +
        ggplot2::coord_fixed(ratio = umap_ratio) +
        ggplot2::labs(title = gene) +
        ggplot2::guides(fill = ggplot2::guide_colorbar(
          direction = "horizontal",
          barwidth = grid::unit(0.50, "in"),
          barheight = grid::unit(0.045, "in"),
          frame.colour = "black",
          frame.linewidth = 0.25,
          ticks.colour = "black",
          ticks.linewidth = 0.25
        )) +
        ggplot2::theme_void(base_family = FIG_FONT) +
        theme_pub_text(axes = FALSE) +
        ggplot2::theme(
          plot.title        = ggplot2::element_text(hjust = 0.5, size = PT_STRIP, color = "black", margin = ggplot2::margin(b = 1)),
          legend.position   = "bottom",
          legend.text       = ggplot2::element_text(color = "black"),
          legend.margin     = ggplot2::margin(1, 0, 0, 0, unit = "pt"),
          legend.box.margin = ggplot2::margin(0, 0, 0, 0, unit = "pt"),
          plot.background   = ggplot2::element_rect(fill = "transparent", color = NA),
          plot.margin       = ggplot2::margin(1.5, 2, 1.5, 1, unit = "pt")
        )
      all_plots[[length(all_plots) + 1L]] <- p
    }
  }

  patchwork::wrap_plots(all_plots, ncol = length(lineages), heights = c(0.14, 1, 1, 1)) &
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "transparent", color = NA))
}

main <- function() {
  con <- init_script_log("05_figures")
  on.exit(close_script_log(con), add = TRUE)

  pdata <- readRDS(file.path(OUT_OBJECTS, "03_postimp_plot_data.rds"))

  manual_csv <- file.path(OUT_TABLES, "04_per_cell_manual_annotation.csv")
  evt_dotplot_csv <- file.path(OUT_TABLES, "04_lineage_with_evt_marker_dotplot.csv")
  if (!all(file.exists(c(manual_csv, evt_dotplot_csv)))) {
    stop("Missing manual annotation tables; run 04_manual_annotation.R first.")
  }
  manual_df <- utils::read.csv(manual_csv, stringsAsFactors = FALSE)

  hatched_df <- pdata$cluster_query_df
  hatched_df$lineage <- manual_df$lineage_with_evt[match(hatched_df$barcode, manual_df$barcode)]
  if (!identical(is.na(hatched_df$lineage), is.na(hatched_df$lineage_confident))) {
    stop("lineage_with_evt from 04_manual_annotation.R does not cover the same cells as the confident calls from 03_reference_mapping.R.")
  }
  hatched_lineages <- order_lineages(hatched_df$lineage)

  uncap_pdata_path <- file.path(OUT_ROOT, "02_postimplantation", "uncapsuled", "objects", "03_postimp_plot_data.rds")
  if (!file.exists(uncap_pdata_path)) {
    stop(
      "Missing Uncapsuled reference-mapping plot data required for ed6e_postimp_uncapsuled_refmap_umap: ",
      uncap_pdata_path,
      ". Run 02_postimplantation scripts 01-03 for Uncapsuled into ", OUT_ROOT, " first."
    )
  }

  p_k <- build_fig3k_annotation_umap(hatched_df, hatched_lineages)
  save_pub_panel(p_k, OUT_FIGS, "fig3k_postimp_hatched_annotation_umap", width_in = cm_to_in(5.13), height_in = cm_to_in(5.23))

  p_l <- build_refmap_umap(pdata$ref_df, hatched_df, hatched_lineages)
  save_pub_panel(p_l, OUT_FIGS, "fig3l_postimp_hatched_refmap_umap", width_in = cm_to_in(5.77), height_in = cm_to_in(5.59))

  # Extended Data Fig 6d: reference-mapping calls without the manual EVT overlay.
  hatched_ref_df <- dplyr::mutate(pdata$cluster_query_df, lineage = lineage_confident)
  p_ed6d <- build_refmap_umap(pdata$ref_df, hatched_ref_df, pdata$ordered_lineages)
  save_pub_panel(p_ed6d, OUT_FIGS, "ed6d_postimp_hatched_refmap_umap", width_in = cm_to_in(5.82), height_in = cm_to_in(5.56))

  evt_dotplot_df <- utils::read.csv(evt_dotplot_csv, stringsAsFactors = FALSE)
  p_ed6b <- build_ed6b_dotplot(evt_dotplot_df, hatched_lineages)
  save_pub_panel(p_ed6b, OUT_FIGS, "ed6b_postimp_hatched_marker_dotplot", width_in = cm_to_in(4.62), height_in = cm_to_in(11.02))

  p_ed6c <- build_ed6c_canonical_grid(pdata$cluster_query_df, pdata$soup_log_mat)
  save_pub_panel(p_ed6c, OUT_FIGS, "ed6c_postimp_hatched_canonical_feature_umap", width_in = cm_to_in(14.63), height_in = cm_to_in(10.65))

  uncap_pdata <- readRDS(uncap_pdata_path)
  uncap_df <- dplyr::mutate(uncap_pdata$cluster_query_df, lineage = lineage_confident)

  # Same size as ed6e_preimp_uncapsuled_refmap_umap, so both maps share one scale.
  p_u <- build_refmap_umap(uncap_pdata$ref_df, uncap_df, uncap_pdata$ordered_lineages)
  save_pub_panel(p_u, OUT_FIGS, "ed6e_postimp_uncapsuled_refmap_umap", width_in = cm_to_in(6.22), height_in = cm_to_in(5.97))

  message("05_figures completed successfully (6 panels written).")
}

main()
