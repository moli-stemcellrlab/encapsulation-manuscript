#!/usr/bin/env Rscript
# Publication figures for 01_preimplantation (Fig 3d-e, Extended Data Fig 5c-f, Extended Data Fig 6e).
# Emits the 7 panel stems (.png, .pdf, editable .pptx):
#   - fig3d_preimp_hatched_annotation_umap
#   - fig3e_preimp_hatched_refmap_umap
#   - ed5c_preimp_hatched_marker_dotplot
#   - ed5d_preimp_hatched_canonical_feature_umap
#   - ed5e_preimp_integration_by_dataset
#   - ed5f_preimp_integration_by_celltype
#   - ed6e_preimp_uncapsuled_refmap_umap

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))
source(file.path(SCRIPT_DIR, "..", "style", "palette_and_theme.R"))

cm_to_in <- function(cm) cm / 2.54

suppressPackageStartupMessages({
  library(dplyr)
  library(ggrepel)
  library(patchwork)
  library(RColorBrewer)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
})

CANONICAL_MARKER_ROWS <- list(
  "EPI"      = c("NANOG", "SOX2", "POU5F1"),
  "TE"       = c("GATA3", "CDX2", "CLDN4"),
  "PrE"      = c("SOX17", "GATA4", "COL4A1"),
  "Polar TE" = c("GCM1", "OVOL1", "CGA")
)

DATASET_DISPLAY_MAP <- c(
  "GSE177689"   = "Kagawa et al. 2022",
  "E-MTAB-3929" = "Petropoulos et al. 2016",
  "uncapsuled"  = "Aggrewell blastoid",
  "capsuled"    = "Blastoid capsules"
)

build_fig3d_annotation_umap <- function(sce_cap) {
  emb <- SingleCellExperiment::reducedDim(sce_cap, "X_umap")
  ct  <- standardize_lineage(SummarizedExperiment::colData(sce_cap)$cell_type)
  df_u <- data.frame(
    UMAP1 = as.numeric(emb[, 1]),
    UMAP2 = as.numeric(emb[, 2]),
    cell_type = factor(ct, levels = c("EPI", "Polar TE", "PrE", "TE")),
    stringsAsFactors = FALSE
  )
  # Order points so smaller lineages render on top of TE.
  df_u$draw_ord <- match(as.character(df_u$cell_type), c("TE", "EPI", "PrE", "Polar TE"))
  df_u <- df_u[order(df_u$draw_ord), ]

  ar <- build_corner_arrows(df_u, "UMAP1", "UMAP2", pad_left = 0.14, pad_bottom = 0.14)
  pal <- PALETTE_LINEAGE[c("EPI", "Polar TE", "PrE", "TE")]

  centroids <- df_u %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2), .groups = "drop")

  p <- ggplot2::ggplot(df_u, ggplot2::aes(x = UMAP1, y = UMAP2, fill = cell_type)) +
    geom_cells() +
    ggrepel::geom_text_repel(
      data = centroids,
      ggplot2::aes(x = UMAP1, y = UMAP2, label = cell_type),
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
    ggplot2::scale_fill_manual(values = pal, name = NULL) +
    ggplot2::coord_cartesian(xlim = ar$xlim, ylim = ar$ylim, expand = FALSE) +
    ggplot2::guides(fill = cell_legend()) +
    theme_umap_clean() +
    ggplot2::theme(plot.margin = ggplot2::margin(0.5, 1, 0.5, 0.5, unit = "pt"))
  add_corner_umap_arrows(p, ar, arrow_lw = 0.32, arrow_len_cm = 0.07)
}

# Confidently mapped cells of one sample on the Zhao et al. (2025) reference UMAP, each lineage
# labelled at its median position.
build_refmap_umap <- function(proj_obj) {
  ref_df <- proj_obj$ref_df
  q_df <- proj_obj$query_df %>%
    dplyr::filter(!is.na(pred_lineage_confident), !is.na(UMAP_1), !is.na(UMAP_2)) %>%
    dplyr::mutate(pred_lineage_display = standardize_lineage(pred_lineage_confident))

  preferred_order <- c("EPI", "PrE", "TE", "ICM", "CTB", "STB", "EVT", "Amnion")
  present <- unique(q_df$pred_lineage_display)
  lvls <- c(intersect(preferred_order, present), sort(setdiff(present, preferred_order), method = "radix"))
  q_df$pred_lineage_display <- factor(q_df$pred_lineage_display, levels = lvls)
  pal <- PALETTE_LINEAGE[lvls]
  stopifnot(!any(is.na(pal)))

  xy_all <- dplyr::bind_rows(
    dplyr::select(ref_df, UMAP1 = UMAP_1, UMAP2 = UMAP_2),
    dplyr::select(q_df, UMAP1 = UMAP_1, UMAP2 = UMAP_2)
  )
  ar <- build_corner_arrows(xy_all, "UMAP1", "UMAP2", pad_left = 0.14, pad_bottom = 0.14)

  centroids <- q_df %>%
    dplyr::group_by(pred_lineage_display) %>%
    dplyr::summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

  p <- ggplot2::ggplot() +
    geom_ref_background(ggplot2::aes(x = UMAP_1, y = UMAP_2), ref_df) +
    geom_cells(ggplot2::aes(x = UMAP_1, y = UMAP_2, fill = pred_lineage_display), q_df) +
    ggrepel::geom_text_repel(
      data = centroids,
      ggplot2::aes(x = UMAP_1, y = UMAP_2, label = pred_lineage_display),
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
    ggplot2::scale_fill_manual(values = pal, breaks = lvls, drop = FALSE, name = NULL) +
    ggplot2::coord_fixed(xlim = ar$xlim, ylim = ar$ylim, expand = FALSE) +
    ggplot2::guides(fill = cell_legend()) +
    theme_umap_clean() +
    theme_inset_legend()
  add_corner_umap_arrows(p, ar)
}

build_ed5c_dotplot <- function(dot_csv_path) {
  dot_df <- utils::read.csv(dot_csv_path, stringsAsFactors = FALSE)
  gene_levels <- dot_df %>%
    dplyr::distinct(gene, gene_order) %>%
    dplyr::arrange(gene_order) %>%
    dplyr::pull(gene)

  dot_df$gene_f <- factor(dot_df$gene, levels = gene_levels)
  dot_df$ct_f   <- factor(dot_df$cell_type, levels = c("Polar TE", "TE", "PrE", "EPI"))

  ggplot2::ggplot(dot_df, ggplot2::aes(x = gene_f, y = ct_f)) +
    ggplot2::geom_point(
      ggplot2::aes(size = pct_expr, fill = scaled_expr),
      shape = 21, color = "grey25", stroke = 0.25
    ) +
    ggplot2::scale_fill_gradientn(
      colors = RColorBrewer::brewer.pal(9, "Reds"),
      limits = c(0, 1),
      breaks = c(0.0, 0.5, 1.0),
      name = "Mean expression in group"
    ) +
    ggplot2::scale_size_area(
      max_size = 3.0,
      limits = c(0, 100),
      breaks = c(20, 40, 60, 80, 100),
      name = "Fraction of cells in group (%)"
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_colorbar(
        order = 1,
        direction = "horizontal",
        title.position = "top",
        title.hjust = 0.5,
        barwidth = grid::unit(0.60, "in"),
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
      legend.position   = "top",
      legend.box        = "horizontal",
      legend.box.just   = "center",
      legend.spacing.x  = grid::unit(0.35, "cm"),
      legend.margin     = ggplot2::margin(0, 0, 1, 0, unit = "pt"),
      legend.box.margin = ggplot2::margin(0, 0, 1, 0, unit = "pt"),
      legend.title      = ggplot2::element_text(color = "black", lineheight = 0.90),
      legend.text       = ggplot2::element_text(color = "black"),
      legend.key        = ggplot2::element_blank(),
      plot.background   = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background  = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin       = ggplot2::margin(1.5, 3, 1.5, 4, unit = "pt")
    )
}

build_ed5d_canonical_grid <- function(sce_cap) {
  emb      <- SingleCellExperiment::reducedDim(sce_cap, "X_umap")
  umap1    <- as.numeric(emb[, 1])
  umap2    <- as.numeric(emb[, 2])
  expr_mat <- SummarizedExperiment::assay(sce_cap, "log1p_norm")
  rn       <- rownames(expr_mat)
  # Slight horizontal scaling so UMAP tiles fit cleanly in the 4x3 grid.
  umap_ratio <- 0.96 * (diff(range(umap1, na.rm = TRUE)) / diff(range(umap2, na.rm = TRUE)))

  absent <- setdiff(unlist(CANONICAL_MARKER_ROWS), rn)
  if (length(absent) > 0L) stop("Marker genes missing from the expression matrix: ", paste(absent, collapse = ", "))
  row_plots <- list()
  for (lineage in names(CANONICAL_MARKER_ROWS)) {
    lbl_plot <- ggplot2::ggplot() +
      ggplot2::annotate(
        "text", x = 0.5, y = 0.5, label = lineage, angle = 90,
        size = PT_AXIS_TITLE / ggplot2::.pt, family = FIG_FONT, color = "#222222"
      ) +
      ggplot2::theme_void() +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = "transparent", color = NA))
    row_plots[[length(row_plots) + 1L]] <- lbl_plot

    for (gene in CANONICAL_MARKER_ROWS[[lineage]]) {
      vals <- as.numeric(expr_mat[gene, ])
      df_g <- data.frame(UMAP1 = umap1, UMAP2 = umap2, expr = vals)
      df_g <- df_g[order(df_g$expr), ]
      vmax <- max(df_g$expr, 1e-4, na.rm = TRUE)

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
          barwidth = grid::unit(0.045, "in"),
          barheight = grid::unit(0.36, "in"),
          frame.colour = "black",
          frame.linewidth = 0.25,
          ticks.colour = "black",
          ticks.linewidth = 0.25
        )) +
        ggplot2::theme_void(base_family = FIG_FONT) +
        theme_pub_text(axes = FALSE) +
        ggplot2::theme(
          plot.title    = ggplot2::element_text(hjust = 0.5, size = PT_STRIP, color = "black", margin = ggplot2::margin(b = 1)),
          legend.text   = ggplot2::element_text(color = "black"),
          legend.margin = ggplot2::margin(0, 0, 0, 1, unit = "pt"),
          legend.box.margin = ggplot2::margin(0, 0, 0, 0, unit = "pt"),
          plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
          plot.margin   = ggplot2::margin(1, 1.5, 1, 0.5, unit = "pt")
        )
      row_plots[[length(row_plots) + 1L]] <- p
    }
  }

  patchwork::wrap_plots(row_plots, ncol = 4, widths = c(0.16, 1, 1, 1)) &
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "transparent", color = NA))
}

load_integration_df <- function(mnn_h5ad_path) {
  sce_mnn <- read_h5ad_rhdf5(mnn_h5ad_path, layers = character(0), obsm = c("X_umap"))
  emb <- SingleCellExperiment::reducedDim(sce_mnn, "X_umap")
  cd <- as.data.frame(SummarizedExperiment::colData(sce_mnn))

  smp <- as.character(cd$samples)
  mct <- trimws(as.character(cd$manual_celltype))
  ct_day <- trimws(as.character(cd$cell_type))

  # Exclude low-UMI (< 200 counts) GSE177689 cells labelled Unknown by 02_integration.py.
  keep <- !((smp == "GSE177689") & (mct == "Unknown"))
  df_pub <- data.frame(
    UMAP1 = as.numeric(emb[keep, 1]),
    UMAP2 = as.numeric(emb[keep, 2]),
    dataset_raw = unname(DATASET_DISPLAY_MAP[smp[keep]]),
    lineage_display = ifelse(
      smp[keep] == "E-MTAB-3929",
      paste0("Human embryo ", ct_day[keep]),
      standardize_lineage(mct[keep])
    ),
    stringsAsFactors = FALSE
  )
  df_pub$dataset_raw <- factor(df_pub$dataset_raw, levels = names(PALETTE_INTEGRATION_DATASET))
  df_pub$lineage_display <- factor(
    df_pub$lineage_display,
    levels = INTEGRATION_LINEAGE_ORDER[INTEGRATION_LINEAGE_ORDER %in% unique(df_pub$lineage_display)]
  )
  df_pub
}

build_ed5ef_integration <- function(df_int) {
  # Shuffle cell draw order to avoid systematic overplotting; extra right padding leaves room for the inset legend.
  set.seed(0)
  df_shuf <- df_int[sample(nrow(df_int)), , drop = FALSE]
  ar_e <- build_corner_arrows(df_int, "UMAP1", "UMAP2", pad_left = 0.14, pad_bottom = 0.14, pad_right = 0.22, pad_top = 0.05)
  ar_f <- build_corner_arrows(df_int, "UMAP1", "UMAP2", pad_left = 0.14, pad_bottom = 0.14, pad_right = 0.34, pad_top = 0.05)

  make_panel <- function(color_col, pal_vals, ar_obj) {
    p <- ggplot2::ggplot(df_shuf, ggplot2::aes(x = UMAP1, y = UMAP2, fill = .data[[color_col]])) +
      geom_cells() +
      ggplot2::scale_fill_manual(values = pal_vals, name = NULL) +
      ggplot2::coord_fixed(xlim = ar_obj$xlim, ylim = ar_obj$ylim, expand = FALSE) +
      ggplot2::guides(fill = cell_legend()) +
      theme_umap_clean() +
      ggplot2::theme(
        legend.position        = "inside",
        legend.position.inside = c(0.99, 0.02),
        legend.justification   = c(1, 0),
        legend.background      = ggplot2::element_rect(fill = scales::alpha("white", 0.82), color = NA),
        legend.key.size        = grid::unit(0.15, "cm"),
        legend.spacing.y       = grid::unit(0.02, "cm"),
        legend.margin          = ggplot2::margin(1, 2, 1, 2, unit = "pt")
      )
    add_corner_umap_arrows(p, ar_obj, arrow_lw = 0.30, arrow_len_cm = 0.065)
  }

  list(
    by_dataset = make_panel("dataset_raw", PALETTE_INTEGRATION_DATASET, ar_e),
    by_celltype = make_panel("lineage_display", PALETTE_INTEGRATION_LINEAGE, ar_f)
  )
}

main <- function() {
  con <- init_script_log("04_figures")
  on.exit(close_script_log(con), add = TRUE)

  message("Loading Preimplantation Hatched object (01_preprocessing.py)...")
  sce_cap <- read_h5ad_rhdf5(
    file.path(OUT_OBJECTS, "01_adata_cap_annotated.h5ad"),
    layers = c("log1p_norm"),
    obsm = c("X_umap")
  )

  p_fig3d <- build_fig3d_annotation_umap(sce_cap)
  save_pub_panel(p_fig3d, OUT_FIGS, "fig3d_preimp_hatched_annotation_umap", width_in = cm_to_in(5.23), height_in = cm_to_in(4.34))

  p_ed5c <- build_ed5c_dotplot(file.path(OUT_TABLES, "03_cap_top6_markers_dotplot.csv"))
  save_pub_panel(p_ed5c, OUT_FIGS, "ed5c_preimp_hatched_marker_dotplot", width_in = cm_to_in(10.2), height_in = cm_to_in(3.3))

  p_ed5d <- build_ed5d_canonical_grid(sce_cap)
  save_pub_panel(p_ed5d, OUT_FIGS, "ed5d_preimp_hatched_canonical_feature_umap", width_in = cm_to_in(8.26), height_in = cm_to_in(10.11))
  rm(sce_cap)
  gc()

  message("Loading Preimplantation Zhao projections...")
  proj_cap <- readRDS(file.path(OUT_OBJECTS, "03_zhao_projection_cap.rds"))
  p_fig3e <- build_refmap_umap(proj_cap)
  save_pub_panel(p_fig3e, OUT_FIGS, "fig3e_preimp_hatched_refmap_umap", width_in = cm_to_in(6.22), height_in = cm_to_in(5.97))
  rm(proj_cap)

  proj_uncap <- readRDS(file.path(OUT_OBJECTS, "03_zhao_projection_uncap.rds"))
  p_uncap <- build_refmap_umap(proj_uncap)
  save_pub_panel(p_uncap, OUT_FIGS, "ed6e_preimp_uncapsuled_refmap_umap", width_in = cm_to_in(6.22), height_in = cm_to_in(5.97))
  rm(proj_uncap)

  message("Loading 4-dataset MNN integration object...")
  df_int <- load_integration_df(file.path(OUT_OBJECTS, "02_integration_4datasets_mnn.h5ad"))
  int_panels <- build_ed5ef_integration(df_int)
  save_pub_panel(int_panels$by_dataset,  OUT_FIGS, "ed5e_preimp_integration_by_dataset",  width_in = cm_to_in(5.06), height_in = cm_to_in(5.3))
  save_pub_panel(int_panels$by_celltype, OUT_FIGS, "ed5f_preimp_integration_by_celltype", width_in = cm_to_in(5.57), height_in = cm_to_in(5.36))

  message("04_figures completed successfully (7 panels written).")
}

main()
