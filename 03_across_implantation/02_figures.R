#!/usr/bin/env Rscript
# Trajectory figures coloured by cell type and by dataset (fig3m / fig3n for
# hatched, ed6f / ed6g for both).
# Reads cds_object.rds via S4 attributes so this script runs without monocle3 installed.
# Usage: Rscript --vanilla 02_figures.R --variant <hatched|both>
# Emits two panels (.png, .pdf, editable .pptx).

source(local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  sdir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  file.path(sdir, "helpers.R")
}))
source(file.path(SCRIPT_DIR, "..", "style", "palette_and_theme.R"))
configure_across_variant(parse_across_variant_arg())

suppressPackageStartupMessages({
  library(ggrepel)
  library(igraph)
  library(patchwork)
})

# Inner plot area dimensions (in) shared by both side-by-side trajectory panels.
TRAJ_PANEL_W <- 2.46
TRAJ_PANEL_H <- 3.78

QUERY_BATCH_CANDIDATES <- names(PALETTE_ACROSS_QUERY)

# All reference embryos share one grey ring layer and one legend entry.
REF_LEGEND_LABEL <- "Zhao et al., 2025"
REF_RING_COLOUR  <- "grey50"

CELL_TYPE_ORDER <- c(
  "Zygote", "2-4 cell", "8 cell", "Morula", "Prelineage",
  "ICM", "EPI.PrE.INT", "EPI", "PrE/Hypoblast",
  "TE", "Polar TE", "CTB", "STB", "EVT",
  "Amnion", "Mesoderm", "AdvMes"
)

# Hand-tuned label offsets (UMAP units) for the by-dataset panel.
DATASET_LABEL_NUDGE <- list(
  "Preimplantation Hatched"     = c(-2.2,  2.8),
  "Preimplantation Uncapsuled"  = c( 1.6,  3.2),
  "Postimplantation Uncapsuled" = c( 3.2,  0.6),
  "Postimplantation Hatched"    = c(-0.8, -1.2)
)

# Extract UMAP coordinates and cell metadata from the Monocle3 CDS S4 slots.
extract_cell_df <- function(cds_obj) {
  icd    <- attr(cds_obj, "int_colData")
  coords <- icd$reducedDims[["UMAP"]]
  cd     <- attr(cds_obj, "colData")

  df <- data.frame(
    dim1 = as.numeric(coords[, 1]),
    dim2 = as.numeric(coords[, 2]),
    row.names = rownames(coords),
    stringsAsFactors = FALSE
  )
  df$batch <- as.character(cd$batch)
  is_ref <- !df$batch %in% QUERY_BATCH_CANDIDATES
  df$dataset <- ifelse(is_ref, "Reference", "Query")
  df$cell_type <- standardize_lineage(cd$cell_type)
  df
}

# Extract the Monocle3 principal-graph MST edges in UMAP space.
extract_graph_df <- function(cds_obj) {
  pga <- attr(cds_obj, "principal_graph_aux")[["UMAP"]]
  pg  <- attr(cds_obj, "principal_graph")[["UMAP"]]

  vertices <- as.data.frame(t(pga$dp_mst)[, 1:2])
  colnames(vertices) <- c("x", "y")
  edges <- igraph::as_edgelist(pg)

  data.frame(
    x    = vertices[edges[, 1], "x"],
    y    = vertices[edges[, 1], "y"],
    xend = vertices[edges[, 2], "x"],
    yend = vertices[edges[, 2], "y"]
  )
}

# Offset (UMAP units) past the root tip because Zygote and 2-4 cell share one anchor and ggrepel may put either first.
ROOT_LABEL_NUDGE <- 2.5

# Root vertex of the principal graph and the unit vector pointing out of the tip along its edge.
extract_root_tip <- function(cds_obj) {
  pga <- attr(cds_obj, "principal_graph_aux")[["UMAP"]]
  pg  <- attr(cds_obj, "principal_graph")[["UMAP"]]
  vertices <- t(pga$dp_mst)[, 1:2]
  root <- pga$root_pr_nodes[1]
  nb <- igraph::neighbors(pg, root)$name
  if (length(nb) != 1L) stop("Root vertex ", root, " is not a tip of the principal graph (", length(nb), " neighbours).")
  out <- vertices[root, ] - vertices[nb, ]
  list(xy = vertices[root, ], direction = out / sqrt(sum(out^2)))
}

# Place each group label at its 2D density peak (or mean when < 20 cells).
label_df <- function(df, group_col, groups) {
  centres <- lapply(groups, function(g) {
    d <- df[df[[group_col]] == g, , drop = FALSE]
    if (nrow(d) < 20L) {
      return(data.frame(dim1 = mean(d$dim1), dim2 = mean(d$dim2), label = g, stringsAsFactors = FALSE))
    }
    dens <- MASS::kde2d(d$dim1, d$dim2, n = 100)
    peak <- which(dens$z == max(dens$z), arr.ind = TRUE)[1, ]
    data.frame(dim1 = dens$x[peak[["row"]]], dim2 = dens$y[peak[["col"]]], label = g, stringsAsFactors = FALSE)
  })
  do.call(rbind, centres)
}

label_nudges <- function(labels, nudges) {
  out <- matrix(0, nrow = length(labels), ncol = 2)
  for (i in seq_along(labels)) {
    v <- nudges[[as.character(labels[i])]]
    if (!is.null(v)) out[i, ] <- v
  }
  out
}

# White halo underneath dark edges keeps the trajectory visible over dense cells.
trajectory_layers <- function(edges) {
  list(
    ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
      linewidth = 0.72, colour = scales::alpha("white", 0.70),
      lineend = "round", na.rm = TRUE, inherit.aes = FALSE
    ),
    ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
      linewidth = 0.30, colour = "grey15",
      lineend = "round", na.rm = TRUE, inherit.aes = FALSE
    )
  )
}

trajectory_theme <- function() {
  ggplot2::theme_bw(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      panel.grid            = ggplot2::element_blank(),
      panel.border          = ggplot2::element_blank(),
      axis.ticks            = ggplot2::element_blank(),
      axis.title            = ggplot2::element_blank(),
      axis.text             = ggplot2::element_blank(),
      legend.position       = "bottom",
      legend.justification  = "left",
      legend.box            = "vertical",
      legend.box.just       = "left",
      legend.title.position = "top",
      legend.key            = ggplot2::element_blank(),
      legend.key.height     = grid::unit(7.4, "pt"),
      legend.key.width      = grid::unit(8.0, "pt"),
      legend.background     = ggplot2::element_blank(),
      legend.title          = ggplot2::element_text(size = PT_LEGEND_TTL, colour = "black",
                                                    margin = ggplot2::margin(b = 2)),
      legend.text           = ggplot2::element_text(size = PT_LEGEND_TXT, colour = "black"),
      legend.spacing.x      = grid::unit(2, "pt"),
      legend.spacing.y      = grid::unit(3, "pt"),
      legend.margin         = ggplot2::margin(0, 0, 0, 0, unit = "pt"),
      legend.box.margin     = ggplot2::margin(0, 0, 0, 1, unit = "pt"),
      legend.box.spacing    = grid::unit(4, "pt"),
      plot.background       = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background      = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin           = ggplot2::margin(2, 2, 2, 2, unit = "pt")
    )
}

# Compute axis limits and aspect-corrected corner UMAP arrows from cell coordinates.
trajectory_arrows <- function(query_cells, ref_cells) {
  xy <- data.frame(x = c(query_cells$dim1, ref_cells$dim1), y = c(query_cells$dim2, ref_cells$dim2))
  ar <- build_corner_arrows(xy, "x", "y", pad_left = 0.12, pad_bottom = 0.10, pad_right = 0.13, pad_top = 0.13)
  # Rescale the vertical arrow and label offset so both arrows have equal physical length on the tall panel.
  y_per_x <- (diff(ar$ylim) / TRAJ_PANEL_H) / (diff(ar$xlim) / TRAJ_PANEL_W)
  ox <- ar$seg_df$x[1]
  oy <- ar$seg_df$y[1]
  dy <- (ar$seg_df$xend[1] - ox) * y_per_x
  ar$seg_df$yend[2] <- oy + dy
  ar$txt_df$y <- c(oy - (ox - ar$txt_df$x[2]) * y_per_x, oy + dy / 2)
  ar
}

# Unlabelled obstacle points along corner arrows so ggrepel avoids overlapping them.
arrow_obstacles <- function(ar, n = 12) {
  seg <- ar$seg_df
  txt <- ar$txt_df
  along_x <- seq(seg$x[1], seg$xend[1], length.out = n)
  along_y <- seq(seg$y[2], seg$yend[2], length.out = n)
  data.frame(
    dim1  = c(along_x, along_x, rep(seg$x[2], n), rep(txt$x[2], n)),
    dim2  = c(rep(seg$y[1], n), rep(txt$y[1], n), along_y, along_y),
    label = "",
    stringsAsFactors = FALSE
  )
}

# Lock the plot area to TRAJ_PANEL_W x TRAJ_PANEL_H and measure full figure size (including legend).
fix_trajectory_panel <- function(p) {
  fixed <- patchwork::wrap_plots(p) +
    patchwork::plot_layout(widths = grid::unit(TRAJ_PANEL_W, "in"), heights = grid::unit(TRAJ_PANEL_H, "in"))
  # Measure on a 300 dpi ragg device: ggplot2 caches font metrics per device name, so another resolution shifts later PNG exports.
  tmp <- tempfile(fileext = ".png")
  ragg::agg_png(tmp, width = 10, height = 10, units = "in", res = 300)
  on.exit({
    invisible(grDevices::dev.off())
    unlink(tmp)
  }, add = TRUE)
  g <- patchwork::patchworkGrob(fixed)
  list(
    plot      = fixed,
    width_in  = sum(grid::convertWidth(g$widths, "in", valueOnly = TRUE)),
    height_in = sum(grid::convertHeight(g$heights, "in", valueOnly = TRUE))
  )
}

# Reference cells as open grey rings, with a one-entry "Reference" key.
reference_layers <- function(ref_cells) {
  list(
    ggrastr::rasterise(
      ggplot2::geom_point(
        data = ref_cells,
        ggplot2::aes(dim1, dim2, shape = "ref"),
        fill = NA, colour = REF_RING_COLOUR,
        size = 0.45, stroke = 0.22
      ),
      dpi = RASTER_DPI
    ),
    ggplot2::scale_shape_manual(
      name = "Reference", values = c(ref = 21), labels = REF_LEGEND_LABEL,
      guide = ggplot2::guide_legend(order = 2, override.aes = list(size = 1.5, stroke = 0.40, colour = REF_RING_COLOUR, fill = NA))
    )
  )
}

build_trajectory_panel <- function(query_cells, ref_cells, edges, ar, mapping,
                                   fill_values, fill_breaks, legend_ncol,
                                   anchors, label_alpha, box_padding,
                                   point_padding, force, force_pull,
                                   segment_size, nudge_x = 0, nudge_y = 0) {
  p <- ggplot2::ggplot() +
    reference_layers(ref_cells) +
    geom_cells(mapping, query_cells) +
    trajectory_layers(edges) +
    ggplot2::scale_fill_manual(
      name = "This Study", values = fill_values, breaks = fill_breaks,
      guide = cell_legend(order = 1, ncol = legend_ncol, byrow = TRUE)
    ) +
    ggplot2::coord_cartesian(xlim = ar$xlim, ylim = ar$ylim, expand = FALSE) +
    ggrepel::geom_label_repel(
      data = anchors,
      ggplot2::aes(dim1, dim2, label = label),
      size = PT_REPEL / ggplot2::.pt,
      fontface = "bold",
      colour = "grey15",
      family = FIG_FONT,
      fill = scales::alpha("white", label_alpha),
      label.size = 0,
      label.padding = grid::unit(0.08, "lines"),
      label.r = grid::unit(0.08, "lines"),
      box.padding = box_padding,
      point.padding = point_padding,
      nudge_x = nudge_x,
      nudge_y = nudge_y,
      force = force,
      force_pull = force_pull,
      max.iter = 50000,
      min.segment.length = 0,
      segment.colour = "grey40",
      segment.size = segment_size,
      max.overlaps = Inf,
      seed = 42,
      max.time = 3600
    ) +
    trajectory_theme()
  add_corner_umap_arrows(p, ar)
}

build_trajectory_by_dataset <- function(query_cells, ref_cells, edges, ar, obstacles, query_levels, query_colours) {
  anchors <- rbind(label_df(query_cells, "batch", query_levels), obstacles)
  nudges <- label_nudges(anchors$label, DATASET_LABEL_NUDGE)

  build_trajectory_panel(
    query_cells = query_cells, ref_cells = ref_cells, edges = edges, ar = ar,
    mapping = ggplot2::aes(dim1, dim2, fill = batch),
    fill_values = query_colours, fill_breaks = query_levels,
    legend_ncol = if (length(query_levels) > 2) 1 else 2,
    anchors = anchors, label_alpha = 0.80,
    box_padding = 0.25, point_padding = 0.10,
    force = 3.0, force_pull = 0.35, segment_size = 0.24,
    nudge_x = nudges[, 1], nudge_y = nudges[, 2]
  )
}

build_trajectory_by_celltype <- function(query_cells, ref_cells, edges, ar, obstacles, query_cell_types, cell_type_levels, cell_type_colours, root_tip) {
  # Anchor shared lineages on query cells and reference-only lineages on reference cells.
  ref_only <- setdiff(cell_type_levels, query_cell_types)
  anchors <- rbind(
    label_df(query_cells, "cell_type", query_cell_types),
    label_df(ref_cells, "cell_type", ref_only)
  )
  anchors <- rbind(anchors[order(match(anchors$label, cell_type_levels)), , drop = FALSE], obstacles)
  nudges <- label_nudges(anchors$label, list("Zygote" = root_tip$direction * ROOT_LABEL_NUDGE))

  # Draw query cell types in descending order of cell count so smaller populations remain visible.
  n_by_type <- table(query_cells$cell_type)
  query_cells <- query_cells[order(-n_by_type[query_cells$cell_type]), , drop = FALSE]

  build_trajectory_panel(
    query_cells = query_cells, ref_cells = ref_cells, edges = edges, ar = ar,
    mapping = ggplot2::aes(dim1, dim2, fill = cell_type),
    fill_values = cell_type_colours, fill_breaks = query_cell_types,
    legend_ncol = 4,
    anchors = anchors, label_alpha = 0.78,
    box_padding = 0.18, point_padding = 0.08,
    force = 2.8, force_pull = 0.5, segment_size = 0.22,
    nudge_x = nudges[, 1], nudge_y = nudges[, 2]
  )
}

main <- function() {
  con <- init_script_log("02_figures")
  on.exit(close_script_log(con), add = TRUE)

  cds_path <- file.path(OUT_OBJECTS, "01_trajectory_object_w_ref", "cds_object.rds")
  message("Loading CDS from: ", cds_path)
  cds <- readRDS(cds_path)
  cells <- extract_cell_df(cds)
  # The reference calls this lineage Hypoblast; show both names.
  cells$cell_type[cells$cell_type == "PrE"] <- "PrE/Hypoblast"
  edges <- extract_graph_df(cds)
  root_tip <- extract_root_tip(cds)
  rm(cds)
  gc()

  observed_types <- unique(cells$cell_type)
  cell_type_levels <- c(intersect(CELL_TYPE_ORDER, observed_types), sort(setdiff(observed_types, CELL_TYPE_ORDER), method = "radix"))

  query_cells <- cells[cells$dataset == "Query", , drop = FALSE]
  ref_cells   <- cells[cells$dataset == "Reference", , drop = FALSE]
  query_levels <- intersect(QUERY_BATCH_CANDIDATES, unique(query_cells$batch))
  query_cells$batch <- factor(query_cells$batch, levels = query_levels)
  query_cell_types <- intersect(cell_type_levels, unique(query_cells$cell_type))

  query_colours <- PALETTE_ACROSS_QUERY[query_levels]
  cell_type_colours <- PALETTE_LINEAGE[query_cell_types]
  missing_pal <- is.na(cell_type_colours)
  if (any(missing_pal)) {
    stop("Lineage(s) missing from PALETTE_LINEAGE: ",
         paste(query_cell_types[missing_pal], collapse = ", "), call. = FALSE)
  }

  # Shuffle draw order so overlapping samples do not systematically obscure each other.
  set.seed(42)
  query_cells <- query_cells[sample(nrow(query_cells)), , drop = FALSE]
  ref_cells   <- ref_cells[sample(nrow(ref_cells)), , drop = FALSE]

  ar <- trajectory_arrows(query_cells, ref_cells)
  obstacles <- arrow_obstacles(ar)

  p_ct <- fix_trajectory_panel(
    build_trajectory_by_celltype(query_cells, ref_cells, edges, ar, obstacles, query_cell_types, cell_type_levels, cell_type_colours, root_tip)
  )
  p_ds <- fix_trajectory_panel(
    build_trajectory_by_dataset(query_cells, ref_cells, edges, ar, obstacles, query_levels, query_colours)
  )

  if (ACROSS_VARIANT == "hatched") {
    stem_ct <- "fig3m_trajectory_by_celltype"
    stem_ds <- "fig3n_trajectory_by_dataset"
  } else {
    stem_ct <- "ed6g_trajectory_both_by_celltype"
    stem_ds <- "ed6f_trajectory_both_by_dataset"
  }

  save_pub_panel(p_ct$plot, OUT_FIGS, stem_ct, width_in = p_ct$width_in, height_in = p_ct$height_in)
  save_pub_panel(p_ds$plot, OUT_FIGS, stem_ds, width_in = p_ds$width_in, height_in = p_ds$height_in)

  message("02_figures completed successfully (2 panels written).")
}

main()
