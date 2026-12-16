# Shared visual specification and publication export helpers for Encapsulation_Manuscript.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(grid)
  library(ragg)
  library(ggrastr)
  library(officer)
  library(rvg)
  library(systemfonts)
  library(xml2)
  library(zip)
})

# Use Calibri for figure text, falling back to its metric-compatible substitute Carlito.
FIG_FONT <- "Calibri"
local({
  installed <- systemfonts::system_fonts()
  if (FIG_FONT %in% installed$family) return(invisible())
  if ("Carlito" %in% installed$family) {
    carlito <- function(weight, italic) systemfonts::match_fonts("Carlito", italic = italic, weight = weight)$path
    systemfonts::register_font(
      FIG_FONT,
      plain      = carlito("normal", FALSE),
      bold       = carlito("bold", FALSE),
      italic     = carlito("normal", TRUE),
      bolditalic = carlito("bold", TRUE)
    )
    return(invisible())
  }
  carlito_dir <- Sys.getenv("CARLITO_FONT_DIR", unset = "")
  if (!nzchar(carlito_dir)) {
    repo_root <- Sys.getenv("REPO_ROOT", unset = "")
    if (!nzchar(repo_root) && exists("REPO_ROOT", inherits = TRUE)) {
      cand <- get("REPO_ROOT", inherits = TRUE)
      if (is.character(cand) && length(cand) == 1L && nzchar(cand)) repo_root <- cand
    }
    if (nzchar(repo_root)) carlito_dir <- file.path(repo_root, ".cache", "fonts", "carlito")
  }
  if (nzchar(carlito_dir)) {
    ttfs <- c(
      plain      = file.path(carlito_dir, "Carlito-Regular.ttf"),
      bold       = file.path(carlito_dir, "Carlito-Bold.ttf"),
      italic     = file.path(carlito_dir, "Carlito-Italic.ttf"),
      bolditalic = file.path(carlito_dir, "Carlito-BoldItalic.ttf")
    )
    if (all(file.exists(ttfs))) {
      systemfonts::register_font(
        FIG_FONT,
        plain      = ttfs[["plain"]],
        bold       = ttfs[["bold"]],
        italic     = ttfs[["italic"]],
        bolditalic = ttfs[["bolditalic"]]
      )
      return(invisible())
    }
  }
  stop("Figures need the Calibri font or its metric-compatible substitute Carlito ",
       "(run `bash 04_imaging/run_section.slurm setup` or install fonts-crosextra-carlito); neither is installed.")
})

# Print-scale page geometry (US Letter portrait = 8.5 x 11.0 in)
PAGE_W     <- 8.50
PAGE_H     <- 11.00
MARGIN_X   <- 0.75
MARGIN_Y   <- 0.60
RASTER_DPI <- 400

# Text sizes (pt) at final print size, following Nature's artwork guide (titles 7 pt, labels 6 pt).
PT_TITLE      <- 7
PT_SUBTITLE   <- 6
PT_AXIS_TITLE <- 7
PT_AXIS_TEXT  <- 6
PT_LEGEND_TTL <- 7
PT_LEGEND_TXT <- 6
PT_STRIP      <- 7
PT_REPEL      <- 6
# UMAP1/UMAP2 corner-arrow labels are an orientation key, sized like scale-bar labels.
PT_KEY        <- 6

# Shared colorblind-safe lineage palette across Preimplantation, Postimplantation, and Across.
PALETTE_LINEAGE <- c(
  "EPI"       = "#009E73",
  "PrE"       = "#882255",
  "Hypoblast" = "#882255",
  "PrE/Hypoblast" = "#882255",
  "TE"        = "#0072B2",
  "Polar TE"  = "#EE99AA",
  "CTB"       = "#E69F00",
  "STB"       = "#D55E00",
  "EVT"       = "#332288",
  "Amnion"    = "#999933",
  "ICM"       = "#44AA99",
  "Ambiguous" = "#BDBDBD"
)

# Preimplantation 4-dataset integration palettes
PALETTE_INTEGRATION_DATASET <- c(
  "Kagawa et al. 2022"      = "#D62728",
  "Petropoulos et al. 2016" = "#2CA02C",
  "Aggrewell blastoid"      = "#FF7F0E",
  "Blastoid capsules"       = "#1F77B4"
)

# Embryo days are ordered, so they use one light-to-dark ramp (ColorBrewer YlOrBr)
# in a hue the four preimplantation lineages do not use.
PALETTE_EMBRYO_DAY <- c(
  "Human embryo E3" = "#FEC44F",
  "Human embryo E4" = "#FE9929",
  "Human embryo E5" = "#EC7014",
  "Human embryo E6" = "#CC4C02",
  "Human embryo E7" = "#8C2D04"
)

PALETTE_INTEGRATION_LINEAGE <- c(
  PALETTE_EMBRYO_DAY,
  PALETTE_LINEAGE[c("EPI", "Polar TE", "PrE", "TE")]
)
INTEGRATION_LINEAGE_ORDER <- names(PALETTE_INTEGRATION_LINEAGE)

# Across-implantation query dataset palette
PALETTE_ACROSS_QUERY <- c(
  "Preimplantation Hatched"     = "#1F77B4",
  "Postimplantation Hatched"    = "#D55E00",
  "Preimplantation Uncapsuled"  = "#1BAF7A",
  "Postimplantation Uncapsuled" = "#EDA100"
)

# Imaging PERMANOVA condition palette
PALETTE_IMAGING <- c(
  "Hatched" = "#D04A4E",
  "Uncap"   = "#5580A0"
)

# Imaging F-actin angular curve palette, keyed by the group labels of Factin_angular_raw.xlsx
PALETTE_IMAGING_3GRP <- c(
  "Normal_Hatched" = PALETTE_IMAGING[["Hatched"]],
  "UnCap"          = PALETTE_IMAGING[["Uncap"]],
  "Big_capsule"    = "#D5A657"
)

# Imaging strain dataset palette (matching the lab's strain figure style)
PALETTE_STRAIN <- c(
  "Blastoids"     = "#C25B58",
  "Human embryos" = "#D5A657"
)

# Preimplantation Hatched vs Uncapsuled condition palette
PALETTE_CONDITION <- c(
  "Hatched"    = "#1F77B4",
  "Uncapsuled" = "#1BAF7A"
)

standardize_lineage <- function(x) {
  vals <- trimws(as.character(x))
  out <- dplyr::case_when(
    is.na(vals) | !nzchar(vals) ~ "Ambiguous",
    vals %in% c("Epiblast", "EPI") ~ "EPI",
    vals %in% c("Hypoblast", "HYO", "PrE") ~ "PrE",
    vals %in% c("Polar_TE", "Polar TE") ~ "Polar TE",
    vals %in% c("Ambiguous", "low_cor", "nb_failed") ~ "Ambiguous",
    TRUE ~ vals
  )
  out
}

build_corner_arrows <- function(df_xy, x_col = "UMAP1", y_col = "UMAP2",
                                pad_left = 0.14, pad_bottom = 0.14,
                                pad_right = 0.05, pad_top = 0.05,
                                arrow_frac = 0.16) {
  xr <- range(df_xy[[x_col]], na.rm = TRUE)
  yr <- range(df_xy[[y_col]], na.rm = TRUE)
  sx <- diff(xr)
  sy <- diff(yr)
  if (!is.finite(sx) || sx <= 0) sx <- 1
  if (!is.finite(sy) || sy <= 0) sy <- 1

  ox <- xr[1] - 0.02 * sx
  oy <- yr[1] - 0.04 * sy
  dx <- arrow_frac * sx
  dy <- arrow_frac * sy

  seg_df <- data.frame(
    x    = c(ox, ox),
    y    = c(oy, oy),
    xend = c(ox + dx, ox),
    yend = c(oy, oy + dy),
    stringsAsFactors = FALSE
  )
  txt_df <- data.frame(
    x     = c(ox + 0.5 * dx, ox - 0.036 * sx),
    y     = c(oy - 0.036 * sy, oy + 0.5 * dy),
    label = c("UMAP1", "UMAP2"),
    angle = c(0, 90),
    stringsAsFactors = FALSE
  )
  list(
    xlim   = c(xr[1] - pad_left * sx, xr[2] + pad_right * sx),
    ylim   = c(yr[1] - pad_bottom * sy, yr[2] + pad_top * sy),
    seg_df = seg_df,
    txt_df = txt_df
  )
}

add_corner_umap_arrows <- function(p, ar, text_size_pt = PT_KEY, arrow_lw = 0.35, arrow_len_cm = 0.08) {
  arr_obj <- grid::arrow(length = grid::unit(arrow_len_cm, "cm"), type = "closed")
  p +
    ggplot2::geom_segment(
      data = ar$seg_df,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
      inherit.aes = FALSE, arrow = arr_obj, color = "black", linewidth = arrow_lw
    ) +
    ggplot2::geom_text(
      data = ar$txt_df,
      ggplot2::aes(x = x, y = y, label = label, angle = angle),
      inherit.aes = FALSE, size = text_size_pt / ggplot2::.pt,
      family = FIG_FONT, color = "black"
    )
}

# Shared cell-point style (filled shape 21); edge must be "transparent", not NA, or ggplot drops every row.
CELL_POINT_SIZE    <- 0.70
CELL_POINT_STROKE  <- 0
CELL_POINT_EDGE    <- "transparent"
CELL_LEGEND_SIZE   <- 1.8
CELL_LEGEND_STROKE <- 0.25
REF_POINT_SIZE     <- 0.16
REF_POINT_COLOUR   <- "grey86"

geom_cells <- function(mapping = NULL, data = NULL, ...) {
  ggrastr::rasterise(
    ggplot2::geom_point(
      mapping = mapping, data = data, shape = 21, size = CELL_POINT_SIZE,
      stroke = CELL_POINT_STROKE, colour = CELL_POINT_EDGE, ...
    ),
    dpi = RASTER_DPI
  )
}

# Grey reference-atlas cells drawn underneath mapped query cells.
geom_ref_background <- function(mapping, data) {
  ggrastr::rasterise(
    ggplot2::geom_point(mapping = mapping, data = data, shape = 16, colour = REF_POINT_COLOUR, size = REF_POINT_SIZE),
    dpi = RASTER_DPI
  )
}

cell_legend <- function(...) {
  ggplot2::guide_legend(
    override.aes = list(size = CELL_LEGEND_SIZE, stroke = CELL_LEGEND_STROKE, alpha = 1), ...
  )
}

# Apply publication text sizes; pass axes = FALSE after theme_void() because adding text over element_blank() restores axis text.
theme_pub_text <- function(axes = TRUE) {
  elements <- list(
    text          = ggplot2::element_text(family = FIG_FONT, size = PT_AXIS_TEXT),
    plot.title    = ggplot2::element_text(size = PT_TITLE),
    plot.subtitle = ggplot2::element_text(size = PT_SUBTITLE),
    legend.title  = ggplot2::element_text(size = PT_LEGEND_TTL),
    legend.text   = ggplot2::element_text(size = PT_LEGEND_TXT),
    strip.text    = ggplot2::element_text(size = PT_STRIP)
  )
  if (axes) {
    elements$axis.title <- ggplot2::element_text(size = PT_AXIS_TITLE)
    elements$axis.text  <- ggplot2::element_text(size = PT_AXIS_TEXT)
  }
  do.call(ggplot2::theme, elements)
}

theme_umap_clean <- function() {
  ggplot2::theme_void(base_family = FIG_FONT) +
    theme_pub_text(axes = FALSE) +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(hjust = 0.5, size = PT_TITLE, color = "black", margin = ggplot2::margin(b = 2)),
      legend.position  = "right",
      legend.title     = ggplot2::element_text(size = PT_LEGEND_TTL, color = "black"),
      legend.text      = ggplot2::element_text(size = PT_LEGEND_TXT, color = "black"),
      legend.key       = ggplot2::element_blank(),
      legend.key.size  = grid::unit(0.20, "cm"),
      legend.spacing.y = grid::unit(0.04, "cm"),
      legend.margin    = ggplot2::margin(0, 0, 0, 2, unit = "pt"),
      plot.background  = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin      = ggplot2::margin(2, 2, 2, 2, unit = "pt")
    )
}

# Legend tucked into the empty lower-right corner of a reference-map UMAP.
theme_inset_legend <- function() {
  ggplot2::theme(
    legend.position        = "inside",
    legend.position.inside = c(0.85, 0.18),
    legend.background      = ggplot2::element_rect(fill = scales::alpha("white", 0.80), color = NA),
    legend.margin          = ggplot2::margin(1, 2, 1, 2, unit = "pt")
  )
}

as_dml <- function(plot) {
  rvg::dml(ggobj = plot, bg = "transparent", fonts = list(sans = FIG_FONT))
}

set_pptx_slide_size <- function(path, width_in = PAGE_W, height_in = PAGE_H) {
  emu <- 914400
  tmp_dir <- tempfile("pptx_resize_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  zip::unzip(path, exdir = tmp_dir)
  pres_xml <- file.path(tmp_dir, "ppt", "presentation.xml")
  doc_xml <- xml2::read_xml(pres_xml)
  sld_sz <- xml2::xml_find_first(doc_xml, ".//*[local-name()='sldSz']")
  xml2::xml_set_attr(sld_sz, "cx", sprintf("%.0f", width_in * emu))
  xml2::xml_set_attr(sld_sz, "cy", sprintf("%.0f", height_in * emu))
  xml2::xml_set_attr(sld_sz, "type", NULL)
  xml2::write_xml(doc_xml, pres_xml)

  rel_files <- list.files(tmp_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  out_tmp <- paste0(path, ".tmp")
  zip::zip(out_tmp, files = rel_files, root = tmp_dir)
  file.rename(out_tmp, path)
  invisible(path)
}

save_pub_panel <- function(plot_obj, figs_dir, stem, width_in, height_in, dpi = 300) {
  pptx_dir <- file.path(figs_dir, "pptx")
  dir.create(figs_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(pptx_dir, recursive = TRUE, showWarnings = FALSE)

  ggplot2::ggsave(
    filename = file.path(figs_dir, paste0(stem, ".png")),
    plot = plot_obj,
    width = width_in,
    height = height_in,
    dpi = dpi,
    device = ragg::agg_png,
    bg = "white"
  )
  ggplot2::ggsave(
    filename = file.path(figs_dir, paste0(stem, ".pdf")),
    plot = plot_obj,
    width = width_in,
    height = height_in,
    device = grDevices::cairo_pdf,
    bg = "white"
  )

  doc <- officer::read_pptx()
  doc <- officer::add_slide(doc, layout = "Blank", master = "Office Theme")
  doc <- officer::ph_with(
    doc,
    value = as_dml(plot_obj),
    location = officer::ph_location(
      left = MARGIN_X, top = MARGIN_Y, width = width_in, height = height_in
    )
  )
  out_pptx <- file.path(pptx_dir, paste0(stem, ".pptx"))
  print(doc, target = out_pptx)
  set_pptx_slide_size(out_pptx, width_in = PAGE_W, height_in = PAGE_H)
  invisible(out_pptx)
}
