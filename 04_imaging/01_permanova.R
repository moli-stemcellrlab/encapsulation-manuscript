#!/usr/bin/env Rscript
# 04_imaging: Whole-curve comparison (Hatched vs Uncapsuled) using Euclidean PERMANOVA (vegan::adonis2).
# Reads IMG_CURVE_CSV from environment and writes outputs under OUT_ROOT/04_imaging/.

SCRIPT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
})
REPO_ROOT <- normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE)
source(file.path(REPO_ROOT, "style", "palette_and_theme.R"))

suppressPackageStartupMessages({
  library(vegan)
  library(readr)
  library(dplyr)
  library(tidyr)
})

out_root_env <- Sys.getenv("OUT_ROOT", unset = "")
OUT_ROOT     <- normalizePath(if (nzchar(out_root_env)) out_root_env else file.path(REPO_ROOT, "output"), mustWork = FALSE)
log_dir_env  <- Sys.getenv("LOG_DIR", unset = "")
LOG_DIR      <- normalizePath(if (nzchar(log_dir_env)) log_dir_env else file.path(REPO_ROOT, "logs"), mustWork = FALSE)

TAB_DIR  <- file.path(OUT_ROOT, "04_imaging", "tables")
FIG_DIR  <- file.path(OUT_ROOT, "04_imaging", "figs")

ANGLES     <- seq(-165, 180, by = 15)
ANGLE_COLS <- as.character(ANGLES)
N_PERM     <- 9999L

# Markers in figure and table order, named by their `curve` label in the input CSV.
MARKERS <- c(
  "Factin"    = "F-actin",
  "Ecad"      = "E-cadherin",
  "YAP1"      = "YAP1",
  "b-catenin" = "\u03b2-catenin"
)
GROUPS <- c("Hatched" = "Hatched", "Uncap" = "Uncapsuled")

FIG_W <- 1.80
FIG_H <- 4.90

p_stars <- function(p) {
  as.character(cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("***", "**", "*", "ns"), right = FALSE))
}

# PERMANOVA and dispersion test of one marker, as one row of statistics.
test_marker <- function(dat) {
  d     <- stats::dist(as.matrix(dat[ANGLE_COLS]), method = "euclidean")
  group <- factor(dat$group, levels = names(GROUPS))

  set.seed(42)
  perm <- vegan::adonis2(d ~ group, data = data.frame(group = group), permutations = N_PERM)

  bd <- vegan::betadisper(d, group)
  set.seed(42)
  disp   <- vegan::permutest(bd, permutations = N_PERM)$tab
  spread <- tapply(bd$distances, bd$group, mean)

  tibble::tibble(
    n_hatched        = sum(group == "Hatched"),
    n_uncapsuled     = sum(group == "Uncap"),
    n_permutations   = N_PERM,
    df_group         = perm$Df[1],
    df_residual      = perm$Df[2],
    ss_group         = perm$SumOfSqs[1],
    ss_residual      = perm$SumOfSqs[2],
    ss_total         = perm$SumOfSqs[3],
    pseudo_F         = perm$F[1],
    R2               = perm$R2[1],
    p_value          = perm[["Pr(>F)"]][1],
    disp_hatched     = spread[["Hatched"]],
    disp_uncapsuled  = spread[["Uncap"]],
    disp_ss_group    = disp[["Sum Sq"]][1],
    disp_ss_residual = disp[["Sum Sq"]][2],
    disp_ms_group    = disp[["Mean Sq"]][1],
    disp_ms_residual = disp[["Mean Sq"]][2],
    disp_F           = disp[["F"]][1],
    disp_p           = disp[["Pr(>F)"]][1]
  )
}

summarise_curves <- function(df) {
  df |>
    dplyr::select(marker, group, dplyr::all_of(ANGLE_COLS)) |>
    tidyr::pivot_longer(dplyr::all_of(ANGLE_COLS), names_to = "angle", values_to = "density") |>
    dplyr::mutate(angle = as.numeric(angle)) |>
    dplyr::group_by(marker, group, angle) |>
    dplyr::summarise(mean = mean(density), sem = stats::sd(density) / sqrt(dplyr::n()), .groups = "drop")
}

# The bar above each panel spans every tested angle, since PERMANOVA compares whole curves.
make_figure <- function(curve_df, summary_tbl) {
  y_lim <- c(0.8, 1.6)
  y_bar <- 1.53
  stopifnot(min(curve_df$mean - curve_df$sem) > y_lim[1], max(curve_df$mean + curve_df$sem) < y_bar)
  sig_df <- dplyr::transmute(summary_tbl, marker, label = p_stars(p_holm))

  ggplot2::ggplot(curve_df, ggplot2::aes(x = angle, y = mean, color = group)) +
    ggplot2::geom_hline(yintercept = 1.0, linetype = "dotted", color = "grey45", linewidth = 0.3) +
    ggplot2::annotate("segment", x = 0, xend = 0, y = y_lim[1], yend = y_bar,
                      linetype = "dashed", color = "grey45", linewidth = 0.3) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = mean - sem, ymax = mean + sem),
      width = 7, linewidth = 0.28, show.legend = FALSE
    ) +
    ggplot2::geom_line(linewidth = 0.45) +
    ggplot2::geom_point(size = 0.75, stroke = 0) +
    ggplot2::annotate("segment", x = min(ANGLES), xend = max(ANGLES), y = y_bar, yend = y_bar,
                      color = "black", linewidth = 0.3) +
    ggplot2::geom_text(
      data = sig_df, ggplot2::aes(x = 0, y = y_bar, label = label),
      inherit.aes = FALSE, vjust = 0.25, size = PT_TITLE / ggplot2::.pt, family = FIG_FONT, color = "black"
    ) +
    ggplot2::facet_wrap(~marker, ncol = 1, axes = "all_x", axis.labels = "all_x") +
    ggplot2::scale_color_manual(values = PALETTE_IMAGING, labels = GROUPS, name = NULL) +
    ggplot2::scale_x_continuous(
      breaks = c(-180, 0, 180),
      limits = c(-180, 187.5),
      expand = ggplot2::expansion(mult = c(0.03, 0.03))
    ) +
    ggplot2::scale_y_continuous(
      limits = y_lim,
      breaks = y_lim,
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(
      nrow = 1,
      override.aes = list(linewidth = 0.5, size = 0.9)
    )) +
    ggplot2::labs(x = "Angle from pole (\u00b0)", y = "Relative density") +
    ggplot2::theme_bw(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      strip.background     = ggplot2::element_blank(),
      strip.text           = ggplot2::element_text(size = PT_STRIP, color = "black", hjust = 0, margin = ggplot2::margin(b = 2, unit = "pt")),
      strip.clip           = "off",
      panel.spacing.y      = grid::unit(4, "pt"),
      axis.title           = ggplot2::element_text(size = PT_AXIS_TITLE, color = "black"),
      axis.title.x         = ggplot2::element_text(margin = ggplot2::margin(t = 2)),
      axis.title.y         = ggplot2::element_text(margin = ggplot2::margin(r = 2)),
      axis.text            = ggplot2::element_text(size = PT_AXIS_TEXT, color = "black"),
      axis.ticks           = ggplot2::element_line(color = "grey30", linewidth = 0.3),
      axis.ticks.length    = grid::unit(1.5, "pt"),
      panel.border         = ggplot2::element_rect(color = "grey30", linewidth = 0.4),
      panel.grid           = ggplot2::element_blank(),
      legend.position      = "bottom",
      legend.direction     = "horizontal",
      legend.text          = ggplot2::element_text(size = PT_LEGEND_TXT, color = "black", margin = ggplot2::margin(l = 2, r = 0, unit = "pt")),
      legend.key.width     = grid::unit(0.14, "in"),
      legend.key.height    = grid::unit(0.08, "in"),
      legend.key.spacing.x = grid::unit(6, "pt"),
      legend.margin        = ggplot2::margin(0, 0, 0, 0, unit = "pt"),
      legend.box.spacing   = grid::unit(4, "pt"),
      legend.background    = ggplot2::element_blank(),
      legend.key           = ggplot2::element_blank(),
      plot.background      = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background     = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin          = ggplot2::margin(2, 6, 2, 2, unit = "pt")
    )
}

supp_table_sheets <- function(summary_tbl) {
  f3 <- function(x) sprintf("%.3f", x)
  f4 <- function(x) sprintf("%.4f", x)
  with(summary_tbl, list(
    PERMANOVA = data.frame(
      "Marker"          = as.character(marker),
      "n Hatched"       = as.character(n_hatched),
      "n Uncapsuled"    = as.character(n_uncapsuled),
      "df group"        = as.character(df_group),
      "df residual"     = as.character(df_residual),
      "SS group"        = f3(ss_group),
      "SS residual"     = f3(ss_residual),
      "SS total"        = f3(ss_total),
      "Pseudo-F"        = f3(pseudo_F),
      "R2"              = f3(R2),
      "P"               = f4(p_value),
      "Holm-adjusted P" = f4(p_holm),
      check.names = FALSE
    ),
    Dispersion = data.frame(
      "Marker"       = as.character(marker),
      "n Hatched"    = as.character(n_hatched),
      "n Uncapsuled" = as.character(n_uncapsuled),
      "df group"     = as.character(df_group),
      "df residual"  = as.character(df_residual),
      "SS group"     = f4(disp_ss_group),
      "SS residual"  = f4(disp_ss_residual),
      "MS group"     = f4(disp_ms_group),
      "MS residual"  = f4(disp_ms_residual),
      "Mean distance, Hatched"    = f3(disp_hatched),
      "Mean distance, Uncapsuled" = f3(disp_uncapsuled),
      "F"            = f3(disp_F),
      "P"            = f4(disp_p),
      check.names = FALSE
    )
  ))
}

COLUMN_EXPLANATIONS <- c(
  "Test"            = "PERMANOVA or Dispersion",
  "Marker"          = "Stained marker",
  "n Hatched"       = "Number of Hatched blastoids",
  "n Uncapsuled"    = "Number of Uncapsuled blastoids",
  "df group"        = "Degrees of freedom of the group",
  "df residual"     = "Residual degrees of freedom",
  "SS group"        = "Sum of squares explained by group",
  "SS residual"     = "Residual sum of squares",
  "SS total"        = "Total sum of squares",
  "MS group"        = "Mean square of the group",
  "MS residual"     = "Residual mean square",
  "Mean distance, Hatched"    = "Mean distance of Hatched blastoids to their group's spatial median",
  "Mean distance, Uncapsuled" = "Mean distance of Uncapsuled blastoids to their group's spatial median",
  "Pseudo-F"        = "Pseudo-F statistic",
  "F"               = "F statistic",
  "Statistic"       = "Pseudo-F (PERMANOVA) or F (Dispersion)",
  "R2"              = "Fraction of the variation explained by group",
  "P"               = "Permutation P value",
  "Holm-adjusted P" = "P value adjusted across the markers (Holm)"
)

legend_lines <- function(columns) {
  c("", paste0(columns, ": ", COLUMN_EXPLANATIONS[columns]), paste(
    "Both tests use Euclidean distances between whole curves",
    sprintf("(%d angles per blastoid) and %s permutations.", length(ANGLES), format(N_PERM, big.mark = ","))
  ))
}

# All tests in one table; cells that do not apply to a test are empty.
write_supp_table_csv <- function(sheets, path) {
  sheets <- lapply(sheets, function(x) {
    names(x)[names(x) %in% c("Pseudo-F", "F")] <- "Statistic"
    x
  })
  stats_tbl <- dplyr::bind_rows(sheets, .id = "Test")
  stats_tbl <- stats_tbl[c(
    "Test", "Marker", "n Hatched", "n Uncapsuled", "df group", "df residual",
    "SS group", "SS residual", "SS total", "MS group", "MS residual",
    "Mean distance, Hatched", "Mean distance, Uncapsuled",
    "Statistic", "R2", "P", "Holm-adjusted P"
  )]
  lines  <- legend_lines(names(stats_tbl))
  legend <- stats_tbl[rep(NA_integer_, length(lines)), ]
  legend$Test <- lines
  readr::write_csv(rbind(stats_tbl, legend), path, na = "")
}

# One sheet per test, with the column explanations under the numbers.
write_supp_table_xlsx <- function(sheets, path) {
  sheets <- lapply(sheets, function(x) {
    legend <- data.frame(Marker = legend_lines(names(x)))
    numeric_cols <- setdiff(names(x), "Marker")
    x[numeric_cols] <- lapply(x[numeric_cols], as.numeric)
    dplyr::bind_rows(x, legend)
  })
  writexl::write_xlsx(sheets, path)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 0L) {
    stop("01_permanova.R takes no command-line arguments (got: ", paste(args, collapse = " "), ").")
  }
  for (d in c(TAB_DIR, FIG_DIR, LOG_DIR)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  log_path <- file.path(LOG_DIR, "04_imaging_01_permanova.log")
  log_con <- file(log_path, open = "wt")
  sink(log_con, type = "output")
  sink(log_con, type = "message")
  on.exit({
    try({
      cat("\n== Session info ==\n")
      print(utils::sessionInfo())
    }, silent = TRUE)
    try(sink(type = "message"), silent = TRUE)
    try(sink(type = "output"), silent = TRUE)
    try(close(log_con), silent = TRUE)
  }, add = TRUE)

  curve_csv <- trimws(Sys.getenv("IMG_CURVE_CSV", unset = ""))
  if (!nzchar(curve_csv) || !file.exists(curve_csv)) {
    stop(
      "IMG_CURVE_CSV is not set or file does not exist. Export IMG_CURVE_CSV (or set it in encapsulation_paths.sh) ",
      "pointing to curve_raw_relative_density.csv."
    )
  }

  df <- readr::read_csv(curve_csv, show_col_types = FALSE)
  req_cols <- c("curve", "group", ANGLE_COLS)
  missing_cols <- setdiff(req_cols, colnames(df))
  if (length(missing_cols) > 0L) {
    stop("Missing required columns in IMG_CURVE_CSV: ", paste(missing_cols, collapse = ", "))
  }

  df <- df |> dplyr::filter(curve %in% names(MARKERS), group %in% names(GROUPS))
  n_incomplete <- sum(!stats::complete.cases(df[ANGLE_COLS]))
  if (n_incomplete > 0L) {
    stop(n_incomplete, " curve(s) in IMG_CURVE_CSV have a missing angle value.")
  }
  df <- df |>
    dplyr::mutate(
      marker = factor(MARKERS[curve], levels = MARKERS),
      group  = factor(group, levels = names(GROUPS))
    )
  counts <- table(df$marker, df$group)
  if (any(counts < 2L)) {
    stop("Every marker needs at least two curves per group in IMG_CURVE_CSV.")
  }

  summary_tbl <- df |>
    dplyr::group_by(marker) |>
    dplyr::group_modify(~ test_marker(.x)) |>
    dplyr::ungroup() |>
    dplyr::mutate(p_holm = stats::p.adjust(p_value, method = "holm"), .after = p_value)
  readr::write_csv(summary_tbl, file.path(TAB_DIR, "permanova_summary.csv"))
  sheets <- supp_table_sheets(summary_tbl)
  write_supp_table_csv(sheets, file.path(TAB_DIR, "supp_table_permanova.csv"))
  write_supp_table_xlsx(sheets, file.path(TAB_DIR, "supp_table_permanova.xlsx"))

  save_pub_panel(
    make_figure(summarise_curves(df), summary_tbl),
    FIG_DIR, "fig6d_permanova_curves", width_in = FIG_W, height_in = FIG_H
  )

  message("04_imaging PERMANOVA completed successfully (", nrow(summary_tbl), " markers).")
}

main()
