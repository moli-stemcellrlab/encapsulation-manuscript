#!/usr/bin/env Rscript
# 04_imaging: F-actin angular fluorescence distribution curves of Hatched, Uncapsuled and Big capsule
# blastoids from two imaging batches pooled (mean +/- SEM per angle), without a statistical test.
# Batch 1 is the F-actin curves of IMG_CURVE_CSV (Hatched and Uncapsuled); batch 2 is IMG_FACTIN_XLSX
# (all three groups). Writes outputs under OUT_ROOT/04_imaging/.

SCRIPT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
})
REPO_ROOT <- normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE)
source(file.path(REPO_ROOT, "style", "palette_and_theme.R"))

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(tidyr)
})

out_root_env <- Sys.getenv("OUT_ROOT", unset = "")
OUT_ROOT     <- normalizePath(if (nzchar(out_root_env)) out_root_env else file.path(REPO_ROOT, "output"), mustWork = FALSE)
log_dir_env  <- Sys.getenv("LOG_DIR", unset = "")
LOG_DIR      <- normalizePath(if (nzchar(log_dir_env)) log_dir_env else file.path(REPO_ROOT, "logs"), mustWork = FALSE)

TAB_DIR <- file.path(OUT_ROOT, "04_imaging", "tables")
FIG_DIR <- file.path(OUT_ROOT, "04_imaging", "figs")

ANGLES     <- seq(-165, 180, by = 15)
ANGLE_COLS <- as.character(ANGLES)

# Display labels in plotting and table order, keyed by raw group name in Factin_angular_raw.xlsx.
GROUPS <- c(
  "Normal_Hatched" = "Hatched",
  "UnCap"          = "Uncapsuled",
  "Big_capsule"    = "Big capsule"
)
BATCHES <- c("batch1" = "Batch 1", "batch2" = "Batch 2")
# Group labels in the F-actin rows of curve_raw_relative_density.csv, mapped to the workbook's.
BATCH1_GROUPS <- c("Hatched" = "Normal_Hatched", "Uncap" = "UnCap")

# Fig 6h target size: 4.62 cm (w) x 3.25 cm (h).
FIG_W  <- 4.62 / 2.54
FIG_H  <- 3.25 / 2.54
Y_LIM  <- c(0.8, 1.6)

normalize_col_name <- function(nm) {
  nm_trim <- trimws(nm)
  if (tolower(nm_trim) == "group") return("group")
  stripped <- trimws(sub("\\s*deg$", "", nm_trim, ignore.case = TRUE))
  num <- suppressWarnings(as.numeric(stripped))
  if (!is.na(num) && is.finite(num) && abs(num - round(num)) < 1e-8 && as.integer(round(num)) %in% ANGLES) {
    return(as.character(as.integer(round(num))))
  }
  nm_trim
}

# Read the F-actin Hatched and Uncapsuled curves of curve_raw_relative_density.csv (batch 1).
read_batch1_curves <- function(csv_path) {
  raw_df <- readr::read_csv(csv_path, show_col_types = FALSE)
  missing_cols <- setdiff(c("curve", "group", ANGLE_COLS), names(raw_df))
  if (length(missing_cols) > 0L) {
    stop("Missing required columns in IMG_CURVE_CSV: ", paste(missing_cols, collapse = ", "))
  }
  df <- raw_df |>
    dplyr::filter(curve == "Factin", group %in% names(BATCH1_GROUPS)) |>
    dplyr::transmute(
      group = unname(BATCH1_GROUPS[group]),
      dplyr::across(dplyr::all_of(ANGLE_COLS), as.numeric)
    )
  n_incomplete <- sum(!stats::complete.cases(df[ANGLE_COLS]))
  if (n_incomplete > 0L) {
    stop(n_incomplete, " F-actin curve(s) in IMG_CURVE_CSV have a missing angle value.")
  }
  counts <- table(factor(df$group, levels = BATCH1_GROUPS))
  if (any(counts < 2L)) {
    stop("IMG_CURVE_CSV needs at least two complete F-actin curves per group (got: ",
         paste(names(counts), as.integer(counts), sep = "=", collapse = ", "), ").")
  }
  message("Batch 1 F-actin curves from ", basename(csv_path), ": ",
          paste(GROUPS[names(counts)], as.integer(counts), sep = " = ", collapse = ", "))
  df
}

# Read sheet 1 of Factin_angular_raw.xlsx (batch 2), validate headers and groups, and filter out ignored groups.
read_batch2_curves <- function(xlsx_path) {
  sheets <- readxl::excel_sheets(xlsx_path)
  if (length(sheets) == 0L) {
    stop("No sheets found in IMG_FACTIN_XLSX: ", xlsx_path)
  }
  message("Reading sheet 1 ('", sheets[1], "') from ", basename(xlsx_path),
          " (sheets in workbook: ", paste(sheets, collapse = ", "), ")")

  raw_df <- readxl::read_excel(xlsx_path, sheet = 1L, .name_repair = "minimal")
  norm_names <- vapply(names(raw_df), normalize_col_name, character(1))
  if (anyDuplicated(norm_names)) {
    dup_names <- unique(norm_names[duplicated(norm_names)])
    stop("Duplicate column names after normalization in IMG_FACTIN_XLSX: ", paste(dup_names, collapse = ", "))
  }
  names(raw_df) <- norm_names

  req_cols <- c("group", ANGLE_COLS)
  missing_cols <- setdiff(req_cols, names(raw_df))
  if (length(missing_cols) > 0L) {
    stop("Missing required columns in IMG_FACTIN_XLSX: ", paste(missing_cols, collapse = ", "))
  }

  raw_df <- raw_df |>
    dplyr::select(dplyr::all_of(req_cols)) |>
    dplyr::mutate(
      group = trimws(as.character(group)),
      dplyr::across(dplyr::all_of(ANGLE_COLS), as.numeric)
    )

  # Drop completely blank trailing/separator rows before group validation.
  all_na_angles <- apply(is.na(raw_df[ANGLE_COLS]), 1L, all)
  blank_group   <- is.na(raw_df$group) | !nzchar(raw_df$group)
  raw_df        <- raw_df[!(blank_group & all_na_angles), , drop = FALSE]

  if (any(is.na(raw_df$group) | !nzchar(raw_df$group))) {
    n_missing_grp <- sum(is.na(raw_df$group) | !nzchar(raw_df$group))
    stop("Found ", n_missing_grp, " non-empty row(s) with missing group label in IMG_FACTIN_XLSX.")
  }

  unknown_groups <- setdiff(unique(raw_df$group), names(GROUPS))
  if (length(unknown_groups) > 0L) {
    stop("Unrecognised group label(s) in IMG_FACTIN_XLSX: ", paste(unknown_groups, collapse = ", "))
  }

  raw_counts <- table(factor(raw_df$group, levels = names(GROUPS)))
  message("Raw curve counts: ", paste(names(raw_counts), as.integer(raw_counts), sep = " = ", collapse = ", "))

  df <- raw_df |> dplyr::filter(group %in% names(GROUPS))
  n_incomplete <- sum(!stats::complete.cases(df[ANGLE_COLS]))
  if (n_incomplete > 0L) {
    stop(n_incomplete, " curve(s) in IMG_FACTIN_XLSX have a missing angle value.")
  }

  counts <- table(factor(df$group, levels = names(GROUPS)))
  if (any(counts < 2L)) {
    stop("Every included group needs at least two complete curves in IMG_FACTIN_XLSX (got: ",
         paste(names(counts), as.integer(counts), sep = "=", collapse = ", "), ").")
  }
  message("Batch 2 curves: ", paste(GROUPS[names(counts)], as.integer(counts), sep = " = ", collapse = ", "))
  df
}

read_factin_data <- function(csv_path, xlsx_path) {
  df <- dplyr::bind_rows(
    batch1 = read_batch1_curves(csv_path),
    batch2 = read_batch2_curves(xlsx_path),
    .id = "batch"
  ) |>
    dplyr::mutate(
      batch = factor(batch, levels = names(BATCHES)),
      group = factor(group, levels = names(GROUPS))
    )
  message("Curve counts (batch x group):")
  print(table(BATCHES[as.character(df$batch)], GROUPS[as.character(df$group)]))
  df
}

# Mean and SEM of the relative density at each angle per group, over both batches.
summarise_curves <- function(df) {
  df |>
    tidyr::pivot_longer(dplyr::all_of(ANGLE_COLS), names_to = "angle", values_to = "density") |>
    dplyr::mutate(angle = as.numeric(angle)) |>
    dplyr::group_by(group, angle) |>
    dplyr::summarise(
      n        = dplyr::n(),
      n_batch1 = sum(batch == "batch1"),
      n_batch2 = sum(batch == "batch2"),
      mean = mean(density),
      sem  = stats::sd(density) / sqrt(dplyr::n()),
      .groups = "drop"
    )
}

curve_table <- function(curve_df) {
  curve_df |>
    dplyr::transmute(
      marker = "F-actin",
      group  = unname(GROUPS[as.character(group)]),
      angle_deg = angle,
      n_blastoids = n,
      n_batch1 = n_batch1,
      n_batch2 = n_batch2,
      mean_relative_density = mean,
      sem = sem
    )
}

make_figure <- function(curve_df) {
  data_lo <- min(curve_df$mean - curve_df$sem)
  data_hi <- max(curve_df$mean + curve_df$sem)
  if (data_lo <= Y_LIM[1] || data_hi >= Y_LIM[2]) {
    stop(sprintf("Curve mean +/- SEM range [%.3f, %.3f] does not fit in the y-axis limits [%.2f, %.2f]; widen Y_LIM.",
                 data_lo, data_hi, Y_LIM[1], Y_LIM[2]))
  }
  ggplot2::ggplot(curve_df, ggplot2::aes(x = angle, y = mean, color = group)) +
    ggplot2::geom_hline(yintercept = 1.0, linetype = "dotted", color = "grey45", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.3) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = mean - sem, ymax = mean + sem),
      width = 7, linewidth = 0.28, show.legend = FALSE
    ) +
    ggplot2::geom_line(linewidth = 0.45) +
    ggplot2::geom_point(size = 0.75, stroke = 0) +
    ggplot2::scale_color_manual(values = PALETTE_IMAGING_3GRP, labels = GROUPS, name = NULL) +
    ggplot2::scale_x_continuous(
      breaks = c(-180, 0, 180),
      limits = c(-180, 187.5),
      expand = ggplot2::expansion(mult = c(0.03, 0.03))
    ) +
    ggplot2::scale_y_continuous(
      limits = Y_LIM,
      breaks = Y_LIM,
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(
      nrow = 1,
      override.aes = list(linewidth = 0.5, size = 0.9)
    )) +
    ggplot2::labs(x = "Angle from pole (°)", y = "Relative density", title = "F-actin") +
    ggplot2::theme_bw(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      plot.title           = ggplot2::element_text(size = PT_STRIP, color = "black", hjust = 0, margin = ggplot2::margin(b = 2, unit = "pt")),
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
      legend.location      = "plot",
      legend.key.width     = grid::unit(0.10, "in"),
      legend.key.height    = grid::unit(0.08, "in"),
      legend.key.spacing.x = grid::unit(4, "pt"),
      legend.margin        = ggplot2::margin(0, 0, 0, 0, unit = "pt"),
      legend.box.spacing   = grid::unit(4, "pt"),
      legend.background    = ggplot2::element_blank(),
      legend.key           = ggplot2::element_blank(),
      plot.background      = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background     = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin          = ggplot2::margin(2, 4, 2, 2, unit = "pt")
    )
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 0L) {
    stop("03_factin_angular_curves.R takes no command-line arguments (got: ", paste(args, collapse = " "), ").")
  }
  for (d in c(TAB_DIR, FIG_DIR, LOG_DIR)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  log_path <- file.path(LOG_DIR, "04_imaging_03_factin_angular_curves.log")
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

  csv_path <- trimws(Sys.getenv("IMG_CURVE_CSV", unset = ""))
  if (!nzchar(csv_path) || !file.exists(csv_path)) {
    stop(
      "IMG_CURVE_CSV is not set or file does not exist. Export IMG_CURVE_CSV (or set it in encapsulation_paths.sh) ",
      "pointing to curve_raw_relative_density.csv."
    )
  }
  xlsx_path <- trimws(Sys.getenv("IMG_FACTIN_XLSX", unset = ""))
  if (!nzchar(xlsx_path) || !file.exists(xlsx_path)) {
    stop(
      "IMG_FACTIN_XLSX is not set or file does not exist. Export IMG_FACTIN_XLSX (or set it in encapsulation_paths.sh) ",
      "pointing to Factin_angular_raw.xlsx."
    )
  }

  df <- read_factin_data(csv_path, xlsx_path)
  curve_df <- summarise_curves(df)

  readr::write_csv(curve_table(curve_df), file.path(TAB_DIR, "factin_angular_curves.csv"))
  save_pub_panel(make_figure(curve_df), FIG_DIR, "fig6h_factin_angular_curves", width_in = FIG_W, height_in = FIG_H)

  message("04_imaging F-actin angular curves completed successfully (", nrow(df), " curves).")
}

main()
