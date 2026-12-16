#!/usr/bin/env Rscript
# 04_imaging: blastoid vs human embryo strain curves, with a permutation test on their medians.
# Reads IMG_STRAIN_XLSX and writes to OUT_ROOT/04_imaging/.
#
# Sheet 1 aligns cases at the last contraction (hatching), sheet 2 at the start of expansion.
# Each sheet holds per-frame strain (any median/IQR columns to its right are ignored); cases are
# split at time resets or dataset changes. A case's hatching point is its last sheet 1 frame, found on sheet 2
# by matching the end of its sheet 1 trajectory.
#
# Cases are interpolated onto a 0.5 h grid within the figure's x range. The plotted median and IQR
# are taken across cases at each grid time with at least MIN_MEDIAN_CASES cases. Test
# (statmod::compareTwoGrowthCurves): the statistic is the mean absolute difference between group
# medians over grid times where both groups have at least MIN_MEDIAN_CASES cases (fixed before
# permuting); labels are permuted across cases.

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
  library(patchwork)
})

out_root_env <- Sys.getenv("OUT_ROOT", unset = "")
OUT_ROOT     <- normalizePath(if (nzchar(out_root_env)) out_root_env else file.path(REPO_ROOT, "output"), mustWork = FALSE)
log_dir_env  <- Sys.getenv("LOG_DIR", unset = "")
LOG_DIR      <- normalizePath(if (nzchar(log_dir_env)) log_dir_env else file.path(REPO_ROOT, "logs"), mustWork = FALSE)

TAB_DIR <- file.path(OUT_ROOT, "04_imaging", "tables")
FIG_DIR <- file.path(OUT_ROOT, "04_imaging", "figs")

ANALYSES <- list(
  hatching = list(
    sheet       = 1L,
    fig_stem    = "fig4c_strain_medians_hatching",
    time_header = "last contraction",
    x_limits    = c(-13.2, 16.0),
    x_breaks    = seq(-10, 15, 5),
    y_limits    = c(-40, 80),
    y_breaks    = seq(-40, 80, 20),
    bracket_y   = 60
  ),
  expansion = list(
    sheet       = 2L,
    fig_stem    = "ed7a_strain_medians_expansion",
    time_header = "start of the expansion",
    x_limits    = c(-5.2, 30.2),
    x_breaks    = seq(0, 30, 10),
    y_limits    = c(-40, 100),
    y_breaks    = seq(-40, 100, 20),
    bracket_y   = 78
  )
)

DATASET_LEVELS   <- names(PALETTE_STRAIN)
MIN_MEDIAN_CASES <- 5L
# Blastoid times sit up to 0.02 h off their 0.5 h steps; snap near-zero stamps to 0.
ZERO_TOL_H       <- 0.02
PERM_N           <- 10000L
PERM_SEED        <- 42L

# Full 3-panel + legend row target: 16.0 cm (w) x 4.0 cm (h).
FIG_W <- 16.0 / 2.54
FIG_H <- 4.0 / 2.54

p_stars <- function(p) {
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
}

label_dataset <- function(x) {
  x <- tolower(trimws(x))
  out <- dplyr::case_when(
    grepl("blastoid", x) ~ "Blastoids",
    grepl("embryo", x)   ~ "Human embryos",
    TRUE                 ~ NA_character_
  )
  if (anyNA(out)) {
    stop("Unrecognised dataset label(s): ", paste(unique(x[is.na(out)]), collapse = ", "))
  }
  factor(out, levels = DATASET_LEVELS)
}

take_block <- function(sheet, first_col, new_names, header_patterns, path) {
  cols <- first_col + seq_along(new_names) - 1L
  header <- tolower(names(sheet)[cols])
  if (max(cols) > ncol(sheet) || !all(mapply(grepl, header_patterns, header))) {
    stop(path, ": block starting at column ", first_col, " has unexpected headers: ",
         paste(names(sheet)[cols], collapse = " | "))
  }
  block <- sheet[, cols]
  names(block) <- new_names
  block |>
    dplyr::filter(dplyr::if_all(dplyr::everything(), ~ !is.na(.x))) |>
    dplyr::mutate(dplyr::across(-dataset, as.numeric), dataset = label_dataset(dataset))
}

# Frames are listed case by case in time order, so a new case starts where the dataset changes or
# the time drops.
number_cases <- function(dataset, time_h) {
  cumsum(c(TRUE, diff(time_h) < 0 | diff(as.integer(dataset)) != 0))
}

read_strain_sheet <- function(path, spec) {
  sheet <- readxl::read_excel(path, sheet = spec$sheet, .name_repair = "minimal")
  path  <- sprintf("%s (sheet %d)", path, spec$sheet)
  starts <- which(grepl("^dataset", tolower(trimws(names(sheet)))))
  if (length(starts) == 0L) {
    stop(path, ": no 'dataset' header column found")
  }
  take_block(
    sheet, starts[1], c("dataset", "time_h", "strain"),
    c("^dataset", paste0("^time.*", spec$time_header), "^strain"), path
  ) |>
    dplyr::mutate(
      case_number = number_cases(dataset, time_h),
      time_h      = ifelse(abs(time_h) < ZERO_TOL_H, 0, time_h)
    )
}

# Sheet 1 frames end at each trajectory's hatching point.
hatching_points_from_sheet1 <- function(frames_hatch) {
  frames_hatch |>
    dplyr::group_by(dataset, case_number) |>
    dplyr::slice_max(time_h, n = 1L, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::select(dataset, case_number, time_h, strain)
}

# Locate each case's hatching point on sheet 2 (expansion) by matching the tail of its sheet 1
# trajectory onto its corresponding sheet 2 trajectory (cases share the same order across sheets).
hatching_points_on_expansion <- function(frames_hatch, frames_exp) {
  rows <- list()
  for (ds in DATASET_LEVELS) {
    f1 <- frames_hatch[frames_hatch$dataset == ds, ]
    f2 <- frames_exp[frames_exp$dataset == ds, ]
    c1s <- sort(unique(f1$case_number))
    c2s <- sort(unique(f2$case_number))
    if (length(c1s) != length(c2s)) {
      stop("Case count mismatch between hatching and expansion sheets for ", ds,
           ": ", length(c1s), " vs ", length(c2s))
    }
    for (k in seq_along(c1s)) {
      d1 <- f1[f1$case_number == c1s[k], ]
      d2 <- f2[f2$case_number == c2s[k], ]
      last_s  <- d1$strain[nrow(d1)]
      last_t1 <- d1$time_h[nrow(d1)]
      cand <- which(abs(d2$strain - last_s) < 1e-4)
      m_check <- min(10L, nrow(d1))
      tail1 <- d1[(nrow(d1) - m_check + 1L):nrow(d1), ]

      best_j <- NA_integer_
      best_hits <- -1L
      for (j in cand) {
        dt <- d2$time_h[j] - last_t1
        hits <- sum(vapply(seq_len(nrow(tail1)), function(r) {
          any(abs(d2$time_h - (tail1$time_h[r] + dt)) < 0.06 &
              abs(d2$strain - tail1$strain[r]) < 0.02)
        }, logical(1)))
        if (hits > best_hits) {
          best_hits <- hits
          best_j <- j
        }
      }
      if (is.na(best_j) || best_hits < min(3L, nrow(d1))) {
        stop("Failed to align hatching point onto expansion sheet for ", ds, " case ", k)
      }
      rows[[length(rows) + 1L]] <- tibble::tibble(
        dataset     = factor(ds, levels = DATASET_LEVELS),
        case_number = c2s[k],
        time_h      = d2$time_h[best_j],
        strain      = d2$strain[best_j]
      )
    }
  }
  dplyr::bind_rows(rows)
}

# Interpolate each case linearly onto the 0.5 h grid within its recorded time range (NA outside).
case_grid <- function(frames, window) {
  grid <- seq(ceiling(window[1] * 2) / 2, floor(window[2] * 2) / 2, by = 0.5)
  cases <- split(frames, list(frames$dataset, frames$case_number), drop = TRUE)
  cases <- cases[vapply(cases, nrow, integer(1)) >= 2L]
  y <- t(vapply(cases, function(d) stats::approx(d$time_h, d$strain, xout = grid, ties = mean)$y,
                numeric(length(grid))))
  colnames(y) <- as.character(grid)
  list(y = y, group = vapply(cases, function(d) as.character(d$dataset[1]), character(1)))
}

# Mean absolute difference between group medians over a pre-selected fixed set of grid columns.
# na.rm guards against the rare permutation where a tail column has zero non-NA cases in one group.
median_gap_fixed <- function(y1, y2) {
  m1 <- apply(y1, 2, stats::median, na.rm = TRUE)
  m2 <- apply(y2, 2, stats::median, na.rm = TRUE)
  ok <- !is.na(m1) & !is.na(m2)
  mean(abs(m1[ok] - m2[ok]))
}

# Median and IQR across cases at each grid time with at least MIN_MEDIAN_CASES cases.
median_curves <- function(cg) {
  dplyr::bind_rows(lapply(DATASET_LEVELS, function(ds) {
    y_ds <- cg$y[cg$group == ds, , drop = FALSE]
    y_ds <- y_ds[, colSums(!is.na(y_ds)) >= MIN_MEDIAN_CASES, drop = FALSE]
    if (ncol(y_ds) == 0L) {
      stop("No grid times meet MIN_MEDIAN_CASES = ", MIN_MEDIAN_CASES, " for ", ds, ".")
    }
    q <- apply(y_ds, 2, stats::quantile, probs = c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
    tibble::tibble(
      dataset = factor(ds, levels = DATASET_LEVELS),
      time_h  = as.numeric(colnames(y_ds)),
      n_cases = colSums(!is.na(y_ds)),
      median  = q[2, ],
      q1      = q[1, ],
      q3      = q[3, ]
    )
  }))
}

median_curve_test <- function(cg, window) {
  y_b <- cg$y[cg$group == "Blastoids", , drop = FALSE]
  y_e <- cg$y[cg$group == "Human embryos", , drop = FALSE]

  keep_obs <- colSums(!is.na(y_b)) >= MIN_MEDIAN_CASES &
              colSums(!is.na(y_e)) >= MIN_MEDIAN_CASES
  tested_cols <- colnames(cg$y)[keep_obs]
  tested_t    <- as.numeric(tested_cols)
  if (length(tested_cols) == 0L) {
    stop("No grid times meet MIN_MEDIAN_CASES = ", MIN_MEDIAN_CASES, " in both groups.")
  }

  y_tested <- cg$y[, tested_cols, drop = FALSE]
  has_data <- rowSums(!is.na(y_tested)) > 0L
  y_tested <- y_tested[has_data, , drop = FALSE]
  grp      <- cg$group[has_data]

  set.seed(PERM_SEED)
  res <- statmod::compareTwoGrowthCurves(grp, y_tested, nsim = PERM_N, fun = median_gap_fixed)

  tibble::tibble(
    statistic           = "mean absolute difference between median curves (% strain)",
    observed            = res$stat,
    window_from         = window[1],
    window_to           = window[2],
    tested_from         = min(tested_t),
    tested_to           = max(tested_t),
    n_grid_times        = length(tested_cols),
    min_cases_per_group = MIN_MEDIAN_CASES,
    n_blastoids         = sum(grp == "Blastoids"),
    n_embryos           = sum(grp == "Human embryos"),
    n_permutations      = PERM_N,
    seed                = PERM_SEED,
    p_value             = res$p.value
  )
}

panel_theme <- function(show_y = FALSE) {
  th <- ggplot2::theme_classic(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
    theme_pub_text() +
    ggplot2::theme(
      plot.title        = ggplot2::element_text(size = PT_TITLE, color = "black", hjust = 0.5, margin = ggplot2::margin(b = 3)),
      axis.title.x      = ggplot2::element_text(size = PT_AXIS_TITLE, color = "black", margin = ggplot2::margin(t = 2)),
      axis.text.x       = ggplot2::element_text(size = PT_AXIS_TEXT, color = "black"),
      axis.line         = ggplot2::element_line(color = "grey25", linewidth = 0.32),
      axis.ticks        = ggplot2::element_line(color = "grey25", linewidth = 0.32),
      axis.ticks.length = grid::unit(2.0, "pt"),
      legend.position   = "none",
      plot.background   = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background  = ggplot2::element_rect(fill = "transparent", color = NA),
      plot.margin       = ggplot2::margin(2, 4, 2, if (show_y) 2 else 4, unit = "pt")
    )
  if (show_y) {
    th + ggplot2::theme(
      axis.title.y = ggplot2::element_text(size = PT_AXIS_TITLE, color = "black", margin = ggplot2::margin(r = 2)),
      axis.text.y  = ggplot2::element_text(size = PT_AXIS_TEXT, color = "black")
    )
  } else {
    th + ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank()
    )
  }
}

common_axes <- function(spec) {
  list(
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.28),
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.28),
    ggplot2::scale_x_continuous(breaks = spec$x_breaks, expand = ggplot2::expansion(0)),
    ggplot2::scale_y_continuous(breaks = spec$y_breaks, expand = ggplot2::expansion(mult = c(0.03, 0))),
    ggplot2::coord_cartesian(xlim = spec$x_limits, ylim = spec$y_limits)
  )
}

# Panel 1 (Blastoids) or Panel 2 (Human embryos): individual traces, hatching points, IQR, median.
build_dataset_panel <- function(frames, medians, hatch_pts, ds, spec, show_y = FALSE) {
  f_sub <- frames[frames$dataset == ds, ]
  m_sub <- medians[medians$dataset == ds, ]
  h_sub <- hatch_pts[hatch_pts$dataset == ds, ]
  n_cases <- length(unique(f_sub$case_number))
  col <- unname(PALETTE_STRAIN[[ds]])

  # Rasterise only the dense faint individual traces at 400 dpi so PPTX stays crisp and fast
  # while keeping axes, medians, IQR ribbons, hatching points, and labels pure editable vector.
  trace_layer <- ggrastr::rasterise(
    ggplot2::geom_line(
      data = f_sub,
      ggplot2::aes(x = time_h, y = strain, group = case_number),
      color = col, alpha = 0.18, linewidth = 0.22
    ),
    dpi = RASTER_DPI
  )

  ggplot2::ggplot() +
    common_axes(spec) +
    trace_layer +
    ggplot2::geom_ribbon(
      data = m_sub,
      ggplot2::aes(x = time_h, ymin = q1, ymax = q3),
      fill = "grey65", alpha = 0.45, color = NA
    ) +
    ggplot2::geom_point(
      data = h_sub,
      ggplot2::aes(x = time_h, y = strain),
      shape = 21, fill = col, color = "white", size = 1.05, stroke = 0.22
    ) +
    ggplot2::geom_line(
      data = m_sub,
      ggplot2::aes(x = time_h, y = median),
      color = "black", linewidth = 0.65
    ) +
    ggplot2::labs(
      title = sprintf("%s (n = %d)", ds, n_cases),
      x     = "Time (h)",
      y     = if (show_y) expression("Strain \u03b5"[D] * " (%)") else NULL
    ) +
    panel_theme(show_y = show_y)
}

# Compare the two median curves with IQR ribbons and bracket the tested window with significance stars.
build_medians_panel <- function(medians, perm, spec) {
  tw        <- c(perm$tested_from, perm$tested_to)
  y_span    <- diff(spec$y_limits)
  tick_drop <- 0.03 * y_span
  star_y    <- spec$bracket_y + 0.015 * y_span

  ggplot2::ggplot(medians, ggplot2::aes(x = time_h)) +
    common_axes(spec) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q1, ymax = q3, fill = dataset),
                         alpha = 0.25, color = NA) +
    ggplot2::geom_line(ggplot2::aes(y = median, color = dataset), linewidth = 0.55) +
    ggplot2::scale_color_manual(values = PALETTE_STRAIN) +
    ggplot2::scale_fill_manual(values = PALETTE_STRAIN) +
    ggplot2::labs(title = "Medians compared", x = "Time (h)", y = NULL) +
    panel_theme(show_y = FALSE) +
    ggplot2::annotate("segment", x = tw[1], xend = tw[2], y = spec$bracket_y, yend = spec$bracket_y, linewidth = 0.35) +
    ggplot2::annotate("segment", x = tw, xend = tw, y = spec$bracket_y, yend = spec$bracket_y - tick_drop, linewidth = 0.35) +
    ggplot2::annotate("text", x = mean(tw), y = star_y, label = p_stars(perm$p_value),
                      vjust = 0, size = PT_AXIS_TEXT / ggplot2::.pt * 1.4, family = FIG_FONT)
}

# Shared legend for the three panels.
build_strain_legend <- function() {
  txt_size <- PT_LEGEND_TXT / ggplot2::.pt
  ys <- c(5, 4, 3, 2, 1)
  labels <- c("Individual trace", "Hatching point", "Median (IQR)", "Blastoids", "Human embryos")
  lbl_df <- data.frame(x = 1.25, y = ys, label = labels, stringsAsFactors = FALSE)

  ggplot2::ggplot() +
    # 5: Individual trace
    ggplot2::annotate("segment", x = 0, xend = 0.95, y = 5, yend = 5,
                      color = "grey60", linewidth = 0.35) +
    # 4: Hatching point
    ggplot2::annotate("point", x = 0.475, y = 4, shape = 21,
                      fill = "grey45", color = "white", size = 1.3, stroke = 0.25) +
    # 3: Median (IQR)
    ggplot2::annotate("rect", xmin = 0, xmax = 0.95, ymin = 2.72, ymax = 3.28,
                      fill = "grey70", alpha = 0.55) +
    ggplot2::annotate("segment", x = 0, xend = 0.95, y = 3, yend = 3,
                      color = "black", linewidth = 0.70) +
    # 2: Blastoids
    ggplot2::annotate("segment", x = 0, xend = 0.95, y = 2, yend = 2,
                      color = unname(PALETTE_STRAIN[["Blastoids"]]), linewidth = 0.65) +
    # 1: Human embryos
    ggplot2::annotate("segment", x = 0, xend = 0.95, y = 1, yend = 1,
                      color = unname(PALETTE_STRAIN[["Human embryos"]]), linewidth = 0.65) +
    ggplot2::geom_text(
      data = lbl_df, ggplot2::aes(x = x, y = y, label = label),
      hjust = 0, vjust = 0.5, size = txt_size, family = FIG_FONT, color = "black"
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 5.2), ylim = c(0.1, 6.2), clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      plot.margin     = ggplot2::margin(2, 2, 2, 4, unit = "pt")
    )
}

assemble_three_panel <- function(p_blast, p_emb, p_med, p_leg) {
  patchwork::wrap_plots(p_blast, p_emb, p_med, p_leg, nrow = 1, widths = c(1, 1, 1, 0.62)) &
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "transparent", color = NA))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 0L) {
    stop("02_strain_permutation.R takes no command-line arguments (got: ", paste(args, collapse = " "), ").")
  }
  path <- trimws(Sys.getenv("IMG_STRAIN_XLSX", unset = ""))
  if (!nzchar(path) || !file.exists(path)) {
    stop("IMG_STRAIN_XLSX is not set or the file does not exist. Set it in encapsulation_paths.sh.")
  }
  for (d in c(TAB_DIR, FIG_DIR, file.path(FIG_DIR, "pptx"), LOG_DIR)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  log_path <- file.path(LOG_DIR, "04_imaging_02_strain_permutation.log")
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

  frames_by_sheet <- lapply(ANALYSES, function(spec) read_strain_sheet(path, spec))
  hatch_pts <- list(
    hatching  = hatching_points_from_sheet1(frames_by_sheet$hatching),
    expansion = hatching_points_on_expansion(frames_by_sheet$hatching, frames_by_sheet$expansion)
  )
  message(sprintf("Matched hatching points: hatching = %d, expansion = %d",
                  nrow(hatch_pts$hatching), nrow(hatch_pts$expansion)))

  p_leg <- build_strain_legend()

  for (name in names(ANALYSES)) {
    spec   <- ANALYSES[[name]]
    frames <- frames_by_sheet[[name]]
    message("\n== ", name, ": ", basename(path), ", sheet ", spec$sheet, " ==")
    window  <- c(ceiling(spec$x_limits[1] * 2) / 2, floor(spec$x_limits[2] * 2) / 2)
    cg      <- case_grid(frames, window)
    medians <- median_curves(cg)
    readr::write_csv(medians, file.path(TAB_DIR, sprintf("strain_median_curves_%s.csv", name)))

    perm <- median_curve_test(cg, window) |>
      dplyr::mutate(analysis = name, .before = 1)
    print(as.data.frame(perm))
    readr::write_csv(perm, file.path(TAB_DIR, sprintf("strain_median_permutation_%s.csv", name)))

    p_blast <- build_dataset_panel(frames, medians, hatch_pts[[name]], "Blastoids",     spec, show_y = TRUE)
    p_emb   <- build_dataset_panel(frames, medians, hatch_pts[[name]], "Human embryos", spec, show_y = FALSE)
    p_meds  <- build_medians_panel(medians, perm, spec)

    save_pub_panel(
      assemble_three_panel(p_blast, p_emb, p_meds, p_leg), FIG_DIR,
      spec$fig_stem,
      width_in = FIG_W, height_in = FIG_H
    )
  }

  message("04_imaging strain permutation analysis completed successfully.")
}

main()
