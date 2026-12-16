# Writes synthetic 04_imaging inputs (polar-angle curves, 3-group F-actin workbook, strain workbook) into OUT_ROOT/demo_inputs.
out_root <- Sys.getenv("OUT_ROOT")
demo_dir <- file.path(out_root, "demo_inputs")
dir.create(demo_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(2026)
angles <- seq(-165, 180, by = 15)
rad <- angles * pi / 180
n_per_grp <- 8L
markers <- c("Factin", "Ecad", "YAP1", "b-catenin")
curve_rows <- list()
for (m in markers) {
  for (g in c("Hatched", "Uncap")) {
    for (i in seq_len(n_per_grp)) {
      base_vals <- if (m == "b-catenin") {
        1.10 + 0.14 * cos(rad)
      } else if (g == "Hatched") {
        1.14 + 0.17 * cos(rad)
      } else {
        1.04 + 0.03 * cos(rad)
      }
      vals <- pmin(1.38, pmax(0.90, base_vals + stats::rnorm(length(angles), sd = 0.025)))
      vals <- round(vals, 6)
      row_df <- as.data.frame(as.list(stats::setNames(vals, as.character(angles))), check.names = FALSE)
      row_df <- cbind(data.frame(curve = m, group = g, stringsAsFactors = FALSE), row_df)
      curve_rows[[length(curve_rows) + 1L]] <- row_df
    }
  }
}
curve_df <- do.call(rbind, curve_rows)
readr::write_csv(curve_df, file.path(demo_dir, "demo_curve_raw_relative_density.csv"))

factin3_rows <- list()
for (g in c("Normal_Hatched", "UnCap", "Big_capsule")) {
  for (i in seq_len(n_per_grp)) {
    base_vals <- if (g %in% c("Normal_Hatched", "Big_capsule")) {
      1.14 + 0.11 * cos(rad)
    } else {
      1.04 - 0.03 * cos(rad)
    }
    vals <- round(pmin(1.95, pmax(0.85, base_vals + stats::rnorm(length(angles), sd = 0.025))), 6)
    row_df <- as.data.frame(as.list(stats::setNames(vals, paste0(angles, " deg"))), check.names = FALSE)
    row_df <- cbind(data.frame(group = g, stringsAsFactors = FALSE), row_df)
    factin3_rows[[length(factin3_rows) + 1L]] <- row_df
  }
}
factin3_df <- do.call(rbind, factin3_rows)
writexl::write_xlsx(list(Sheet1 = factin3_df), file.path(demo_dir, "demo_factin_3groups.xlsx"))

set.seed(2026)
t_exp <- seq(0, 18, by = 0.5)
build_sheet_df <- function(frames_list, time_col_name) {
  out <- do.call(rbind, frames_list)
  names(out) <- c("Dataset", time_col_name, "Strain (%)")
  out
}

exp_frames <- list()
hatch_frames <- list()
for (ds in c("Blastoids", "Human embryos")) {
  for (k in seq_len(6L)) {
    case_offset <- (k - 3.5) * 0.6
    s_vals <- if (ds == "Blastoids") {
      -3 + 1.8 * t_exp + 2.5 * sin(t_exp / 2.5) + case_offset + stats::rnorm(length(t_exp), sd = 0.9)
    } else {
      -2 + 0.9 * t_exp + 1.8 * sin(t_exp / 2.5) + case_offset + stats::rnorm(length(t_exp), sd = 0.9)
    }
    s_vals <- round(s_vals, 4)
    t_hatch_end <- 13 + 0.5 * (k - 1L)
    idx_h <- which(abs(t_exp - t_hatch_end) < 1e-6)
    exp_frames[[length(exp_frames) + 1L]] <- data.frame(
      Dataset = ds, Time = t_exp, Strain = s_vals, stringsAsFactors = FALSE
    )
    hatch_frames[[length(hatch_frames) + 1L]] <- data.frame(
      Dataset = ds, Time = t_exp[seq_len(idx_h)] - 8.0, Strain = s_vals[seq_len(idx_h)],
      stringsAsFactors = FALSE
    )
  }
}

s1 <- build_sheet_df(hatch_frames, "Time from last contraction (h)")
s2 <- build_sheet_df(exp_frames, "Time from start of the expansion (h)")
writexl::write_xlsx(list(hatching = s1, expansion = s2), file.path(demo_dir, "demo_strain.xlsx"))
message("Generated synthetic 04_imaging demo inputs in ", demo_dir)
