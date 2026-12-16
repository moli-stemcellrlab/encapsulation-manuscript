# Shared helpers for 02_postimplantation

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)))
  }
  normalizePath(getwd(), mustWork = FALSE)
}

SCRIPT_DIR <- get_script_dir()
REPO_ROOT  <- normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE)

out_root_env <- Sys.getenv("OUT_ROOT", unset = "")
OUT_ROOT     <- normalizePath(if (nzchar(out_root_env)) out_root_env else file.path(REPO_ROOT, "output"), mustWork = FALSE)
log_dir_env  <- Sys.getenv("LOG_DIR", unset = "")
LOG_DIR      <- normalizePath(if (nzchar(log_dir_env)) log_dir_env else file.path(REPO_ROOT, "logs"), mustWork = FALSE)
ref_dir_env  <- Sys.getenv("REF_DIR", unset = "")
REF_DIR      <- normalizePath(if (nzchar(ref_dir_env)) ref_dir_env else file.path(REPO_ROOT, "references"), mustWork = FALSE)
zhao_env     <- Sys.getenv("ZHAO_REF_DIR", unset = "")
ZHAO_REF_DIR <- normalizePath(if (nzchar(zhao_env)) zhao_env else file.path(REF_DIR, "zhao_2025"), mustWork = FALSE)

# Read10X() needs the plain 10x file names, so GEO-prefixed copies are linked under those names first.
read_10x_counts <- function(data_dir) {
  files <- c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
  if (all(file.exists(file.path(data_dir, files)))) {
    return(Seurat::Read10X(data.dir = data_dir))
  }
  link_dir <- tempfile("read10x_")
  dir.create(link_dir)
  on.exit(unlink(link_dir, recursive = TRUE), add = TRUE)
  for (f in files) {
    hit <- file.path(data_dir, f)
    if (!file.exists(hit)) {
      hit <- list.files(data_dir, pattern = paste0("_", gsub(".", "\\.", f, fixed = TRUE), "$"), full.names = TRUE)
      if (length(hit) != 1L) {
        stop(sprintf("Expected one %s (or *_%s) in %s; found %s", f, f, data_dir,
                     if (length(hit)) paste(basename(hit), collapse = ", ") else "none"))
      }
    }
    file.symlink(normalizePath(hit), file.path(link_dir, f))
  }
  Seurat::Read10X(data.dir = link_dir)
}

parse_post_sample_arg <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) == 1L && grepl("^--sample=", args[1])) {
    val <- sub("^--sample=", "", args[1])
  } else if (length(args) == 2L && identical(args[1], "--sample")) {
    val <- args[2]
  } else if (length(args) == 1L && !startsWith(args[1], "-")) {
    val <- args[1]
  } else {
    stop("Missing or invalid arguments. Pass --sample <hatched|uncapsuled> (or positional hatched|uncapsuled).")
  }
  val <- tolower(trimws(val))
  if (!val %in% c("hatched", "uncapsuled")) {
    stop("Invalid postimplantation sample: '", val, "' (expected 'hatched' or 'uncapsuled').")
  }
  val
}

assert_no_cli_args <- function(script_name, args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) > 0L) {
    stop(
      script_name, " takes no command-line arguments (got: ",
      paste(args, collapse = " "), ")."
    )
  }
  invisible(NULL)
}

# Map sample name to Cell Ranger folder (Treatment/Control) and output/log paths.
# Hatched writes to output/02_postimplantation/; Uncapsuled writes under uncapsuled/.
configure_post_sample <- function(sample, envir = .GlobalEnv) {
  sample <- tolower(trimws(as.character(sample)))
  if (length(sample) != 1L || !sample %in% c("hatched", "uncapsuled")) {
    stop("Invalid postimplantation sample: '", paste(sample, collapse = " "), "' (expected 'hatched' or 'uncapsuled').")
  }
  envir$POST_SAMPLE       <- sample
  envir$POST_SAMPLE_RAW   <- if (sample == "hatched") "Treatment" else "Control"
  envir$POST_SAMPLE_LABEL <- if (sample == "hatched") "Hatched" else "Uncapsuled"
  envir$POST_OUT_BASE     <- if (sample == "hatched") {
    file.path(OUT_ROOT, "02_postimplantation")
  } else {
    file.path(OUT_ROOT, "02_postimplantation", sample)
  }
  envir$POST_LOG_PREFIX   <- if (sample == "hatched") {
    "02_postimplantation_"
  } else {
    paste0("02_postimplantation_", sample, "_")
  }
  envir$OUT_OBJECTS <- file.path(envir$POST_OUT_BASE, "objects")
  envir$OUT_TABLES  <- file.path(envir$POST_OUT_BASE, "tables")
  envir$OUT_FIGS    <- file.path(envir$POST_OUT_BASE, "figs")
  invisible(sample)
}

# Default to the top-level (Hatched) output layout; scripts 01-03 override via --sample.
configure_post_sample("hatched")

init_script_log <- function(script_name) {
  for (d in c(OUT_OBJECTS, OUT_TABLES, OUT_FIGS, LOG_DIR)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  log_path <- file.path(LOG_DIR, paste0(POST_LOG_PREFIX, script_name, ".log"))
  con <- file(log_path, open = "wt")
  sink(con, type = "output")
  sink(con, type = "message")
  message(sprintf("[%s] Started: %s (sample=%s, out=%s)",
                  format(Sys.time(), "%Y-%m-%d %H:%M:%S"), script_name, POST_SAMPLE, POST_OUT_BASE))
  con
}

close_script_log <- function(con) {
  try({
    cat("\n== Session info ==\n")
    print(utils::sessionInfo())
  }, silent = TRUE)
  try(sink(type = "message"), silent = TRUE)
  try(sink(type = "output"), silent = TRUE)
  try(close(con), silent = TRUE)
}

LINEAGE_PLOT_ORDER <- c("EPI", "Hypoblast", "TE", "CTB", "STB", "EVT", "Amnion")

# Order observed lineages by preferred display order, sorting any extras deterministically.
order_lineages <- function(present, preferred = LINEAGE_PLOT_ORDER) {
  present <- unique(stats::na.omit(as.character(present)))
  c(intersect(preferred, present), sort(setdiff(present, preferred), method = "radix"))
}

# Harmonize Zhao reference labels into postimplantation display names.
standardize_lineage_post <- function(x) {
  vals <- trimws(as.character(x))
  dplyr::case_when(
    is.na(vals) | !nzchar(vals) ~ "Ambiguous",
    vals %in% c("Epiblast", "EPI") ~ "EPI",
    vals %in% c("Hypoblast", "HYO", "PrE") ~ "Hypoblast",
    vals %in% c("Polar_TE", "Polar TE") ~ "Polar TE",
    vals %in% c("Ambiguous", "low_cor", "nb_failed") ~ "Ambiguous",
    TRUE ~ vals
  )
}

# Published marker spreadsheets fetched by ./fetch_references.sh (used by 04_manual_annotation.R).
POST_MARKER_MANIFEST <- list(
  xiang = list(
    filename = "41586_2019_1875_MOESM6_ESM.xlsx",
    label    = "Xiang et al. (2020) S4.1",
    sha256   = "9a75f5b18e709eebbe36bd7efab28affeee57e05b784358d35fb2e523f2860be"
  ),
  zhao = list(
    filename = "41592_2024_2493_MOESM5_ESM.xls",
    label    = "Zhao et al. (2025)",
    sha256   = "48e2ad056bb389d7b8d2de497a2216d82f8be3aafb008c9d43f18e5b2f214a39"
  )
)

resolve_marker_spreadsheets <- function() {
  lapply(POST_MARKER_MANIFEST, function(entry) {
    path <- file.path(REF_DIR, entry$filename)
    if (!file.exists(path) || dir.exists(path) || !isTRUE(file.info(path)$size > 0)) {
      stop(
        "Missing marker spreadsheet ", path, " (", entry$label,
        "). Run ./fetch_references.sh (or ./run_all.sh --fetch-refs) first."
      )
    }
    con <- file(path, open = "rb")
    on.exit(close(con), add = TRUE)
    actual <- tolower(paste0(as.character(openssl::sha256(con)), collapse = ""))
    expected <- tolower(trimws(entry$sha256))
    if (!identical(actual, expected)) {
      stop(sprintf(
        "SHA-256 mismatch for %s: got %s, expected %s. Re-run ./fetch_references.sh --force.",
        path, actual, expected
      ))
    }
    message(sprintf("Marker spreadsheet OK (%s): %s", basename(path), path))
    path
  })
}
