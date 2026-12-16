# Shared helpers for 03_across_implantation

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

parse_across_variant_arg <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) == 1L && grepl("^--variant=", args[1])) {
    val <- sub("^--variant=", "", args[1])
  } else if (length(args) == 2L && identical(args[1], "--variant")) {
    val <- args[2]
  } else if (length(args) == 1L && !startsWith(args[1], "-")) {
    val <- args[1]
  } else {
    stop("Missing or invalid arguments. Pass --variant <hatched|both> (or positional hatched|both).")
  }
  val <- tolower(trimws(val))
  if (!val %in% c("hatched", "both")) {
    stop("Invalid across-implantation variant: '", val, "' (expected 'hatched' or 'both').")
  }
  val
}

# Set output and log paths for the selected variant ("hatched" or "both").
configure_across_variant <- function(variant, envir = .GlobalEnv) {
  stopifnot(length(variant) == 1L, variant %in% c("hatched", "both"))
  envir$ACROSS_VARIANT <- variant
  envir$ACROSS_OUT_BASE <- if (variant == "hatched") {
    file.path(OUT_ROOT, "03_across_implantation")
  } else {
    file.path(OUT_ROOT, "03_across_implantation", "both")
  }
  envir$ACROSS_LOG_PREFIX <- if (variant == "hatched") {
    "03_across_implantation_"
  } else {
    "03_across_implantation_both_"
  }
  envir$OUT_OBJECTS <- file.path(envir$ACROSS_OUT_BASE, "objects")
  envir$OUT_TABLES  <- file.path(envir$ACROSS_OUT_BASE, "tables")
  envir$OUT_FIGS    <- file.path(envir$ACROSS_OUT_BASE, "figs")
  invisible(variant)
}

# Default to the hatched layout for interactive use (scripts 01-02 override via --variant).
configure_across_variant("hatched")

PRE_OBJECTS        <- file.path(OUT_ROOT, "01_preimplantation", "objects")
POST_OBJECTS       <- file.path(OUT_ROOT, "02_postimplantation", "objects")
POST_TABLES        <- file.path(OUT_ROOT, "02_postimplantation", "tables")
POST_UNCAP_OBJECTS <- file.path(OUT_ROOT, "02_postimplantation", "uncapsuled", "objects")

init_script_log <- function(script_name) {
  for (d in c(OUT_OBJECTS, OUT_TABLES, OUT_FIGS, LOG_DIR)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  log_path <- file.path(LOG_DIR, paste0(ACROSS_LOG_PREFIX, script_name, ".log"))
  con <- file(log_path, open = "wt")
  sink(con, type = "output")
  sink(con, type = "message")
  message(sprintf("[%s] Started: %s (variant=%s, out=%s)",
                  format(Sys.time(), "%Y-%m-%d %H:%M:%S"), script_name, ACROSS_VARIANT, ACROSS_OUT_BASE))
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
