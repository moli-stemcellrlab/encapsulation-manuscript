#!/usr/bin/env Rscript
# Post-create installer for non-conda (CRAN / Bioconductor / GitHub) R packages
# in the pre-preprocessing and pre-manuscript conda environments.
#
# Usage (after activating the target conda environment):
#   Rscript --vanilla 01_preimplantation/env/install_extra_r.R --env pre-preprocessing [--jobs 4] [--force] [--check-only]
#   Rscript --vanilla 01_preimplantation/env/install_extra_r.R --env pre-manuscript    [--jobs 4] [--force] [--check-only]

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

parse_cli <- function(args) {
  opts <- list(
    env = NULL,
    jobs = suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "4"))),
    force = FALSE,
    check_only = FALSE
  )
  if (is.na(opts$jobs) || opts$jobs < 1L) opts$jobs <- 4L

  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a == "--env" && i < length(args)) {
      opts$env <- args[i + 1L]
      i <- i + 2L
    } else if (a == "--jobs" && i < length(args)) {
      opts$jobs <- as.integer(args[i + 1L])
      i <- i + 2L
    } else if (a == "--force") {
      opts$force <- TRUE
      i <- i + 1L
    } else if (a == "--check-only") {
      opts$check_only <- TRUE
      i <- i + 1L
    } else if (a %in% c("-h", "--help")) {
      cat(
        "Usage: Rscript --vanilla install_extra_r.R --env <pre-preprocessing|pre-manuscript> [--jobs N] [--force] [--check-only]\n"
      )
      quit(save = "no", status = 0L)
    } else {
      stop("Unknown argument: ", a)
    }
  }

  valid_envs <- c("pre-preprocessing", "pre-manuscript")
  if (is.null(opts$env) || !(opts$env %in% valid_envs)) {
    stop("Missing or invalid --env (expected one of: ", paste(valid_envs, collapse = ", "), ")")
  }
  if (is.na(opts$jobs) || opts$jobs < 1L) {
    stop("Invalid --jobs value")
  }
  opts
}

EXPECTED_R_VERSION <- c(
  "pre-preprocessing" = "4.3.1",
  "pre-manuscript"    = "4.3.3"
)

SCRIPT_IMPORTS <- list(
  "pre-preprocessing" = c(
    "Matrix", "SingleCellExperiment", "BiocParallel",
    "SoupX", "scDblFinder", "scry", "scran", "bluster",
    "xgboost", "dplyr", "edgeR", "limma"
  ),
  "pre-manuscript" = c(
    "Seurat", "SeuratObject", "SeuratWrappers", "Matrix",
    "SingleCellExperiment", "SummarizedExperiment", "rhdf5",
    "miloR", "scater", "scran", "batchelor", "uwot",
    "caret", "kernlab", "recipes", "bluster", "metapod",
    "harmony", "UCell", "WGCNA", "hdWGCNA",
    "edgeR", "limma", "clusterProfiler", "fgsea",
    "org.Hs.eg.db", "GO.db", "DOSE", "AnnotationDbi", "BiocParallel",
    "readxl", "openssl", "dplyr", "tidyr", "tibble", "data.table",
    "ggplot2", "ggrepel", "patchwork", "RColorBrewer", "scales",
    "ragg", "ggrastr", "officer", "rvg", "systemfonts", "fontquiver", "xml2", "zip",
    "igraph", "MASS", "RhpcBLASctl", "tester"
  )
)

# Packages whose bundled Makefiles can race under parallel `make -j`
SERIAL_MAKE_PKGS <- c("Rhtslib")

# SIL OFL 1.1 Carlito (Calibri metric-compatible open substitute) installed into pre-manuscript
CARLITO_COMMIT <- "605c9f29dd5770762bd7ee8ea8ac4ae7664b2b7b"
CARLITO_FILES <- data.frame(
  src = c(
    "Carlito-Regular.ttf",
    "Carlito-Bold.ttf",
    "Carlito-Italic.ttf",
    "Carlito-BoldItalic.ttf",
    "OFL.txt"
  ),
  dest = c(
    "Carlito-Regular.ttf",
    "Carlito-Bold.ttf",
    "Carlito-Italic.ttf",
    "Carlito-BoldItalic.ttf",
    "Carlito-OFL.txt"
  ),
  sha256 = c(
    "f6418f708baede9789daef5d458c0f53d2a888af9820e8062934e504fedc6595",
    "bb5d20f79b82599ec72983597437373a80f2d2085fa91fc144fd74e876a594db",
    "0b019225e58d702bfedcbd35c21696769f8ee115cb6343f84c2f240312450d1c",
    "b32928186c119599e03ca6a1ffc680fdcb7fac95772f4b95d989cf6cd3861517",
    "58402f82a7c332a700294988fe7554fbb0a63a8d27ccc1ee3bbc640311990a00"
  ),
  stringsAsFactors = FALSE
)

get_installed_field <- function(pkg, field, lib) {
  val <- suppressWarnings(utils::packageDescription(pkg, lib.loc = lib, fields = field))
  if (length(val) != 1L || is.na(val)) return(NA_character_)
  trimws(as.character(val))
}

is_exact_match <- function(row, lib) {
  cur_ver <- get_installed_field(row$package, "Version", lib)
  if (!identical(cur_ver, row$version)) return(FALSE)
  if (identical(row$source, "github")) {
    sha <- sub("^.*@", "", row$ref)
    cur_sha <- get_installed_field(row$package, "RemoteSha", lib)
    if (is.na(cur_sha)) cur_sha <- get_installed_field(row$package, "GithubSHA1", lib)
    if (!identical(cur_sha, sha)) return(FALSE)
  }
  TRUE
}

is_gzip_file <- function(path) {
  if (!file.exists(path)) return(FALSE)
  sz <- file.info(path)$size
  if (is.na(sz) || sz < 100) return(FALSE)
  magic <- readBin(path, what = "raw", n = 2L)
  length(magic) == 2L && identical(magic, as.raw(c(0x1f, 0x8b)))
}

download_tarball <- function(urls, dest) {
  for (u in urls) {
    if (file.exists(dest)) unlink(dest)
    ok <- tryCatch({
      status <- suppressWarnings(
        utils::download.file(u, destfile = dest, mode = "wb", method = "libcurl", quiet = TRUE)
      )
      identical(as.integer(status), 0L) && is_gzip_file(dest)
    }, error = function(e) FALSE)
    if (ok) return(u)
  }
  if (file.exists(dest)) unlink(dest)
  stop("Failed to download tarball from candidate URLs:\n  - ", paste(urls, collapse = "\n  - "))
}

candidate_urls <- function(pkg, ver, source) {
  cran_mirror <- sub("/+$", "", Sys.getenv("CRAN_MIRROR", unset = "https://cloud.r-project.org"))
  bioc_mirror <- sub("/+$", "", Sys.getenv("BIOC_MIRROR", unset = "https://bioconductor.org/packages"))
  fname <- sprintf("%s_%s.tar.gz", pkg, ver)

  if (identical(source, "cran")) {
    return(c(
      sprintf("%s/src/contrib/%s", cran_mirror, fname),
      sprintf("%s/src/contrib/Archive/%s/%s", cran_mirror, pkg, fname)
    ))
  }
  if (grepl("^bioc_[0-9]+\\.[0-9]+$", source)) {
    rel <- sub("^bioc_", "", source)
    return(c(
      sprintf("%s/%s/bioc/src/contrib/%s", bioc_mirror, rel, fname),
      sprintf("%s/%s/bioc/src/contrib/Archive/%s/%s", bioc_mirror, rel, pkg, fname)
    ))
  }
  stop("Unsupported source type '", source, "' for package ", pkg)
}

setup_makevars <- function() {
  # C++11-declared R/Bioconductor packages need gnu++17 when compiled against
  # newer RcppArmadillo / conda C++ headers under R 4.3.
  existing_file <- Sys.getenv("R_MAKEVARS_USER", unset = "")
  lines <- character(0)
  if (nzchar(existing_file) && file.exists(existing_file)) {
    lines <- readLines(existing_file, warn = FALSE)
  }
  if (!any(grepl("^\\s*CXX11STD\\s*=", lines))) {
    lines <- c(lines, "CXX11STD = -std=gnu++17")
  }
  mv_path <- tempfile(pattern = "makevars_", fileext = ".mk")
  writeLines(lines, mv_path)
  mv_path
}

install_one <- function(row, target_lib, tmp_dir, jobs) {
  pkg <- row$package
  ver <- row$version
  src <- row$source
  ref <- row$ref

  makeflags <- if (pkg %in% SERIAL_MAKE_PKGS) "-j1" else paste0("-j", jobs)
  old_mf <- Sys.getenv("MAKEFLAGS", unset = NA_character_)
  Sys.setenv(MAKEFLAGS = makeflags)
  on.exit({
    if (is.na(old_mf)) Sys.unsetenv("MAKEFLAGS") else Sys.setenv(MAKEFLAGS = old_mf)
  }, add = TRUE)

  if (identical(src, "github")) {
    parts <- strsplit(ref, "@", fixed = TRUE)[[1]]
    if (length(parts) != 2L) stop("Invalid GitHub ref for ", pkg, ": ", ref)
    message(sprintf("  [github] %s %s (%s)", pkg, ver, ref))
    remotes::install_github(
      repo = parts[1],
      ref = parts[2],
      upgrade = "never",
      dependencies = FALSE,
      force = TRUE,
      lib = target_lib,
      INSTALL_opts = "--no-multiarch"
    )
  } else {
    urls <- candidate_urls(pkg, ver, src)
    tarball <- file.path(tmp_dir, sprintf("%s_%s.tar.gz", pkg, ver))
    used_url <- download_tarball(urls, tarball)
    message(sprintf("  [%s] %s %s <- %s", src, pkg, ver, used_url))
    utils::install.packages(
      tarball,
      repos = NULL,
      type = "source",
      lib = target_lib,
      dependencies = FALSE,
      INSTALL_opts = "--no-multiarch"
    )
    unlink(tarball)
  }

  if (!is_exact_match(row, target_lib)) {
    got_ver <- get_installed_field(pkg, "Version", target_lib)
    stop(sprintf("Post-install verification failed for %s: expected %s, got %s", pkg, ver, got_ver))
  }
}

file_sha256 <- function(path) {
  con <- file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  res <- paste(as.character(openssl::sha256(con)), collapse = "")
  attributes(res) <- NULL
  tolower(res)
}

refresh_conda_font_cache <- function(conda_prefix, fonts_dir) {
  fc_cache <- file.path(conda_prefix, "bin", "fc-cache")
  if (file.exists(fc_cache)) {
    suppressWarnings(system2(fc_cache, c("-f", fonts_dir), stdout = FALSE, stderr = FALSE))
  }
}

install_carlito_fonts <- function(conda_prefix, force = FALSE) {
  fonts_dir <- file.path(conda_prefix, "fonts")
  dir.create(fonts_dir, recursive = TRUE, showWarnings = FALSE)
  base_url <- sprintf("https://raw.githubusercontent.com/google/fonts/%s/ofl/carlito", CARLITO_COMMIT)
  n_dl <- 0L
  for (i in seq_len(nrow(CARLITO_FILES))) {
    row <- CARLITO_FILES[i, ]
    dest_path <- file.path(fonts_dir, row$dest)
    if (!force && file.exists(dest_path) && identical(file_sha256(dest_path), row$sha256)) {
      next
    }
    url <- sprintf("%s/%s", base_url, row$src)
    tmp_path <- tempfile(pattern = "carlito_", tmpdir = fonts_dir)
    ok <- tryCatch({
      status <- suppressWarnings(
        utils::download.file(url, destfile = tmp_path, mode = "wb", method = "libcurl", quiet = TRUE)
      )
      identical(as.integer(status), 0L) && file.exists(tmp_path)
    }, error = function(e) FALSE)
    if (!ok) {
      if (file.exists(tmp_path)) unlink(tmp_path)
      stop("Failed to download ", row$src, " from ", url)
    }
    got_sha <- file_sha256(tmp_path)
    if (!identical(got_sha, row$sha256)) {
      unlink(tmp_path)
      stop(sprintf("SHA-256 mismatch for %s: expected %s, got %s", row$src, row$sha256, got_sha))
    }
    if (!file.rename(tmp_path, dest_path)) {
      unlink(tmp_path)
      stop("Failed to place verified font file: ", dest_path)
    }
    n_dl <- n_dl + 1L
  }
  refresh_conda_font_cache(conda_prefix, fonts_dir)
  message(sprintf("Carlito fonts in %s: %d installed/updated, %d already exact.",
                  fonts_dir, n_dl, nrow(CARLITO_FILES) - n_dl))
}

verify_carlito_fonts <- function(conda_prefix) {
  fonts_dir <- file.path(conda_prefix, "fonts")
  bad <- character(0)
  for (i in seq_len(nrow(CARLITO_FILES))) {
    row <- CARLITO_FILES[i, ]
    dest_path <- file.path(fonts_dir, row$dest)
    if (!file.exists(dest_path)) {
      bad <- c(bad, paste0(row$dest, " (missing)"))
    } else {
      got_sha <- file_sha256(dest_path)
      if (!identical(got_sha, row$sha256)) {
        bad <- c(bad, sprintf("%s (sha256=%s, expected %s)", row$dest, got_sha, row$sha256))
      }
    }
  }
  if (length(bad) > 0L) {
    stop("Carlito font check failed in ", fonts_dir, ": ", paste(bad, collapse = "; "),
         ". Re-run install_extra_r.R --env pre-manuscript.")
  }
  refresh_conda_font_cache(conda_prefix, fonts_dir)
  systemfonts::reset_font_cache()
  if (!("Carlito" %in% systemfonts::system_fonts()$family)) {
    stop("Carlito TTFs exist in ", fonts_dir, " but systemfonts/fontconfig did not discover family 'Carlito'.")
  }
  message(sprintf("Font check OK: Carlito verified (%d files, systemfonts ready) in %s",
                  nrow(CARLITO_FILES), fonts_dir))
}

verify_environment <- function(manifest, env_name, target_lib) {
  mismatches <- character(0)
  for (i in seq_len(nrow(manifest))) {
    row <- manifest[i, ]
    if (!is_exact_match(row, target_lib)) {
      got_ver <- get_installed_field(row$package, "Version", target_lib)
      if (identical(row$source, "github")) {
        got_sha <- get_installed_field(row$package, "RemoteSha", target_lib)
        if (is.na(got_sha)) got_sha <- get_installed_field(row$package, "GithubSHA1", target_lib)
        mismatches <- c(
          mismatches,
          sprintf("  - %s: expected %s (%s), found version=%s sha=%s",
                  row$package, row$version, row$ref, got_ver, got_sha)
        )
      } else {
        mismatches <- c(
          mismatches,
          sprintf("  - %s: expected %s, found %s", row$package, row$version, got_ver)
        )
      }
    }
  }

  if (length(mismatches) > 0L) {
    stop("Version/SHA check failed for ", env_name, ":\n", paste(mismatches, collapse = "\n"))
  }
  message(sprintf("Version/SHA check OK: all %d pinned extra R packages match in %s", nrow(manifest), env_name))

  # Load namespaces without attaching (avoids enrichR:::.onAttach() network ping on offline nodes)
  import_pkgs <- SCRIPT_IMPORTS[[env_name]]
  failed_imports <- character(0)
  for (p in import_pkgs) {
    ok <- tryCatch(
      suppressPackageStartupMessages(requireNamespace(p, quietly = TRUE)),
      error = function(e) FALSE
    )
    if (!isTRUE(ok)) failed_imports <- c(failed_imports, p)
  }
  if (length(failed_imports) > 0L) {
    stop("Namespace load check failed for ", env_name, ": ", paste(failed_imports, collapse = ", "))
  }
  message(sprintf("Import check OK: all %d packages imported by the analysis scripts loaded cleanly in %s", length(import_pkgs), env_name))

  # Guard against pip reusing a cached rpy2-rinterface wheel compiled against another env's libR.so
  conda_prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
  py_bin <- file.path(conda_prefix, "bin", "python")
  if (file.exists(py_bin)) {
    py_code <- paste(
      "import os",
      "os.environ.setdefault('RENV_CONFIG_AUTOLOADER_ENABLED', 'FALSE')",
      "import rpy2.robjects as ro",
      "ver = ro.r('paste(R.version$major, R.version$minor, sep=\".\")')[0]",
      "print('RPY2_R_VER=' + str(ver))",
      sep = "; "
    )
    py_out <- suppressWarnings(system2(py_bin, c("-s", "-c", shQuote(py_code)), stdout = TRUE, stderr = TRUE))
    ver_line <- grep("^RPY2_R_VER=", py_out, value = TRUE)
    if (length(ver_line) == 0L) {
      stop(
        "Failed to query embedded R version via rpy2 in ", env_name, ":\n",
        paste(utils::tail(py_out, 10L), collapse = "\n")
      )
    }
    rpy2_ver <- sub("^RPY2_R_VER=", "", ver_line[length(ver_line)])
    exp_r <- EXPECTED_R_VERSION[[env_name]]
    if (!identical(rpy2_ver, exp_r)) {
      stop(sprintf(
        paste0(
          "rpy2 embedded R version mismatch in %s: loaded R %s, expected %s. ",
          "This usually happens when pip reuses a cached rpy2-rinterface wheel linked to another env's libR.so. ",
          "Fix with: pip install --no-cache-dir --force-reinstall --no-deps rpy2-rinterface==3.6.2"
        ),
        env_name, rpy2_ver, exp_r
      ))
    }
    message(sprintf("rpy2 bridge check OK: embedded R %s matches %s", rpy2_ver, env_name))
  }
  if (identical(env_name, "pre-manuscript")) {
    verify_carlito_fonts(conda_prefix)
  }
}

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE))

  conda_prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
  if (!nzchar(conda_prefix)) {
    stop("CONDA_PREFIX is not set; activate the target conda environment first.")
  }
  target_lib <- normalizePath(file.path(conda_prefix, "lib", "R", "library"), mustWork = TRUE)
  r_home_lib <- normalizePath(R.home("library"), mustWork = TRUE)
  if (!identical(target_lib, r_home_lib)) {
    stop(
      "Active R library (", r_home_lib, ") does not match CONDA_PREFIX library (", target_lib,
      "). Run with R_HOME=\"$CONDA_PREFIX/lib/R\" and Rscript --vanilla."
    )
  }

  cur_r <- paste(R.version$major, R.version$minor, sep = ".")
  exp_r <- EXPECTED_R_VERSION[[opts$env]]
  if (!identical(cur_r, exp_r)) {
    stop(sprintf(
      "R version mismatch for --env %s: active R is %s, expected %s. Check the active conda environment.",
      opts$env, cur_r, exp_r
    ))
  }

  # Restrict library search strictly to this conda env (never read or write ~/R)
  .libPaths(target_lib)
  Sys.setenv(
    R_LIBS_USER = "/nonexistent",
    R_LIBS = target_lib,
    RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE",
    R_REMOTES_NO_ERRORS_FROM_WARNINGS = "true"
  )
  pkg_cfg <- file.path(conda_prefix, "lib", "pkgconfig")
  if (dir.exists(pkg_cfg)) {
    cur_pc <- Sys.getenv("PKG_CONFIG_PATH", unset = "")
    Sys.setenv(PKG_CONFIG_PATH = if (nzchar(cur_pc)) paste(pkg_cfg, cur_pc, sep = ":") else pkg_cfg)
  }
  options(timeout = max(600, getOption("timeout", 60)))

  script_dir <- get_script_dir()
  manifest_path <- file.path(script_dir, "extra_r_packages.tsv")
  if (!file.exists(manifest_path)) {
    stop("Manifest not found: ", manifest_path)
  }
  full_manifest <- utils::read.delim(
    manifest_path,
    sep = "\t",
    stringsAsFactors = FALSE,
    colClasses = "character",
    na.strings = character(0),
    check.names = FALSE
  )
  manifest <- full_manifest[full_manifest$env == opts$env, , drop = FALSE]
  if (nrow(manifest) == 0L) {
    stop("No packages listed for env '", opts$env, "' in ", manifest_path)
  }

  message(sprintf(
    "Target env: %s (R %s, lib=%s, %d pinned extra packages)",
    opts$env, cur_r, target_lib, nrow(manifest)
  ))

  if (opts$check_only) {
    verify_environment(manifest, opts$env, target_lib)
    return(invisible(NULL))
  }

  mv_path <- setup_makevars()
  old_mv <- Sys.getenv("R_MAKEVARS_USER", unset = NA_character_)
  Sys.setenv(R_MAKEVARS_USER = mv_path)
  on.exit({
    unlink(mv_path)
    if (is.na(old_mv)) Sys.unsetenv("R_MAKEVARS_USER") else Sys.setenv(R_MAKEVARS_USER = old_mv)
  }, add = TRUE)

  tmp_dir <- tempfile(pattern = paste0("extra_r_", opts$env, "_"))
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

  n_installed <- 0L
  n_skipped <- 0L
  for (i in seq_len(nrow(manifest))) {
    row <- manifest[i, ]
    if (!opts$force && is_exact_match(row, target_lib)) {
      n_skipped <- n_skipped + 1L
      next
    }
    message(sprintf("[%d/%d] Installing %s %s ...", i, nrow(manifest), row$package, row$version))
    install_one(row, target_lib, tmp_dir, opts$jobs)
    n_installed <- n_installed + 1L
  }

  message(sprintf(
    "Finished %s: %d installed, %d already exact.",
    opts$env, n_installed, n_skipped
  ))
  if (identical(opts$env, "pre-manuscript")) {
    install_carlito_fonts(conda_prefix, force = opts$force)
  }
  verify_environment(manifest, opts$env, target_lib)
}

main()
