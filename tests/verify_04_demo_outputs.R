# Checks the 04_imaging outputs produced from the synthetic inputs of make_04_demo_inputs.R.
out_root <- Sys.getenv("OUT_ROOT")
tab_dir <- file.path(out_root, "04_imaging", "tables")
fig_dir <- file.path(out_root, "04_imaging", "figs")
req_files <- c(
  file.path(tab_dir, "permanova_summary.csv"),
  file.path(tab_dir, "supp_table_permanova.csv"),
  file.path(tab_dir, "supp_table_permanova.xlsx"),
  file.path(tab_dir, "strain_median_curves_hatching.csv"),
  file.path(tab_dir, "strain_median_curves_expansion.csv"),
  file.path(tab_dir, "strain_median_permutation_hatching.csv"),
  file.path(tab_dir, "strain_median_permutation_expansion.csv"),
  file.path(tab_dir, "factin_angular_curves.csv"),
  file.path(fig_dir, "fig6d_permanova_curves.png"),
  file.path(fig_dir, "fig6d_permanova_curves.pdf"),
  file.path(fig_dir, "pptx", "fig6d_permanova_curves.pptx"),
  file.path(fig_dir, "fig4c_strain_medians_hatching.png"),
  file.path(fig_dir, "fig4c_strain_medians_hatching.pdf"),
  file.path(fig_dir, "pptx", "fig4c_strain_medians_hatching.pptx"),
  file.path(fig_dir, "ed7a_strain_medians_expansion.png"),
  file.path(fig_dir, "ed7a_strain_medians_expansion.pdf"),
  file.path(fig_dir, "pptx", "ed7a_strain_medians_expansion.pptx"),
  file.path(fig_dir, "fig6h_factin_angular_curves.png"),
  file.path(fig_dir, "fig6h_factin_angular_curves.pdf"),
  file.path(fig_dir, "pptx", "fig6h_factin_angular_curves.pptx")
)
for (f in req_files) stopifnot(file.exists(f), file.info(f)$size > 0)

perm <- utils::read.csv(file.path(tab_dir, "permanova_summary.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(perm) == 4L, all(perm$n_hatched == 8L), all(perm$n_uncapsuled == 8L))
sig_m <- perm$p_holm[perm$marker %in% c("F-actin", "E-cadherin", "YAP1")]
ctrl_m <- perm$p_holm[!(perm$marker %in% c("F-actin", "E-cadherin", "YAP1"))]
stopifnot(length(sig_m) == 3L, all(sig_m < 0.05), length(ctrl_m) == 1L, ctrl_m > 0.05)

for (nm in c("hatching", "expansion")) {
  st <- utils::read.csv(file.path(tab_dir, sprintf("strain_median_permutation_%s.csv", nm)), stringsAsFactors = FALSE)
  stopifnot(nrow(st) == 1L, st$n_blastoids == 6L, st$n_embryos == 6L, st$n_permutations == 10000L, st$p_value < 0.05)
  mc <- utils::read.csv(file.path(tab_dir, sprintf("strain_median_curves_%s.csv", nm)), stringsAsFactors = FALSE)
  stopifnot(
    nrow(mc) > 0L,
    setequal(mc$dataset, c("Blastoids", "Human embryos")),
    all(mc$n_cases >= 5L),
    all(mc$q1 <= mc$median & mc$median <= mc$q3)
  )
}

fa <- utils::read.csv(file.path(tab_dir, "factin_angular_curves.csv"), stringsAsFactors = FALSE)
n_of <- function(g, col) unique(fa[[col]][fa$group == g])
stopifnot(
  nrow(fa) == 3L * 24L,
  setequal(fa$group, c("Hatched", "Uncapsuled", "Big capsule")),
  n_of("Hatched", "n_blastoids") == 16L, n_of("Hatched", "n_batch1") == 8L, n_of("Hatched", "n_batch2") == 8L,
  n_of("Uncapsuled", "n_blastoids") == 16L,
  n_of("Big capsule", "n_blastoids") == 8L, n_of("Big capsule", "n_batch1") == 0L,
  all(fa$n_blastoids == fa$n_batch1 + fa$n_batch2),
  all(fa$sem > 0)
)
peak <- function(g) fa$mean_relative_density[fa$group == g & fa$angle_deg == 0]
stopifnot(peak("Hatched") > peak("Uncapsuled"))
message("04_imaging synthetic demo verified (8 tables + 12 figures)")
