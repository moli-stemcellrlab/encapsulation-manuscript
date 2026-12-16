# Smoke check for the pre-manuscript conda env: draws a toy lineage panel and exports it with save_pub_panel().
repo_root <- Sys.getenv("REPO_ROOT")
out_root  <- Sys.getenv("OUT_ROOT")
source(file.path(repo_root, "style", "palette_and_theme.R"))
df <- data.frame(
  UMAP1 = c(0.1, 0.4, 0.8, 0.2),
  UMAP2 = c(0.2, 0.7, 0.3, 0.8),
  lineage = factor(c("EPI", "TE", "PrE", "Polar TE"), levels = c("EPI", "PrE", "TE", "Polar TE"))
)
p <- ggplot2::ggplot(df, ggplot2::aes(UMAP1, UMAP2, fill = lineage)) +
  geom_cells() +
  ggplot2::scale_fill_manual(values = PALETTE_LINEAGE[levels(df$lineage)], name = NULL) +
  ggplot2::theme_classic(base_size = PT_AXIS_TEXT, base_family = FIG_FONT) +
  theme_pub_text()
figs_dir <- file.path(out_root, "smoke_figs")
out_pptx <- save_pub_panel(p, figs_dir, "smoke_style_panel", width_in = 2.5, height_in = 2.0)
for (f in c(file.path(figs_dir, "smoke_style_panel.png"), file.path(figs_dir, "smoke_style_panel.pdf"), out_pptx)) {
  stopifnot(file.exists(f), file.info(f)$size > 0)
}
message("pre-manuscript style export OK (.png/.pdf/.pptx)")
