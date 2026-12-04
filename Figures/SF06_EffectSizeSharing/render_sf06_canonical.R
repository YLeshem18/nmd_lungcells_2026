#!/usr/bin/env Rscript
# SF6 — Effect-size sharing at gene and isoform resolution, under the donor-number control.
#
# Keeps the published SF6 format: one mashr get_pairwise_sharing heatmap per resolution,
# gene on the left and isoform on the right, cells annotated with the sharing fraction on a
# white-to-blue ramp fixed to [0, 1]. What changes is the VALUES -- these are the mean across
# the four leave-one-LAE-donor-out refits, so the panel shows sharing at three donors per
# cell type rather than at LAE's four (reviewer 3, item 9).
#
# Pass --arm baseline to render the published all-donor values in the same format.
#
# NO EXPLANATORY TEXT IS DRAWN ON THE IMAGE. The published script carried a subtitle
# ("Same sign & within 2-fold magnitude (lfsr < 0.05)"); that belongs in the legend, which
# lives in figure_sf06_effect_size_sharing_legend.md. Title and axis labels only.
#
# Run data_export.R first.
# Output: figure_sf06_effect_size_sharing.{pdf,png}
source(file.path(if (nzchar(Sys.getenv("NMD_PROJ"))) Sys.getenv("NMD_PROJ") else ".",
                 "revision_2026", "_lib", "paths.R"))
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
ARM  <- if ("--arm" %in% args) args[which(args == "--arm") + 1L] else "loo_mean"
stopifnot(ARM %in% c("loo_mean", "baseline"))

HERE  <- file.path(nmd_proj(), "Figures", "SF06_EffectSizeSharing")
CELLS <- c("LAE", "AT2", "FB", "MV")
CSV   <- file.path(HERE, "data_pairwise_sharing_donor_control.csv")
if (!file.exists(CSV)) stop("missing ", CSV, "\n  Run data_export.R first.", call. = FALSE)

d <- fread(CSV)[arm == ARM]
stopifnot(nrow(d) == 32L)                       # 2 levels x 4 x 4
d[, CT1 := factor(CT1, levels = CELLS)][, CT2 := factor(CT2, levels = CELLS)]

panel <- function(lv, title) {
  x <- d[level == lv]
  stopifnot(nrow(x) == 16L)
  ggplot(x, aes(x = CT1, y = CT2, fill = sharing)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.2f", sharing),
                  # Contrast flips with the fill, as in the published panel.
                  color = sharing > 0.6),
              size = 4, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey20")) +
    scale_fill_gradient(low = "white", high = "#185FA5",
                        limits = c(0, 1), name = "Sharing") +
    labs(title = title, x = NULL, y = NULL) +
    coord_equal() +
    theme_minimal(base_size = 13) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
          axis.text.y = element_text(face = "bold"),
          panel.grid  = element_blank(),
          plot.title  = element_text(face = "bold", hjust = 0.5))
}

p <- panel("gene", "Gene level") + panel("isoform", "Isoform level") +
  plot_layout(guides = "collect") & theme(legend.position = "right")

ggsave(file.path(HERE, "figure_sf06_effect_size_sharing.pdf"), p,
       width = 10, height = 4.8, device = cairo_pdf)
ggsave(file.path(HERE, "figure_sf06_effect_size_sharing.png"), p,
       width = 10, height = 4.8, dpi = 300, bg = "white")
cat("wrote figure_sf06_effect_size_sharing.{pdf,png}  (arm =", ARM, ")\n")

for (lv in c("gene", "isoform")) {
  x <- d[level == lv & CT1 != CT2]
  cat(sprintf("  %-7s LAE comparisons %.0f-%.0f%%   AT2/FB/MV trio %.0f-%.0f%%\n", lv,
      min(100 * x[CT1 == "LAE" | CT2 == "LAE", sharing]),
      max(100 * x[CT1 == "LAE" | CT2 == "LAE", sharing]),
      min(100 * x[CT1 != "LAE" & CT2 != "LAE", sharing]),
      max(100 * x[CT1 != "LAE" & CT2 != "LAE", sharing])))
}
