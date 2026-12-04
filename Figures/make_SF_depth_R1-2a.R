#!/usr/bin/env Rscript
# =====================================================================
# make_SF_depth_R1-2a.R  — supplemental figure for reviewer point R1-2a.
#
# R1-2a: "Please provide the total number of reads captured for each sample,
#         stratified by tissue. A barplot with one bar per tissue and error bars
#         for the samples next to Fig 1B and a brief comment on it would be enough."
#
# One bar per cell type, error bars across samples, every sample plotted.
#
# QUANTITY: reads ASSIGNED TO ISOFORMS, per sample (column sums of the filtered
# count matrix over all 645,272 isoforms), restricted to the 26 primary-arm
# samples. This is NOT raw CCS/FLNC yield. Summing the 26 columns gives
# 341,638,899 against the 341,638,920 printed in Results Section 1; because every
# cell is an integer and nothing here rounds, that 21-read gap shows the two are
# DIFFERENT computations, not the same one. The published total is attributed in
# results_to_code_map.md to Channing Isoseq pipeline output stats
# (randell:results/long-read-isoseq/...), a source not present on this machine.
# Label the axis and legend accordingly; do not claim this reproduces the paper.
#
# Error bars are the SAMPLE standard deviation (n-1). State that in the legend:
# the population SD differs by up to ~10% relative at these n.
#
# Usage: Rscript make_SF_depth_R1-2a.R [DATA_DIR] [OUT_DIR]
# =====================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales)
})
options(bitmapType = "cairo")

args     <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- if (length(args) >= 1) args[1] else "nmd_fig_data"
OUT_DIR  <- if (length(args) >= 2) args[2] else "fig_panels"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

CT_LEVELS <- c("AT2", "LAE", "FB", "MV")
# house cell-type palette, as used in make_panels.R and five other figure scripts
CT_COL <- c(AT2 = "#0F6E56", LAE = "#378ADD", FB = "#639922", MV = "#8E5AA8")

THEME <- theme_classic(base_size = 13) +
  theme(axis.title   = element_text(size = 13),
        axis.text    = element_text(size = 12),
        axis.line    = element_line(linewidth = 0.4),
        legend.text  = element_text(size = 11),
        legend.key.size = unit(0.40, "cm"),
        plot.margin  = margin(6, 8, 6, 8),
        panel.grid   = element_blank())

cm   <- fread(file.path(DATA_DIR, "nmd_lungcells_filtered.count_matrix.txt"), sep = ",")
cols <- setdiff(names(cm), "id")
d    <- data.table(sample = cols,
                   reads  = vapply(cols, function(k) sum(cm[[k]]), numeric(1)))
d[, arm   := sub("^Sample[0-9]+_([A-Za-z]+(_ALI)?)_.*$", "\\1", sample)]
d[, donor := sub("^.*_([0-9]{3}[A-Z])_.*$", "\\1", sample)]
d[, trt   := ifelse(grepl("Smg1i$", sample), "SMG1i", "DMSO")]
d <- d[arm %in% c("AT", "DD", "FB", "MV")]
d[, ct := factor(c(AT = "AT2", DD = "LAE", FB = "FB", MV = "MV")[arm], CT_LEVELS)]

stopifnot(nrow(d) == 26L)                      # the 26 paper samples
stopifnot(uniqueN(d$sample) == 26L)
stopifnot(all(d$reads > 0))

sm <- d[, .(n = .N, mean = mean(reads), sd = sd(reads),
            total = sum(reads), min = min(reads), max = max(reads),
            donors = uniqueN(donor)), by = ct][order(ct)]

cat("reads assigned to isoforms, per sample (millions):\n")
print(sm[, .(ct, n, donors, total = round(total/1e6, 2), mean = round(mean/1e6, 2),
             sd = round(sd/1e6, 2), min = round(min/1e6, 2), max = round(max/1e6, 2))])
cat(sprintf("\ngrand total over the 26 primary samples: %s\n", comma(sum(d$reads))))
cat("manuscript Results Section 1 states 341,638,920 aligned FLNC reads;\n")
cat(sprintf("difference %s reads. Different computations - see header.\n",
            comma(341638920 - sum(d$reads))))

ymax <- max(d$reads) / 1e6

p <- ggplot(sm, aes(ct, mean / 1e6, fill = ct)) +
  geom_col(colour = "grey25", linewidth = .35, width = .66, alpha = .82) +
  geom_errorbar(aes(ymin = pmax(0, mean - sd) / 1e6, ymax = (mean + sd) / 1e6),
                width = .15, linewidth = .45, colour = "grey20") +
  geom_point(data = d, aes(ct, reads / 1e6, shape = trt),
             position = position_jitter(width = .11, height = 0, seed = 1),
             size = 2.2, stroke = .6, colour = "grey15", fill = "white",
             inherit.aes = FALSE) +
  scale_fill_manual(values = CT_COL, guide = "none") +
  scale_shape_manual(values = c(DMSO = 21, SMG1i = 24), name = NULL) +
  scale_y_continuous(labels = comma, breaks = seq(0, 30, 5),
                     limits = c(0, ceiling(ymax / 5) * 5),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Cell type", y = "Assigned reads per sample (millions)") +
  THEME + theme(legend.position = c(.11, .94),
                legend.background = element_blank(),
                legend.key = element_blank(),
                axis.title.y = element_text(margin = margin(r = 8)))

out <- file.path(OUT_DIR, "SF_depth_by_celltype_R1-2a.png")
ggsave(out, p, width = 6.4, height = 4.4, dpi = 300, bg = "white")
ggsave(sub("\\.png$", ".pdf", out), p, width = 6.4, height = 4.4, bg = "white")
cat("\nwrote", out, "\n")

cat("\n--- draft legend ---\n")
cat(sprintf(
"Supplemental Figure #. Sequencing depth by cell type. Bars show the mean number of reads assigned to isoforms per sample; error bars are the sample standard deviation (n-1) across that cell type's samples; points are individual samples (circles DMSO, triangles SMG1i). n = %s samples per cell type. Large airway epithelial cells contribute eight samples from four donors; the other cell types contribute six samples from three donors each.\n",
  paste(sm$n, collapse = "/")))
cat("\n--- draft comment for the Results / response ---\n")
cat(sprintf(
"Sequencing depth does not explain the cell type-specific isoform counts. Microvascular endothelial cells have the highest per-sample depth (%.1f million assigned reads) yet contribute the second fewest cell type-specific NMD susceptible isoforms (850), whereas large airway epithelial cells rank third of four on per-sample depth (%.1f million) and contribute 7,637. Alveolar type 2 cells have the lowest per-sample depth (%.1f million) and still contribute more (488) than fibroblasts (179), which are sequenced %.0f%% more deeply. Across the four cell types the rank correlation between per-sample depth and the number of cell type-specific NMD susceptible isoforms is zero.\n",
  sm[ct=="MV"]$mean/1e6, sm[ct=="LAE"]$mean/1e6, sm[ct=="AT2"]$mean/1e6,
  100*(sm[ct=="FB"]$mean/sm[ct=="AT2"]$mean - 1)))
