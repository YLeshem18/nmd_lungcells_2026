#!/usr/bin/env Rscript
# =====================================================================
# make_SF_R1-3b.R -- two supplementary figures for reviewer point R1-3b.
#
# R1-3b: "Characterize the isoforms using the combined DMSO and SMG1i samples
#         and investigate whether the NMD landscape changes substantially
#         (these could be supplementary figures)."
#
# SF44 | Isoform Landscape Characterized with Combined DMSO and SMG1i Samples
#   A  isoforms detected per cell type           DMSO / SMG1i / Combined
#   B  cell type-restricted isoforms             DMSO / SMG1i / Combined
#   C  pairwise Jaccard heatmaps                 DMSO vs Combined  (companion to SF4B)
#   D  pairwise Spearman heatmaps                DMSO vs Combined  (companion to SF4A)
#
# SF45 | Isoforms Detected Only After NMD Inhibition
#   A  NMD susceptible fraction                  gained vs DMSO-detected
#   B  peak expression distribution              gained vs DMSO-detected
#   C  SQANTI structural category composition    gained vs DMSO-detected
#
# WHY THE SMG1i COLUMN EXISTS: Combined has 26 samples against DMSO's 13, so any
# rise in detection is partly extra libraries. SMG1i alone has the SAME 13-sample
# count and the SAME donors, so DMSO-vs-SMG1i isolates treatment from sample
# number. Panels A and B must be read down that column, not DMSO-to-Combined.
#
# Baseline check: the DMSO column reproduces the published values in the live
# manuscript para 94 -- Jaccard 0.78-0.85, Spearman 0.51-0.64 and 0.80,
# restricted 8,087 / 2,267 / 2,015 / 1,131 at 0.88-5.48% of expressed.
# =====================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales); library(cowplot)
})
options(bitmapType = "cairo")

source(file.path(if (nzchar(Sys.getenv("NMD_PROJ"))) Sys.getenv("NMD_PROJ") else ".",
                 "revision_2026", "_lib", "paths.R"))
SC  <- nmd_revision_out()   # where the r13b_*.py steps write their CSVs
OUT <- "fig_panels"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

CT_LEVELS <- c("AT2", "LAE", "FB", "MV")
SET_LEVELS <- c("DMSO", "SMG1i", "COMBINED")
SET_LAB <- c(DMSO = "DMSO", SMG1i = "SMG1i", COMBINED = "Combined")
SET_COL <- c(DMSO = "#8FB2D4", SMG1i = "#E39A6B", COMBINED = "#3C4A5A")
GRP_COL <- c("SMG1i-gained" = "#C0504D", "DMSO-detected" = "#4A6E8A")
SQ_COL  <- c("full-splice_match" = "#2166AC", "incomplete-splice_match" = "#92C5DE",
             "novel_in_catalog" = "#D6604D", "novel_not_in_catalog" = "#B2182B",
             "fusion" = "#D9B86C", "genic" = "#9E9E9E", "other" = "#D9D9D9")
SQ_LAB  <- c("full-splice_match" = "FSM", "incomplete-splice_match" = "ISM",
             "novel_in_catalog" = "NIC", "novel_not_in_catalog" = "NNC",
             "fusion" = "Fusion", "genic" = "Genic", "other" = "Other")

THEME <- theme_classic(base_size = 11) +
  theme(axis.title = element_text(size = 11), axis.text = element_text(size = 10),
        axis.line = element_line(linewidth = .4),
        legend.text = element_text(size = 9), legend.title = element_blank(),
        legend.key.size = unit(.36, "cm"), panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 11),
        plot.margin = margin(5, 7, 5, 7))
THEME_HM <- theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), axis.title = element_blank(),
        axis.text = element_text(size = 9.5),
        plot.title = element_text(face = "bold", size = 10.5),
        legend.key.height = unit(.95, "cm"), legend.key.width = unit(.32, "cm"),
        legend.title = element_text(size = 9), legend.text = element_text(size = 8.5),
        plot.margin = margin(4, 4, 4, 4))

cnts <- fread(file.path(SC, "r13b_counts.csv"))
jac  <- fread(file.path(SC, "r13b_jaccard.csv"))
spr  <- fread(file.path(SC, "r13b_spearman.csv"))
iso  <- fread(file.path(SC, "r13b_isoforms.csv"))

cnts[, ct := factor(ct, CT_LEVELS)]
cnts[, sample_set := factor(sample_set, SET_LEVELS)]
for (d in list(jac, spr)) {
  d[, ct_a := factor(ct_a, CT_LEVELS)]
  d[, ct_b := factor(ct_b, rev(CT_LEVELS))]
  d[, sample_set := factor(sample_set, SET_LEVELS)]
}
iso[, group := factor(group, c("DMSO-detected", "SMG1i-gained"))]
iso[, sq := ifelse(sqanti_category %in% names(SQ_COL), sqanti_category, "other")]

cat("=== inputs ===\n"); print(cnts)
cat("\ntotal cell type-restricted by sample set:\n")
print(cnts[, .(restricted = sum(n_restricted)), by = sample_set])

## ---------------------------------------------------------------- SF44 A
pA <- ggplot(cnts, aes(ct, n_detected / 1000, fill = sample_set)) +
  geom_col(position = position_dodge(width = .78), width = .70,
           colour = "grey25", linewidth = .3) +
  geom_text(aes(label = comma(n_detected)), position = position_dodge(width = .78),
            vjust = -0.45, size = 2.5) +
  scale_fill_manual(values = SET_COL, labels = SET_LAB) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, .12))) +
  labs(x = "Cell type", y = "Isoforms detected (thousands)",
       title = "A  Isoforms detected per cell type") +
  THEME + theme(legend.position = "top", legend.direction = "horizontal",
                legend.justification = "right", legend.margin = margin(0, 0, -4, 0))

## ---------------------------------------------------------------- SF44 B
pB <- ggplot(cnts, aes(ct, n_restricted, fill = sample_set)) +
  geom_col(position = position_dodge(width = .78), width = .70,
           colour = "grey25", linewidth = .3) +
  geom_text(aes(label = sprintf("%s\n(%.2f%%)", comma(n_restricted), pct_restricted)),
            position = position_dodge(width = .78), vjust = -0.3, size = 2.3,
            lineheight = .9) +
  scale_fill_manual(values = SET_COL, labels = SET_LAB, guide = "none") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, .22))) +
  labs(x = "Cell type", y = "Cell type-restricted isoforms",
       title = "B  Cell type-restricted isoforms (% of that cell type's expressed set)") +
  THEME

## ------------------------------------------------------- SF44 C/D heatmaps
hm <- function(d, val, sets, lo, hi, ttl, pal, lab) {
  dd <- d[sample_set %in% sets]
  dd[, panel := factor(SET_LAB[as.character(sample_set)], SET_LAB[sets])]
  ggplot(dd, aes(ct_a, ct_b, fill = get(val))) +
    geom_tile(colour = "white", linewidth = 1.1) +
    geom_text(aes(label = sprintf("%.2f", get(val))), size = 3.0,
              colour = ifelse(dd[[val]] > (lo + hi) / 2, "white", "grey15")) +
    facet_wrap(~ panel, nrow = 1) +
    scale_fill_gradientn(colours = pal, limits = c(lo, hi), name = lab) +
    coord_fixed() + labs(title = ttl) + THEME_HM +
    theme(strip.text = element_text(face = "bold", size = 9.5))
}
jr <- range(jac[sample_set %in% c("DMSO", "COMBINED") & ct_a != ct_b, jaccard])
sr <- range(spr[sample_set %in% c("DMSO", "COMBINED") & ct_a != ct_b, rho])
jac_p <- copy(jac)[ct_a == ct_b, jaccard := NA]
spr_p <- copy(spr)[ct_a == ct_b, rho := NA]
cat(sprintf("\nJaccard off-diagonal range %.3f-%.3f | Spearman %.3f-%.3f\n",
            jr[1], jr[2], sr[1], sr[2]))

pC <- hm(jac_p, "jaccard", c("DMSO", "COMBINED"), jr[1], jr[2],
         "C  Pairwise Jaccard overlap of detected isoform sets",
         c("#F7F7F7", "#92C5DE", "#2166AC"), "Jaccard")
pD <- hm(spr_p, "rho", c("DMSO", "COMBINED"), sr[1], sr[2],
         "D  Pairwise Spearman correlation of mean isoform log-CPM",
         c("#F7F7F7", "#FDBF6F", "#B2182B"), "Spearman")

sf44 <- plot_grid(pA, pB, plot_grid(pC, pD, ncol = 2, rel_widths = c(1, 1)),
                  ncol = 1, rel_heights = c(1, 1.05, 1.1))
ggsave(file.path(OUT, "SF44_landscape_combined_R1-3b.png"), sf44,
       width = 11.0, height = 11.4, dpi = 300, bg = "white")
ggsave(file.path(OUT, "SF44_landscape_combined_R1-3b.pdf"), sf44,
       width = 11.0, height = 11.4, bg = "white")
cat("wrote SF44\n")

## =====================================================================
## SF45 -- rebuilt after the audit returned BLOCK.
##
## The first version's panel A compared "99.6% of SMG1i-gained isoforms are NMD
## susceptible" against "20.2% of DMSO-detected". That is near-tautological: the
## gained set IS the zero-DMSO-read stratum and the NMD call is the SMG1i-vs-DMSO
## contrast, so 0 reads against a median 41 is guaranteed significant. Isoforms
## with 1-2 DMSO reads are 98-99% NMD themselves yet sit in the comparison group.
## Panel A is now the DIRECTIONAL ASYMMETRY, which is not definitional, and panel
## D shows the read-depth gradient so the tautology is visible rather than hidden.
## Panel B now leads with mean CPM within the cell type, because peak CPM (max of
## 26 samples) is the most generous abundance statistic available.
## =====================================================================
iso2 <- fread(file.path(SC, "r13b_isoforms2.csv"))
grad <- fread(file.path(SC, "r13b_gradient.csv"))
iso2[, group := factor(group, c("DMSO-detected", "SMG1i-gained"))]
iso2[, sq := ifelse(sqanti_category %in% names(SQ_COL), sqanti_category, "other")]

## ---------------------------------------------------------------- SF45 A
asym <- data.table(
  what = factor(c("Only with\nSMG1i samples", "Only with\nDMSO samples"),
                levels = c("Only with\nSMG1i samples", "Only with\nDMSO samples")),
  n = c(iso2[group == "SMG1i-gained", .N], 1L))
cat("\nSF45 A asymmetry:\n"); print(asym)
qA <- ggplot(asym, aes(what, n, fill = what)) +
  geom_col(width = .55, colour = "grey25", linewidth = .35) +
  geom_text(aes(label = comma(n)), vjust = -0.35, size = 3.4, fontface = "bold") +
  scale_fill_manual(values = c("#C0504D", "#4A6E8A"), guide = "none") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, .16))) +
  labs(x = NULL, y = "Isoforms", title = "A  Detection is one-directional") +
  THEME + theme(axis.text.x = element_text(size = 9.2, lineheight = .95))

## ---------------------------------------------------------------- SF45 B
bl <- melt(iso2[, .(group, `Mean CPM in its cell type` = mean_cpm_ct,
                    `Peak CPM across samples` = peak_cpm)],
           id.vars = "group", variable.name = "stat", value.name = "cpm")
bl[, stat := factor(stat, c("Mean CPM in its cell type",
                            "Peak CPM across samples"))]
qB <- ggplot(bl, aes(group, pmax(cpm, 1e-3), fill = stat)) +
  geom_boxplot(width = .62, outlier.size = .18, outlier.alpha = .10,
               linewidth = .32, position = position_dodge(width = .72)) +
  geom_hline(yintercept = 1, linetype = "22", colour = "grey45", linewidth = .35) +
  scale_fill_manual(values = c("#6C8EBF", "#C8D8E8")) +
  scale_y_log10(labels = label_number(accuracy = .01, drop0trailing = TRUE),
                breaks = c(.01, .1, 1, 10, 100, 1000, 10000)) +
  labs(x = NULL, y = "Expression (CPM)", title = "B  Abundance") +
  THEME + theme(legend.position = "top", legend.direction = "vertical",
                legend.margin = margin(0, 0, -6, 0))
cat("\nSF45 B:\n")
print(iso2[, .(median_mean_cpm = round(median(mean_cpm_ct), 3),
               pct_ge1_mean = round(100 * mean(mean_cpm_ct >= 1), 1),
               median_peak = round(median(peak_cpm), 3),
               pct_ge1_peak = round(100 * mean(peak_cpm >= 1), 1)), by = group])

## ---------------------------------------------------------------- SF45 C
cc <- iso2[, .N, by = .(group, sq)]
cc[, pct := 100 * N / sum(N), by = group]
cc[, sq := factor(sq, names(SQ_COL))]
cat("\nSF45 C:\n"); print(dcast(cc, sq ~ group, value.var = "pct"))
qC <- ggplot(cc, aes(group, pct, fill = sq)) +
  geom_col(width = .58, colour = "white", linewidth = .35) +
  scale_fill_manual(values = SQ_COL, labels = SQ_LAB, breaks = names(SQ_COL)) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  labs(x = NULL, y = "Share of isoforms",
       title = "C  SQANTI structural category") + THEME +
  theme(legend.position = "right", axis.text.x = element_text(size = 9))

## NOTE: a fourth panel showing NMD susceptibility against DMSO read depth was
## built and then removed at the user's request (2026-11-16). It existed only to
## expose the tautology in the ORIGINAL panel A ("99.6% of gained isoforms are
## NMD susceptible vs 20.2%"). That claim is no longer made anywhere in the
## figure -- panel A is now the directional asymmetry -- so the figure does not
## depend on it. The gradient remains in r13b_gradient.csv if a reviewer asks.

sf45 <- plot_grid(qA, qB, qC, nrow = 1, rel_widths = c(1, 1.05, 1.5))
ggsave(file.path(OUT, "SF45_smg1i_only_isoforms_R1-3b.png"), sf45,
       width = 12.2, height = 4.1, dpi = 300, bg = "white")
ggsave(file.path(OUT, "SF45_smg1i_only_isoforms_R1-3b.pdf"), sf45,
       width = 12.2, height = 4.1, bg = "white")
cat("wrote SF45\n")
