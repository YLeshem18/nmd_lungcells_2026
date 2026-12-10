#!/usr/bin/env Rscript
# A3: "Only 27.8% (LAE) to 51.7% (MV) of cell type-restricted isoforms passed the
# expression filter required for differential testing; those that did were all
# significant."  (Supplemental Results section 1.1.)
#
# TWO RESTRICTED SETS ARE DEFINED IN THE SAME PARAGRAPH and they give different
# answers, so both are reported here:
#   DMSO only       expressed in exactly one cell type across the DMSO samples
#   DMSO + SMG1i    expressed in exactly one cell type across all 26 samples
#
# THE FILTER is applied to a SUBSET of the DGEList with keep.lib.sizes = TRUE.
# Rebuilding a DGEList from the counts matrix instead discards lib.size and
# norm.factors and retains a different number of isoforms.

suppressPackageStartupMessages({library(edgeR)})

# Locate _lib/paths.R relative to THIS script by walking up, so that the code
# tree and the data tree may live in different places.
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  d <- if (length(f)) dirname(normalizePath(f)) else getwd()
  repeat {
    p <- file.path(d, "_lib", "paths.R")
    if (file.exists(p)) { source(p, local = globalenv()); break }
    nd <- dirname(d)
    if (nd == d) stop("cannot locate _lib/paths.R above ", getwd())
    d <- nd
  }
})
B  <- nmd_fig_data()
CT <- c("AT2", "LAE", "FB", "MV")

dge <- readRDS(file.path(B, "dge_isoform_longread_filtered_2026.3.3.rds"))
sa <- as.data.frame(dge$samples); sa$ct <- as.character(sa$ct)
sa$ct[sa$ct == "AT"] <- "AT2"; sa$ct[sa$ct == "DD"] <- "LAE"
sa$treatment <- as.character(sa$treatment); sa$bam <- rownames(sa)
keep26 <- sa$ct %in% CT
cat(sprintf("samples: %d of %d (4 cell types; DD_ALI and DO excluded)\n",
            sum(keep26), nrow(sa)))
cat(sprintf("isoforms in the filtered object: %s\n\n", format(nrow(dge), big.mark = ",")))

## ---- the two restricted sets ----
expressed <- function(trt) sapply(CT, function(ct) {
  i <- which(sa$ct == ct & (if (is.null(trt)) TRUE else sa$treatment == trt))
  rowSums(dge$counts[, sa$bam[i], drop = FALSE] >= 1) >= 1
})
e_dmso <- expressed("DMSO"); e_all <- expressed(NULL)
r_dmso <- rowSums(e_dmso) == 1
r_all  <- rowSums(e_all)  == 1
home_d <- CT[apply(e_dmso, 1, which.max)]
home_a <- CT[apply(e_all,  1, which.max)]

cat(sprintf("restricted under DMSO only     : %s   (supplement: 13,500)\n",
            format(sum(r_dmso), big.mark = ",")))
for (ct in CT) cat(sprintf("    %-4s %s\n", ct, format(sum(r_dmso & home_d == ct), big.mark = ",")))
cat(sprintf("restricted under DMSO + SMG1i  : %s   (supplement:  5,978)\n",
            format(sum(r_all), big.mark = ",")))
for (ct in CT) cat(sprintf("    %-4s %s\n", ct, format(sum(r_all & home_a == ct), big.mark = ",")))

## ---- the DMSO-restricted expression filter ----
idx <- which(keep26 & sa$treatment == "DMSO")
sub <- dge[, sa$bam[idx], keep.lib.sizes = TRUE]          # SUBSET, do not rebuild
kp  <- filterByExpr(sub, group = factor(sa$ct[idx]),
                    min.count = 5, min.total.count = 10)
cat(sprintf("\nfilterByExpr retains %s isoforms   (supplement: 105,938)\n",
            format(sum(kp), big.mark = ",")))

## ---- A3 ----
cat("\n=== share of each cell type's restricted isoforms that passed the filter ===\n")
report <- function(r, home, lbl) {
  p <- sapply(CT, function(ct) {
    i <- r & home == ct
    cat(sprintf("  %-4s %6s restricted -> %6s passed  (%.1f%%)\n", ct,
        format(sum(i), big.mark = ","), format(sum(kp[i]), big.mark = ","),
        100 * sum(kp[i]) / sum(i)))
    100 * sum(kp[i]) / sum(i)
  })
  cat(sprintf("  %s: %.1f%% (%s) to %.1f%% (%s)\n\n", lbl,
              min(p), names(which.min(p)), max(p), names(which.max(p))))
  p
}
cat("-- restricted under DMSO only --\n")
invisible(report(r_dmso, home_d, "range"))
cat("-- restricted under DMSO + SMG1i --\n")
invisible(report(r_all, home_a, "range"))
