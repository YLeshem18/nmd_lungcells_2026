#!/usr/bin/env Rscript
# A4 (traceability audit, Dec 2026): reproduces the two main-text numbers
#
#   "Genes carrying an NMD susceptible isoform were 4.9-7.1 times more likely to be
#    called NMD susceptible at the gene level"
#   "median 70-98% of that rise"
#
# Both were originally computed in throwaway one-liners and never written to a script,
# which is why the audit could not trace them. This is those one-liners, saved.
#
# UNIVERSE -- this is the point the audit raised, and the odds ratio depends on it:
#   all testable rows        : each cell type uses every gene testable in that cell type
#                              (n = 14,996-15,435 depending on cell type)
#   testable in all four     : the common set across cell types (n = 13,379)
# Both are printed below; the odds ratio differs between them.
#
# Input: r12c_ctspec.csv, written by r12c_iii_ctspec_data.py in this directory.
# Definitions are inherited from that script: a gene "has_called" if >=1 of its isoforms is
# NMD susceptible at the long-read isoform level (mashr lfsr < 0.05 & posterior logFC > 0);
# "gene_called" is the short-read gene-level mashr call on the same criteria; A_g is the
# fraction of the gene's CPM rise under SMG1i carried by its NMD susceptible isoforms.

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

suppressPackageStartupMessages(library(data.table))

SP <- nmd_revision_out()
f  <- file.path(SP, "r12c_ctspec.csv")
if (!file.exists(f))
  stop("missing ", f, " -- run R1-2c-iii/r12c_iii_ctspec_data.py first")
D <- fread(file = f)

stopifnot(all(c("ct", "has_called", "gene_called", "testable_all4", "A_g") %in% names(D)))

cat("=== A4a  odds that a gene is called NMD susceptible at the SHORT-READ gene level,\n")
cat("         for genes WITH vs WITHOUT an NMD susceptible long-read isoform ===\n\n")

for (univ in c("all testable rows", "testable in all four cell types")) {
  X <- if (univ == "all testable rows") D else D[testable_all4 == 1]
  o <- X[, {
    n11 <- sum(has_called == 1 & gene_called == 1)
    n10 <- sum(has_called == 1 & gene_called == 0)
    n01 <- sum(has_called == 0 & gene_called == 1)
    n00 <- sum(has_called == 0 & gene_called == 0)
    ft  <- fisher.test(matrix(c(n11, n10, n01, n00), 2))
    .(genes = .N, OR = round(ft$estimate, 2),
      lo = round(ft$conf.int[1], 2), hi = round(ft$conf.int[2], 2))
  }, by = ct]
  cat(sprintf("  universe: %s\n", univ))
  print(o)
  cat(sprintf("    -> range %.1f-%.1f\n\n", min(o$OR), max(o$OR)))
}

cat("=== A4b  median share of a gene's CPM rise carried by its NMD susceptible isoforms\n")
cat("         (A_g), among genes called NMD susceptible that have >=1 called isoform ===\n\n")
E <- D[!is.na(A_g) & has_called == 1 & gene_called == 1]
m <- E[, .(genes = .N, median_pct = round(100 * median(A_g), 1)), by = ct]
print(m)
cat(sprintf("    -> range %.0f-%.0f%%   (manuscript says 70-98%%)\n", min(m$median_pct), max(m$median_pct)))
