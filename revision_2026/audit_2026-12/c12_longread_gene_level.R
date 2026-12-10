#!/usr/bin/env Rscript
# Long-read gene-level differential expression: how many genes were tested, how many
# were called NMD susceptible, and how the gene-level effect sizes compare with the
# short-read gene-level results.
#
# Supports the main-text sentence on long-read gene-level calls and the
# short-read/long-read effect-size correlation. This script computes and reports;
# it makes no claim about what any document says.
#
# DEFINITIONS
#   tested          every gene present in the long-read gene-level mashr table
#   NMD susceptible adj.P.Val < 0.05 and logFC > 0, where adj.P.Val IS the mashr lfsr
#   union           a gene called in at least one of the four cell types
#   gene identity   ensembl_gene_id_version with the version suffix removed. Composite
#                   "A::B" identifiers, which SQANTI assigns to readthrough and fusion
#                   isoforms, are left intact and counted as one entity.
#   correlation     Spearman on posterior log fold changes, over genes present in both
#                   the short-read and long-read tables
#
# NOTE ON FILE CODES: the long-read tables use "at" for AT2; the short-read tables use
# "at2". Mixing them silently reads the wrong file or fails in fread.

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

B    <- nmd_fig_data()
CT   <- c(AT2 = "at2", LAE = "dd", FB = "fb", MV = "mv")   # short-read codes
CTLR <- c(AT2 = "at",  LAE = "dd", FB = "fb", MV = "mv")   # long-read codes
sv   <- function(x) sub("[.][0-9]+$", "", x)
rd   <- function(p) fread(file = p)      # file= : the project path contains a space

lr <- lapply(CTLR, function(s) {
  d <- rd(file.path(B, sprintf("nmd_mashr_lr_dge_%s_2026.3.10.csv", s)))
  d[, .(gene = sv(ensembl_gene_id_version), logFC, lfsr = adj.P.Val)]
})
names(lr) <- names(CTLR)

cat("=== long-read gene level ===\n")
for (ct in names(CTLR))
  cat(sprintf("  %-4s tested %-8s NMD susceptible %s\n", ct,
      format(nrow(lr[[ct]]), big.mark = ","),
      format(lr[[ct]][lfsr < 0.05 & logFC > 0, .N], big.mark = ",")))
u <- unique(unlist(lapply(names(CTLR),
       function(ct) lr[[ct]][lfsr < 0.05 & logFC > 0, gene])))
cat(sprintf("  union across cell types: %s\n", format(length(u), big.mark = ",")))

cat("\n=== Spearman, short-read vs long-read gene logFC ===\n")
rho <- c()
for (ct in names(CT)) {
  s <- rd(file.path(B, sprintf("nmd_mashr_dge_%s_2026.3.10.csv", CT[[ct]])))
  s <- s[, .(gene = sv(ensembl_gene_id_version), sr = logFC)][!duplicated(gene)]
  l <- lr[[ct]][, .(gene, lrv = logFC)][!duplicated(gene)]
  m <- merge(s, l, by = "gene")
  r <- cor(m$sr, m$lrv, method = "spearman"); rho <- c(rho, r)
  cat(sprintf("  %-4s n=%-8s rho=%.4f\n", ct, format(nrow(m), big.mark = ","), r))
}
cat(sprintf("  range %.4f - %.4f\n", min(rho), max(rho)))
