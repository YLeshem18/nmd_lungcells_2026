#!/usr/bin/env Rscript
# Two remaining plan items.
#
# (1) EXPRESSION-MATCHED Q1. Both assays' power scales with expression, so the raw
#     Fisher OR of 7.5-9.6 could be an expression artifact: well-expressed genes are
#     more likely to show BOTH a changed junction and a called NMD isoform. Stratify
#     the 2x2 by gene expression decile and take the Cochran-Mantel-Haenszel OR.
#     The R1-2c(iii) response already reports an expression-matched estimate, so the
#     same reviewer will expect one here.
#
# (2) PARA 100 CROSS-CHECK. The manuscript already states: "Of the 3,736 unique
#     short-read NMD susceptible genes, 62% (2,326) had an NMD susceptible isoform."
#     A reviewer reading (i) and (ii) together will compare our junction overlap to
#     that 62%. Report the three-way picture and verify the published numbers.
suppressPackageStartupMessages({library(data.table)})
# Locate _lib/paths.R relative to THIS script by walking up, so that the code
# tree and the data tree may live in different places. NMD_PROJ is then only
# needed to point at the data (see _lib/paths.R).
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
SP <- nmd_revision_out()
B  <- nmd_proj()
CT <- c("AT2","LAE","FB","MV"); SR <- c(AT2="at2", LAE="dd", FB="fb", MV="mv")
sv <- function(x) sub("\\.[0-9]+$", "", x)

res <- readRDS(file.path(SP, "r12cii_junctions.rds"))
gi  <- fread(file.path(SP, "gene_iso.tsv")); gi[, gene_id := sv(gene_id)]
# long-read gene expression, reused from the R1-2c(iii) table
ex  <- fread(file.path(SP, "r12c_ctspec.csv"))[, .(ct, gene, gene_cpm_dmso)]

splitgenes <- function(v) unique(unlist(strsplit(unique(v), "|", fixed = TRUE)))

## ======================= (1) expression-matched Q1 =======================
cat("=============== EXPRESSION-MATCHED Q1 ===============\n")
cat("Raw Fisher OR vs CMH stratified by gene expression decile.\n")
cat("If the raw OR is an expression artifact, the matched OR collapses toward 1.\n\n")
out1 <- list()
for (ct0 in CT) {
  J <- res[[ct0]]
  gain  <- splitgenes(J[gainA %in% TRUE & has_gene, gene_id])
  gsucc <- splitgenes(J[status == "Success" & has_gene, gene_id])
  gnmd  <- gi[ct == ct0 & n_iso_nmd > 0, gene_id]
  gtest <- gi[ct == ct0, gene_id]
  univ  <- intersect(gsucc, gtest)
  D <- data.table(gene = univ,
                  A = as.integer(univ %in% gain),
                  B = as.integer(univ %in% gnmd))
  D <- merge(D, ex[ct == ct0, .(gene, cpm = gene_cpm_dmso)], by = "gene", all.x = TRUE)
  nmiss <- D[is.na(cpm), .N]
  D <- D[!is.na(cpm)]
  D[, dec := cut(frank(cpm, ties.method = "first"),
                 quantile(frank(cpm, ties.method = "first"), 0:10/10),
                 labels = 1:10, include.lowest = TRUE)]
  raw <- fisher.test(table(factor(D$A,c(1,0)), factor(D$B,c(1,0))))
  tab <- table(factor(D$A,c(1,0)), factor(D$B,c(1,0)), D$dec)
  tab <- tab[,, apply(tab,3,function(m) all(rowSums(m)>0) && all(colSums(m)>0)), drop=FALSE]
  mh  <- mantelhaen.test(tab, exact = FALSE)
  cat(sprintf("  %-4s n=%s (%s dropped, no CPM) | raw OR %.2f (%.2f-%.2f) | expression-matched OR %.2f (%.2f-%.2f) p %.3g\n",
              ct0, format(nrow(D), big.mark=","), format(nmiss, big.mark=","),
              raw$estimate, raw$conf.int[1], raw$conf.int[2],
              mh$estimate, mh$conf.int[1], mh$conf.int[2], mh$p.value))
  # the per-decile detail, so the pattern is visible rather than asserted
  pd <- D[, .(genes=.N, pct_gain=round(100*mean(A),1), pct_nmd=round(100*mean(B),1)), by=dec][order(dec)]
  out1[[ct0]] <- data.table(ct=ct0, raw_OR=round(raw$estimate,2),
                            matched_OR=round(mh$estimate,2),
                            lo=round(mh$conf.int[1],2), hi=round(mh$conf.int[2],2), p=mh$p.value)
  if (ct0 == "AT2") { cat("\n   AT2 per-decile detail (1 = lowest expression):\n"); print(pd); cat("\n") }
}
S1 <- rbindlist(out1); cat("\n"); print(S1)
fwrite(S1, file.path(SP, "r12cii_q1_matched.csv"))

## ======================= (2) para 100 cross-check =======================
cat("\n\n=============== PARA 100 CROSS-CHECK ===============\n")
cat("Manuscript para 100: \"Of the 3,736 unique short-read NMD susceptible genes,\n")
cat("62% (2,326) had an NMD susceptible isoform.\"\n\n")
srg <- list()
for (ct0 in CT) {
  f <- file.path(B, "nmd_fig_data", sprintf("nmd_mashr_dge_%s_2026.3.10.csv", SR[[ct0]]))
  d <- fread(f)
  srg[[ct0]] <- sv(d[adj.P.Val < 0.05 & logFC > 0, ensembl_gene_id_version])
}
sr_union <- unique(unlist(srg))
cat(sprintf("  short-read NMD susceptible genes, union over cell types: %s  (paper: 3,736)\n",
            format(length(sr_union), big.mark=",")))
iso_union <- unique(gi[n_iso_nmd > 0, gene_id])
hit <- intersect(sr_union, iso_union)
cat(sprintf("  of those, carrying an NMD susceptible ISOFORM: %s = %.1f%%  (paper: 2,326 = 62%%)\n",
            format(length(hit), big.mark=","), 100*length(hit)/length(sr_union)))

jun_union <- unique(unlist(lapply(CT, function(ct0)
  splitgenes(res[[ct0]][gainA %in% TRUE & has_gene, gene_id]))))
cat(sprintf("  genes with a junction gaining reads under SMG1i, union: %s\n",
            format(length(jun_union), big.mark=",")))
cat(sprintf("  of the 3,736 short-read genes, carrying a gaining JUNCTION: %s = %.1f%%\n",
            format(length(intersect(sr_union, jun_union)), big.mark=","),
            100*length(intersect(sr_union, jun_union))/length(sr_union)))
cat(sprintf("  of the 3,736, carrying EITHER an NMD isoform or a gaining junction: %s = %.1f%%\n",
            format(length(intersect(sr_union, union(iso_union, jun_union))), big.mark=","),
            100*length(intersect(sr_union, union(iso_union, jun_union)))/length(sr_union)))
cat(sprintf("  of the 3,736, carrying BOTH: %s = %.1f%%\n",
            format(length(Reduce(intersect, list(sr_union, iso_union, jun_union))), big.mark=","),
            100*length(Reduce(intersect, list(sr_union, iso_union, jun_union)))/length(sr_union)))
cat("\n  => the junction evidence RECOVERS part of the 38% that the isoform-level\n")
cat("     analysis alone misses, which is the substantive point for the letter.\n")
