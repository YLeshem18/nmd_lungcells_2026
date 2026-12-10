#!/usr/bin/env Rscript
# Rerun Q1 and the para-100 cross-check against the CURRENT manuscript mapping
# (composite "::" gene ids split; 17,142 tested genes, 7,139 NMD susceptible).
# The earlier run used first-gene-only and matched the OLD manuscript values.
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
strip_ver <- function(x) gsub("\\.[0-9]+", "", x)
expand <- function(v) unique(unlist(strsplit(unique(v[!is.na(v)]), "[|:]+")))

gi  <- fread(file.path(SP, "gene_iso_v2.tsv"))
res <- readRDS(file.path(SP, "r12cii_junctions.rds"))
ex  <- fread(file.path(SP, "r12c_ctspec.csv"))[, .(ct, gene, gene_cpm_dmso)]
stopifnot(uniqueN(gi[n_iso_nmd > 0, gene_id]) == 7139L)

cat("=== Q1, recomputed on the current mapping ===\n")
q1 <- list()
for (ct0 in CT) {
  J <- unique(res[[ct0]], by = "intron")
  J[, gene_id := strip_ver(gene_id)]
  gain  <- expand(J[gainA %in% TRUE & has_gene, gene_id])
  gsucc <- expand(J[status == "Success" & has_gene, gene_id])
  gnmd  <- gi[ct == ct0 & n_iso_nmd > 0, gene_id]
  gtest <- gi[ct == ct0, gene_id]
  univ  <- intersect(gsucc, gtest)
  stopifnot(length(univ) > 1000)
  A <- intersect(gain, univ); Bs <- intersect(gnmd, univ)
  n11 <- length(intersect(A,Bs)); n10 <- length(setdiff(A,Bs))
  n01 <- length(setdiff(Bs,A));   n00 <- length(univ) - n11 - n10 - n01
  ft <- fisher.test(matrix(c(n11,n10,n01,n00), 2))
  # expression-matched
  D <- data.table(gene = univ, A = as.integer(univ %in% gain), B = as.integer(univ %in% gnmd))
  D <- merge(D, ex[ct == ct0, .(gene, cpm = gene_cpm_dmso)], by = "gene", all.x = TRUE)[!is.na(cpm)]
  D[, dec := cut(frank(cpm, ties.method="first"),
                 quantile(frank(cpm, ties.method="first"), 0:10/10),
                 labels = 1:10, include.lowest = TRUE)]
  tb <- table(factor(D$A,c(1,0)), factor(D$B,c(1,0)), D$dec)
  tb <- tb[,, apply(tb,3,function(m) all(rowSums(m)>0) && all(colSums(m)>0)), drop=FALSE]
  mh <- mantelhaen.test(tb, exact = FALSE)
  cat(sprintf("  %-4s universe %s | gain %s | NMD %s | overlap %s | Jaccard %.3f | OR %.2f (%.2f-%.2f) | matched OR %.2f (%.2f-%.2f)\n",
      ct0, format(length(univ),big.mark=","), format(length(A),big.mark=","),
      format(length(Bs),big.mark=","), format(n11,big.mark=","),
      n11/length(union(A,Bs)), ft$estimate, ft$conf.int[1], ft$conf.int[2],
      mh$estimate, mh$conf.int[1], mh$conf.int[2]))
  q1[[ct0]] <- data.table(ct=ct0, universe=length(univ), gain=length(A), nmd=length(Bs),
                          overlap=n11, jaccard=round(n11/length(union(A,Bs)),3),
                          OR=round(ft$estimate,2), matched_OR=round(mh$estimate,2))
}
fwrite(rbindlist(q1), file.path(SP, "r12cii_q1_v2.csv"))

cat("\n=== para 100 cross-check, current mapping ===\n")
sr <- unique(unlist(lapply(CT, function(ct0) {
  d <- fread(file.path(B, "nmd_fig_data", sprintf("nmd_mashr_dge_%s_2026.3.10.csv", SR[[ct0]])))
  strip_ver(d[adj.P.Val < 0.05 & logFC > 0, ensembl_gene_id_version])})))
iso <- unique(gi[n_iso_nmd > 0, gene_id])
jun <- unique(unlist(lapply(CT, function(ct0) {
  J <- unique(res[[ct0]], by="intron"); J[, gene_id := strip_ver(gene_id)]
  expand(J[gainA %in% TRUE & has_gene, gene_id])})))
cat(sprintf("  short-read NMD susceptible genes: %s  (manuscript 3,736)\n", format(length(sr),big.mark=",")))
f <- function(s) sprintf("%s = %.1f%%", format(length(s), big.mark=","), 100*length(s)/length(sr))
cat(sprintf("  with an NMD susceptible ISOFORM : %s  (manuscript 2,337 = 63%%)\n", f(intersect(sr,iso))))
cat(sprintf("  with a gaining JUNCTION         : %s\n", f(intersect(sr,jun))))
cat(sprintf("  with EITHER                     : %s\n", f(intersect(sr, union(iso,jun)))))
cat(sprintf("  with BOTH                       : %s\n", f(Reduce(intersect, list(sr,iso,jun)))))
cat(sprintf("  genes with a gaining junction, union over cell types: %s\n", format(length(jun),big.mark=",")))
miss <- setdiff(sr, iso)
cat(sprintf("  of the %s short-read genes WITHOUT an NMD susceptible isoform, %s have a gaining junction\n",
    format(length(miss),big.mark=","), f(intersect(miss, jun))))
