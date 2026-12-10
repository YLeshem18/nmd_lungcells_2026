#!/usr/bin/env Rscript
# Why does FB call 3,254 gaining junctions and only 44 losing, when every other
# cell type is roughly balanced? Donor parsing is already ruled out (001V/027U/
# 029T parse correctly despite the "_clean" suffix). Look at normalisation,
# dispersion and the logFC distribution, with AT2 alongside as the contrast.
suppressPackageStartupMessages({library(data.table); library(edgeR)})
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

diag_ct <- function(a, label) {
  cat("\n################ ", label, " (", a, ") ################\n", sep = "")
  pc <- fread(file.path(SP, paste0("perind_", a, ".txt")), sep = " ", header = TRUE)
  idcol <- names(pc)[1]; samples <- setdiff(names(pc), idcol)
  num <- as.data.table(lapply(samples, function(s) as.integer(sub("/.*", "", pc[[s]]))))
  setnames(num, samples)
  den <- as.data.table(lapply(samples, function(s) as.integer(sub(".*/", "", pc[[s]]))))
  setnames(den, samples)
  trt <- factor(ifelse(grepl("Smg1i", samples), "SMG1i", "DMSO"), c("DMSO","SMG1i"))
  don <- factor(sub("^.*([0-9]{3}[A-Z])_.*$", "\\1", samples))

  cat("\n-- samples as parsed --\n")
  print(data.table(sample = samples, donor = don, treatment = trt,
                   junction_reads = colSums(num),
                   cluster_reads  = colSums(den)))

  y <- DGEList(counts = as.matrix(num))
  keep <- filterByExpr(y, group = trt)
  cat(sprintf("\njunctions: %s total, %s kept by filterByExpr\n",
              format(nrow(num), big.mark=","), format(sum(keep), big.mark=",")))
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y, method = "TMM")
  cat("\n-- library sizes and TMM factors --\n")
  print(data.table(sample = samples, treatment = trt,
                   lib_size = y$samples$lib.size,
                   norm_factor = round(y$samples$norm.factors, 4),
                   eff_lib = round(y$samples$lib.size * y$samples$norm.factors)))
  cat(sprintf("  mean TMM factor  DMSO %.4f   SMG1i %.4f   ratio %.4f\n",
              mean(y$samples$norm.factors[trt=="DMSO"]),
              mean(y$samples$norm.factors[trt=="SMG1i"]),
              mean(y$samples$norm.factors[trt=="SMG1i"])/mean(y$samples$norm.factors[trt=="DMSO"])))

  design <- model.matrix(~ don + trt)
  cat("\n-- design matrix --\n"); print(design)
  y <- estimateDisp(y, design, robust = TRUE)
  cat(sprintf("\ncommon dispersion %.4f  BCV %.3f\n",
              y$common.dispersion, sqrt(y$common.dispersion)))
  fit <- glmQLFit(y, design, robust = TRUE)
  cat(sprintf("prior df %.2f   (low prior df = unstable, little borrowing)\n", fit$df.prior[1]))
  tt <- as.data.table(topTags(glmQLFTest(fit, coef = ncol(design)), n = Inf)$table)
  cat("\n-- logFC distribution of ALL tested junctions --\n")
  print(round(quantile(tt$logFC, c(.01,.05,.25,.5,.75,.95,.99)), 3))
  cat(sprintf("  median logFC %.3f  (a median far from 0 means the normalisation is shifted)\n",
              median(tt$logFC)))
  cat(sprintf("  FDR<0.05:  %s up, %s down\n",
              format(sum(tt$FDR<0.05 & tt$logFC>0), big.mark=","),
              format(sum(tt$FDR<0.05 & tt$logFC<0), big.mark=",")))
  cat("\n-- same counts WITHOUT donor blocking, as a sensitivity check --\n")
  d2 <- model.matrix(~ trt)
  y2 <- estimateDisp(y, d2, robust = TRUE)
  t2 <- as.data.table(topTags(glmQLFTest(glmQLFit(y2, d2, robust=TRUE), coef=2), n=Inf)$table)
  cat(sprintf("  FDR<0.05:  %s up, %s down   (median logFC %.3f)\n",
              format(sum(t2$FDR<0.05 & t2$logFC>0), big.mark=","),
              format(sum(t2$FDR<0.05 & t2$logFC<0), big.mark=","), median(t2$logFC)))
  invisible(NULL)
}

diag_ct("FB",  "FIBROBLAST  - the anomaly")
diag_ct("AT2", "ALVEOLAR T2 - the contrast")
