#!/usr/bin/env Rscript
# =====================================================================
# R1-2c-i follow-up: are the short-read and long-read gene-level EFFECT SIZES
# close, even where the long-read analysis fails to CALL the gene?
#
# If betas agree but calls do not, the 28.9% overlap reported in the draft
# response is a THRESHOLDING / POWER result, not a disagreement between assays.
# If betas also disagree, the two assays are measuring different things and the
# draft response's explanation is wrong.
#
# Both sides are mashr posterior means; adj.P.Val IS the mashr lfsr in these
# files (verified 2026-11-17 against mashr_posterior_means / mashr_lfsr).
#   SR: nmd_mashr_dge_{at2,dd,fb,mv}_2026.3.10.csv   (25,955 genes)
#   LR: nmd_mashr_lr_dge_{at,dd,fb,mv}_2026.3.10.csv (19,056 genes)
# Call = lfsr < 0.05 & logFC > 0.
# =====================================================================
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
D <- nmd_fig_data()
CT <- c("AT2", "LAE", "FB", "MV")
SR <- c(AT2 = "at2", LAE = "dd", FB = "fb", MV = "mv")
LR <- c(AT2 = "at",  LAE = "dd", FB = "fb", MV = "mv")
sv <- function(x) sub("\\.\\d+$", "", x)

rd <- function(f) {
  d <- fread(f)
  d[, .(gene = sv(ensembl_gene_id_version), logFC, lfsr = adj.P.Val,
        called = as.integer(adj.P.Val < 0.05 & logFC > 0))]
}

all <- rbindlist(lapply(CT, function(ct) {
  s <- rd(file.path(D, sprintf("nmd_mashr_dge_%s_2026.3.10.csv", SR[ct])))
  l <- rd(file.path(D, sprintf("nmd_mashr_lr_dge_%s_2026.3.10.csv", LR[ct])))
  s <- s[!duplicated(gene)]; l <- l[!duplicated(gene)]
  m <- merge(s, l, by = "gene", suffixes = c("_sr", "_lr"))
  m[, ct := ct][]
}))
all[, ct := factor(ct, CT)]

cat("=== universe ===\n")
print(all[, .(shared_genes = .N,
              sr_called = sum(called_sr), lr_called = sum(called_lr),
              both = sum(called_sr & called_lr)), by = ct])
cat(sprintf("\nunion of SR calls across cell types: %s | LR: %s\n",
            format(uniqueN(all[called_sr == 1, gene]), big.mark = ","),
            format(uniqueN(all[called_lr == 1, gene]), big.mark = ",")))

## ---------------------------------------------------------------
## 1. Do the betas agree, on every shared gene?
## ---------------------------------------------------------------
cat("\n\n=== 1. correlation of gene-level logFC, SR vs LR (all shared genes) ===\n")
print(all[, .(n = .N,
              pearson  = round(cor(logFC_sr, logFC_lr), 3),
              spearman = round(cor(logFC_sr, logFC_lr, method = "spearman"), 3),
              slope    = round(coef(lm(logFC_lr ~ logFC_sr))[2], 3)), by = ct])

## ---------------------------------------------------------------
## 2. THE QUESTION: among genes CALLED by short read, what does long read say?
## ---------------------------------------------------------------
cat("\n\n=== 2. among SR-called genes, split by whether LR also called them ===\n")
s <- all[called_sr == 1]
print(s[, .(genes = .N,
            median_logFC_sr = round(median(logFC_sr), 3),
            median_logFC_lr = round(median(logFC_lr), 3),
            pct_lr_logFC_positive = round(100 * mean(logFC_lr > 0), 1),
            median_lr_lfsr = signif(median(lfsr_lr), 3)),
        by = .(ct, lr_call = ifelse(called_lr == 1, "LR called too", "LR did NOT call"))][
        order(ct, lr_call)])

cat("\n  correlation of the betas WITHIN the LR-did-not-call group\n")
cat("  (if these are high, the two assays agree on effect and differ only on threshold):\n")
print(s[called_lr == 0, .(genes = .N,
                          pearson = round(cor(logFC_sr, logFC_lr), 3),
                          spearman = round(cor(logFC_sr, logFC_lr, method = "spearman"), 3)),
        by = ct])

## ---------------------------------------------------------------
## 3. Is the failure to call explained by lfsr sitting just over 0.05,
##    or by the effect actually being absent?
## ---------------------------------------------------------------
cat("\n\n=== 3. why LR did not call them: direction and lfsr, not effect absence? ===\n")
miss <- s[called_lr == 0]
miss[, why := ifelse(logFC_lr <= 0, "wrong direction (logFC <= 0)",
              ifelse(lfsr_lr < 0.05, "impossible", # cannot happen by construction
              ifelse(lfsr_lr < 0.25, "right direction, lfsr 0.05-0.25",
                                     "right direction, lfsr >= 0.25")))]
print(dcast(miss[, .N, by = .(ct, why)], why ~ ct, value.var = "N", fill = 0))

cat("\n  lfsr distribution of the SR-called / LR-not-called genes:\n")
print(miss[, .(genes = .N, q25 = signif(quantile(lfsr_lr, .25), 3),
               median = signif(median(lfsr_lr), 3),
               q75 = signif(quantile(lfsr_lr, .75), 3)), by = ct])

## ---------------------------------------------------------------
## 4. The power explanation: is it about long-read depth per gene?
## ---------------------------------------------------------------
cat("\n\n=== 4. effect size by LR-call status, matched on SR effect size ===\n")
cat("  If LR betas shrink toward 0 only for weakly-changing genes, the gap is\n")
cat("  threshold + power. Deciles of the SHORT-READ logFC among SR-called genes:\n")
s[, sdec := cut(frank(logFC_sr, ties.method = "first"),
                quantile(frank(logFC_sr, ties.method = "first"), 0:5/5),
                labels = 1:5, include.lowest = TRUE), by = ct]
print(dcast(s[, .(median_lr_beta = round(median(logFC_lr), 3)), by = .(ct, sdec)],
            sdec ~ ct, value.var = "median_lr_beta"))
cat("\n  % of those genes the LR analysis calls, by the same SR-effect quintile:\n")
print(dcast(s[, .(pct_lr_called = round(100 * mean(called_lr), 1)), by = .(ct, sdec)],
            sdec ~ ct, value.var = "pct_lr_called"))

## ---------------------------------------------------------------
## 5. Sign concordance overall (a simple, assumption-free summary)
## ---------------------------------------------------------------
cat("\n\n=== 5. sign agreement on all shared genes ===\n")
print(all[, .(genes = .N,
              pct_same_sign = round(100 * mean(sign(logFC_sr) == sign(logFC_lr)), 1)), by = ct])
cat("\n  restricted to genes either assay calls:\n")
print(all[called_sr == 1 | called_lr == 1,
          .(genes = .N, pct_same_sign = round(100 * mean(sign(logFC_sr) == sign(logFC_lr)), 1),
            pct_both_positive = round(100 * mean(logFC_sr > 0 & logFC_lr > 0), 1)), by = ct])

fwrite(all, file.path(nmd_revision_out(), "r12c_i_betas.csv"))
cat("\nwrote r12c_i_betas.csv\n")
