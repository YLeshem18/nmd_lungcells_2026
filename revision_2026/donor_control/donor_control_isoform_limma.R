#!/usr/bin/env Rscript
# R3-9, LIMMA ARM: does LAE's dominance of cell type-specific NMD isoforms survive
# dropping LAE from four donors to three, when the calls are made WITHOUT mashr?
#
# WHY THIS EXISTS SEPARATELY FROM donor_control_isoform.R. Part of the reviewer's
# objection is that mashr "inherently increases sharing", so a donor control run
# inside mashr cannot answer it on its own. Here NMD susceptibility is called from
# the per-cell-type limma contrasts with BH adjustment, so neither the baseline nor
# the leave-one-out depends on the shrinkage step at all.
#
#   NMD susceptible    = adj.P.Val < 0.05 and logFC > 0 in that cell type's contrast
#   cell type-specific = called in exactly one of the four cell types
#
# NOTE ON THE CALL SCALE. These counts are NOT comparable to the mashr arm's and
# must never be quoted beside them as if they were: BH across isoforms within a
# cell type and mashr's lfsr across cell types are different error rates over
# different populations. The baseline here is 11,036 LAE-specific isoforms against
# mashr's 7,637. What transfers between the two arms is the DIRECTION and rough
# size of the leave-one-out change, not the counts.
#
# Everything upstream of the call is identical to the mashr arm: same filtered
# DGEList, same 162,800 isoforms held fixed across all five fits, same design,
# same within-donor blocking, same contrasts.
suppressMessages({library(data.table); library(edgeR); library(limma)})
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

cells <- c("LAE", "AT2", "FB", "MV")          # LAE (DD) is the reference level
dge   <- readRDS(file.path(nmd_fig_data(), "dge_isoform_longread_filtered_2026.3.3.rds"))
M     <- dge$counts
meta  <- data.table(skey  = colnames(dge),
                    cell  = as.character(dge$samples$ct),
                    donor = as.character(dge$samples$id),
                    treat = as.character(dge$samples$treatment))
stopifnot(nrow(meta) == ncol(M), nrow(M) == 162800L, ncol(M) == 26L,
          setequal(meta$cell, cells), identical(colnames(M), meta$skey))
comp <- table(meta$cell, meta$treat)
stopifnot(all(comp[c("AT2","FB","MV"), ] == 3), all(comp["LAE", ] == 4))

run_one <- function(drop_donor = NA) {
  keeprow <- if (is.na(drop_donor)) rep(TRUE, nrow(meta)) else
             !(meta$cell == "LAE" & meta$donor == drop_donor)
  m   <- meta[keeprow, ]                      # explicit ROW subset
  cnt <- M[, keeprow, drop = FALSE]
  stopifnot(identical(colnames(cnt), m$skey))

  m[, cell_type := factor(cell,  levels = cells)]
  m[, treatment := factor(treat, levels = c("DMSO", "Smg1i"))]
  des <- model.matrix(~ cell_type + treatment + cell_type:treatment, data = m)
  stopifnot(nrow(des) == ncol(cnt), qr(des)$rank == ncol(des))

  d   <- calcNormFactors(DGEList(cnt), method = "TMM")
  v   <- voom(d, des)
  cf  <- duplicateCorrelation(v, des, block = m$donor)
  fit <- eBayes(lmFit(v, des, block = m$donor, correlation = cf$consensus.correlation))

  cn <- make.names(colnames(des)); colnames(fit$coefficients) <- cn
  C <- sapply(cells, function(ct) {
    x <- setNames(numeric(length(cn)), cn); x["treatmentSmg1i"] <- 1
    ix <- make.names(paste0("cell_type", ct, ":treatmentSmg1i"))
    if (ix %in% cn) x[ix] <- 1
    x
  })
  stopifnot(identical(colnames(C), cells))
  fit2 <- eBayes(contrasts.fit(fit, C))

  susc <- sapply(cells, function(ct) {
    tt <- topTable(fit2, coef = ct, number = Inf, sort.by = "none")
    tt$adj.P.Val < 0.05 & tt$logFC > 0
  })
  colnames(susc) <- cells
  n_ct <- rowSums(susc); spec <- n_ct == 1
  list(drop = if (is.na(drop_donor)) "none" else drop_donor,
       n_libraries = ncol(cnt), n_isoforms = nrow(susc),
       consensus_correlation = cf$consensus.correlation,
       n_susceptible = colSums(susc), union = sum(n_ct >= 1),
       n_specific = sum(spec),
       specific_by_cell = sapply(cells, function(ct) sum(spec & susc[, ct])))
}

fmt <- function(r) {
  cat(sprintf("\n--- %s (%d libraries) ---\n",
              if (r$drop == "none") "baseline, 4 LAE donors" else paste("drop", r$drop),
              r$n_libraries))
  cat(sprintf("  susceptible: %s\n",
      paste(sprintf("%s=%d", names(r$n_susceptible), r$n_susceptible), collapse = "  ")))
  cat(sprintf("  cell type-specific %d of union %d | by cell type: %s\n",
      r$n_specific, r$union,
      paste(sprintf("%s=%d", names(r$specific_by_cell), r$specific_by_cell), collapse = "  ")))
  cat(sprintf("  LAE share of specific %.1f%% | LAE-specific as %% of LAE susceptible %.1f%%\n",
      100 * r$specific_by_cell[["LAE"]] / r$n_specific,
      100 * r$specific_by_cell[["LAE"]] / r$n_susceptible[["LAE"]]))
}

res <- list(); res[["baseline"]] <- run_one(NA); fmt(res[["baseline"]])
for (dd in sort(meta[cell == "LAE", unique(donor)])) {
  res[[dd]] <- run_one(dd); fmt(res[[dd]])
}

loo <- res[setdiff(names(res), "baseline")]
b   <- res[["baseline"]]
sp  <- vapply(loo, function(r) r$specific_by_cell[["LAE"]], numeric(1))
sh  <- vapply(loo, function(r) 100 * r$specific_by_cell[["LAE"]] / r$n_specific, numeric(1))
cat(sprintf("\n==== SUMMARY (limma calls, no mashr) ====\n"))
cat(sprintf("  LAE-specific isoforms  baseline %d  ->  %d-%d  (mean %.0f)\n",
    b$specific_by_cell[["LAE"]], min(sp), max(sp), mean(sp)))
cat(sprintf("  LAE share of specific  baseline %.1f%%  ->  %.1f-%.1f%%  (mean %.1f%%)\n",
    100 * b$specific_by_cell[["LAE"]] / b$n_specific, min(sh), max(sh), mean(sh)))
cat("  population: 162,800 isoforms held fixed across all five fits; 26 libraries at\n")
cat("  baseline and 24 per drop, three donors per cell type after the drop.\n")

saveRDS(res, file.path(nmd_revision_out(), "donor_control_isoform_limma.rds"))
cat(sprintf("\nwrote %s\n",
    file.path(nmd_revision_out(), "donor_control_isoform_limma.rds")))
