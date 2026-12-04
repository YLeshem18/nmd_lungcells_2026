#!/usr/bin/env Rscript
# R3-9: every isoform-level sharing statistic the manuscript reports, recomputed
# under leave-one-LAE-donor-out, using a pipeline that matches
# Isoform_Level_Quantification.Rmd EXACTLY:
#
#   design      ~ ct + treatment + ct:treatment   (DD/LAE reference, DMSO reference)
#   voom(dge, design); duplicateCorrelation(block = donor); lmFit; eBayes
#   TMM via calcNormFactors
#   contrasts   Smg1i_in_DD = treatmentSmg1i
#               Smg1i_in_XX = treatmentSmg1i + ctXX.treatmentSmg1i
#   bhat = fit2$coefficients ; shat = coefficients / t ; keep finite & >0 in all
#   set.seed(42); n_random = min(10000, nrow(bhat))      <- manuscript value
#   cov_pca(npc = min(5, ncol(bhat)-1)) + cov_canonical; mash(outputlevel = 2)
#   NMD susceptible = lfsr < 0.05 & posterior mean > 0
#
# The isoform SET is held fixed at the published 162,800 across all runs. Re-running
# filterByExpr per run would change the catalogue as well as the donors and the
# difference could no longer be attributed to donor number.
#
# Statistics recomputed, matching the manuscript's NMD Response paragraph:
#   per-cell-type NMD susceptible counts
#   union of NMD susceptible isoforms, and genes they map to
#   core (all 4) / intermediate (2-3) / cell type-specific (1), with percentages
#   LAE's share of cell type-specific isoforms
#   LAE-specific as a percentage of LAE's own NMD susceptible isoforms
#   mashr get_pairwise_sharing matrix (SF6)
suppressMessages({library(data.table); library(edgeR); library(limma); library(mashr)})
# Run from the project root, or point NMD_PROJ at it.
if (nzchar(Sys.getenv("NMD_PROJ"))) setwd(Sys.getenv("NMD_PROJ"))

inp   <- readRDS("scratch_verify/s1_inputs.rds")
M     <- inp$M[inp$keep, ]
meta  <- as.data.table(inp$meta)
cells <- c("LAE", "AT2", "FB", "MV")          # LAE (DD) is the reference
stopifnot(nrow(meta) == ncol(M))

# isoform -> gene, for the gene rollup of isoform-level calls.
#
# Use the gene_id column of the published mashr output, NOT SQANTI's
# associated_gene. die_mashr_summary_part1_2026.3.10.Rmd rolls up on
# gene_group_id, which is gene_id verbatim (versioned ENSG); that definition
# gives 7,156 genes for the published union. SQANTI associated_gene is a
# different map and gave 6,982, which reads as a failed reproduction.
pubmap <- fread("nmd_fig_data/mashr_isoform_lfsr_2026.3.10.csv",
                select = c("txid", "gene_id"), showProgress = FALSE)
iso2gene <- setNames(pubmap$gene_id, pubmap$txid)

run_one <- function(drop_donor = NA) {
  keeprow <- if (is.na(drop_donor)) rep(TRUE, nrow(meta)) else
             !(meta$cell == "LAE" & meta$donor == drop_donor)
  m   <- meta[keeprow, ]
  cnt <- M[, keeprow, drop = FALSE]
  m[, ct        := factor(cell,  levels = cells)]
  m[, treatment := factor(treat, levels = c("DMSO", "Smg1i"))]

  design_all <- model.matrix(~ ct + treatment + ct:treatment, data = m)
  dge <- calcNormFactors(DGEList(cnt), method = "TMM")
  v   <- voom(dge, design_all)
  corfit <- duplicateCorrelation(v, design_all, block = m$donor)
  fit <- eBayes(lmFit(v, design_all, block = m$donor,
                      correlation = corfit$consensus.correlation))

  colnames(fit$design)       <- make.names(colnames(fit$design))
  colnames(fit$coefficients) <- colnames(fit$design)
  cn <- colnames(fit$design)
  C <- sapply(cells, function(x) {
    z <- setNames(numeric(length(cn)), cn); z["treatmentSmg1i"] <- 1
    ix <- make.names(paste0("ct", x, ":treatmentSmg1i"))
    if (ix %in% cn) z[ix] <- 1
    z
  })
  fit2 <- eBayes(contrasts.fit(fit, C))

  bhat <- fit2$coefficients; shat <- fit2$coefficients / fit2$t
  ok <- apply(shat, 1, function(x) all(is.finite(x) & x > 0)) &
        apply(bhat, 1, function(x) all(is.finite(x)))
  bhat <- bhat[ok, ]; shat <- shat[ok, ]

  m1 <- mash_1by1(mash_set_data(bhat, shat))
  strong <- get_significant_results(m1, thresh = 0.05)
  set.seed(42)
  ri <- sample(seq_len(nrow(bhat)), min(10000, nrow(bhat)))   # manuscript value
  Vhat <- estimate_null_correlation_simple(mash_set_data(bhat[ri, ], shat[ri, ]))
  md <- mash_set_data(bhat, shat, V = Vhat)
  U  <- if (length(strong) >= 5)
          c(cov_pca(md, npc = min(5, ncol(bhat) - 1), subset = strong), cov_canonical(md))
        else cov_canonical(md)
  mm <- mash(md, Ulist = U, outputlevel = 2)

  susc <- (get_lfsr(mm) < 0.05) & (get_pm(mm) > 0)
  colnames(susc) <- cells
  n_ct  <- rowSums(susc)
  anys  <- n_ct >= 1
  ids   <- rownames(susc)[anys]
  g     <- iso2gene[ids]
  genes <- unique(g[!is.na(g) & nzchar(g)])   # pipeline rule: drop NA/empty only

  list(
    label      = if (is.na(drop_donor)) "baseline (4 LAE donors)" else paste("drop", drop_donor),
    n_in       = nrow(susc),
    per_ct     = colSums(susc),
    union      = sum(anys),
    n_genes    = length(genes),
    core       = sum(n_ct == 4),
    mid        = sum(n_ct %in% 2:3),
    specific   = sum(n_ct == 1),
    spec_by_ct = sapply(cells, function(x) sum(n_ct == 1 & susc[, x])),
    pairwise   = get_pairwise_sharing(mm),
    corr       = corfit$consensus.correlation,
    susc_ids   = ids,                     # saved so any later rollup is free
    spec_ids   = rownames(susc)[n_ct == 1]
  )
}

fmt <- function(r) {
  u <- r$union
  cat(sprintf("\n--- %s ---\n", r$label))
  cat(sprintf("  isoforms into mashr: %d | within-donor corr %.3f\n", r$n_in, r$corr))
  cat(sprintf("  NMD susceptible per cell type: %s\n",
              paste(sprintf("%s=%d", names(r$per_ct), r$per_ct), collapse = "  ")))
  cat(sprintf("  union %d isoforms -> %d genes\n", u, r$n_genes))
  cat(sprintf("  core (all 4)      %6d  %5.1f%%\n", r$core, 100 * r$core / u))
  cat(sprintf("  shared by 2-3     %6d  %5.1f%%\n", r$mid,  100 * r$mid  / u))
  cat(sprintf("  cell type-specific%6d  %5.1f%%\n", r$specific, 100 * r$specific / u))
  cat(sprintf("    by cell type: %s\n",
              paste(sprintf("%s=%d", names(r$spec_by_ct), r$spec_by_ct), collapse = "  ")))
  cat(sprintf("    LAE share of specific: %.1f%%   LAE-specific as %% of LAE susceptible: %.1f%%\n",
              100 * r$spec_by_ct[["LAE"]] / r$specific,
              100 * r$spec_by_ct[["LAE"]] / r$per_ct[["LAE"]]))
  cat("  pairwise sharing (mashr get_pairwise_sharing):\n")
  print(round(r$pairwise, 3))
}

cat("MANUSCRIPT REPORTS: 34,387 union isoforms / 7,139 genes (NOT REPRODUCIBLE -- the\n")
cat("pipeline's own gene_id rollup gives 7,156 and version-stripped gives 7,105);\n")
cat("core 19,803 (57.6%);\n")
cat("cell type-specific 9,154 (26.6%); LAE-specific 7,641 (83.4% of specific,\n")
cat("23.7% of LAE's 32,239 NMD susceptible isoforms)\n")

out <- list(); out[["baseline"]] <- run_one(NA); fmt(out[["baseline"]])
for (d in sort(unique(meta$donor[meta$cell == "LAE"]))) {
  out[[d]] <- run_one(d); fmt(out[[d]])
}
source(file.path(if (nzchar(Sys.getenv("NMD_PROJ"))) Sys.getenv("NMD_PROJ") else ".",
                 "revision_2026", "_lib", "paths.R"))
saveRDS(out, file.path(nmd_revision_out(), "donor_control_isoform.rds"))
cat("\nwrote", file.path(nmd_revision_out(), "donor_control_isoform.rds"), "\n")
