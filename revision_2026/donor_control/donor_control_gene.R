#!/usr/bin/env Rscript
# R3-9, GENE arm: every gene-level sharing statistic the manuscript reports,
# recomputed under leave-one-LAE-donor-out, matching the AUTHORITATIVE pipeline
# yl_push/NMD_shortread_dge_fullmodel_2026.5.5.Rmd.
#
# Companion to c3_sharing_loo_exact.R (isoform arm). The committed pipelines
# differ in one parameter:
#     isoform arm : n_random = min(10000, nrow(bhat))
#     gene arm    : n_random = min(20000, nrow(bhat))   <- this script
#
# INPUT. Rebuilt from salmon.merged.gene_counts_length_scaled.FULL.rds, the
# length-scaled gene counts the Rmd reads. NOT dge_gene_unfiltered_2026.1.2.rds:
# that object predates the published run (one Ensembl release behind -- 16,267
# genes carry published version = its version + 1 -- and filterByExpr on it
# yields 24,728 genes, not the published 25,955).
# The .rds is a SummarizedExperiment and that package is not installed here, so
# the assay is reached through attributes(); the object unserializes fine.
#
# Pipeline, from the Rmd:
#   exclusions  DO_ALI (all DO samples) and DD_ALI (DD samples of donors
#               001V/027U/029T) dropped -> 26 samples.
#               NOTE the ALI donors are a DISJOINT set from the LAE donors
#               (010R/017Q/047N/066Q), so this never touches an LAE sample.
#   design      ~ ct + treatment + ct:treatment, ct ref = LAE, treat ref = DMSO
#   filter      filterByExpr(min.count=5, min.total.count=10, min.prop=0, design)
#   norm        calcNormFactors TMM, after row subsetting (Rmd's order)
#   voom(dge, design_all)
#   duplicateCorrelation(v, design_all, block = donor) ; lmFit(block=) ; eBayes
#   contrasts   Smg1i_in_LAE = treatmentSmg1i
#               Smg1i_in_XX  = treatmentSmg1i + ctXX.treatmentSmg1i
#   bhat = fit2$coefficients ; shat = coefficients / t ; keep finite & >0 in all
#   set.seed(42); n_random = min(20000, nrow(bhat)); estimate_null_correlation_simple
#   cov_pca(npc = min(5, ncol(bhat)-1), subset = strong from mash_1by1 @ lfsr<0.05)
#     + cov_canonical ; mash(outputlevel = 2)
#   NMD susceptible = lfsr < 0.05 & posterior mean > 0
#
# The GENE set is held fixed at the published 25,955 across all runs, exactly as
# the isoform arm holds 162,800 fixed: re-running filterByExpr per run would
# change the tested set as well as the donors, and the difference could no
# longer be attributed to donor number.
#
# CAVEAT carried over from the isoform arm: this controls donor COUNT, not donor
# CONFOUNDING. Donors 001V/027U/029T each contribute 6 samples (AT2+FB+MV);
# each LAE donor contributes 2, and the LAE donor set is entirely disjoint from
# the other three arms'. duplicateCorrelation fits one consensus correlation
# across blocks of 6 and 2, so AT2/FB/MV borrow strength from shared donors
# while LAE cannot. Dropping an LAE donor changes 8 -> 6 samples and nothing
# about that structure.
suppressMessages({library(data.table); library(edgeR); library(limma); library(mashr)})
# Run from the project root, or point NMD_PROJ at it.
if (nzchar(Sys.getenv("NMD_PROJ"))) setwd(Sys.getenv("NMD_PROJ"))

cells <- c("LAE", "AT2", "FB", "MV")          # LAE (DD) is the reference level

# ---- counts out of the SummarizedExperiment, without the package ------------
se  <- readRDS("nmd_fig_data/salmon.merged.gene_counts_length_scaled.FULL.rds")
cnt0 <- attributes(attributes(attributes(se)$assays)$data)$listData$counts
stopifnot(is.data.frame(cnt0), nrow(cnt0) == 78899L, ncol(cnt0) == 38L)
cnt0 <- as.matrix(cnt0)                      # the assay is stored as a data.frame
stopifnot(is.matrix(cnt0), is.numeric(cnt0), !anyNA(cnt0),
          !is.null(rownames(cnt0)), !any(duplicated(rownames(cnt0))))

# ---- sample table parsed from the column names ------------------------------
p <- regmatches(colnames(cnt0),
                regexec("^(AT2|DD|DO|FB|MV)([0-9]{3}[A-Z])_(DMSO|Smg1i)(_clean)?$",
                        colnames(cnt0)))
stopifnot(all(lengths(p) == 5L))                      # every column parsed
smp <- data.table(skey  = colnames(cnt0),
                  arm   = vapply(p, `[`, "", 2L),
                  donor = vapply(p, `[`, "", 3L),
                  treat = vapply(p, `[`, "", 4L))

ali_donors <- c("001V", "027U", "029T")               # Rmd's hardcoded ALI list
smp[, excluded := arm == "DO" | (arm == "DD" & donor %in% ali_donors)]
stopifnot(sum(smp$excluded) == 12L)
smp <- smp[!(excluded)]
cnt0 <- cnt0[, smp$skey, drop = FALSE]
stopifnot(ncol(cnt0) == 26L, identical(colnames(cnt0), smp$skey))

smp[, cell := c(DD = "LAE", AT2 = "AT2", FB = "FB", MV = "MV")[arm]]
comp <- table(smp$cell, smp$treat)
stopifnot(all(comp[c("AT2","FB","MV"), ] == 3), all(comp["LAE", ] == 4))
# the ALI donors must not overlap the LAE donors, or the exclusion above would
# have removed an LAE sample
stopifnot(length(intersect(ali_donors, smp[cell == "LAE", unique(donor)])) == 0L)

# ---- published gene set, and proof this input reproduces it -----------------
pub <- fread("nmd_fig_data/mashr_lfsr_2026.3.10.csv",
             select = "gene_id", showProgress = FALSE)$gene_id
stopifnot(length(pub) == 25955L, !any(duplicated(pub)), all(pub %in% rownames(cnt0)))

smp[, ct        := relevel(factor(cell,  levels = cells), ref = "LAE")]
smp[, treatment := relevel(factor(treat, levels = c("DMSO","Smg1i")), ref = "DMSO")]
des_full <- model.matrix(~ ct + treatment + ct:treatment, data = smp)
keep_fbe <- filterByExpr(DGEList(cnt0), design = des_full,
                         min.count = 5, min.total.count = 10, min.prop = 0)
cat(sprintf("filterByExpr on the rebuilt input keeps %d genes (published 25,955)\n",
            sum(keep_fbe)))
cat(sprintf("  setequal with the published gene set: %s\n",
            setequal(rownames(cnt0)[keep_fbe], pub)))
stopifnot(sum(keep_fbe) == 25955L, setequal(rownames(cnt0)[keep_fbe], pub))

run_one <- function(drop_donor = NA) {
  keepcol <- if (is.na(drop_donor)) rep(TRUE, nrow(smp)) else
             !(smp$cell == "LAE" & smp$donor == drop_donor)
  m   <- smp[keepcol, ]
  cnt <- cnt0[, keepcol, drop = FALSE]
  stopifnot(identical(colnames(cnt), m$skey))         # design stays aligned

  m[, ct        := relevel(factor(cell,  levels = cells), ref = "LAE")]
  m[, treatment := relevel(factor(treat, levels = c("DMSO","Smg1i")), ref = "DMSO")]
  stopifnot(!anyNA(m$ct), !anyNA(m$treatment))
  design_all <- model.matrix(~ ct + treatment + ct:treatment, data = m)
  stopifnot(nrow(design_all) == ncol(cnt),
            qr(design_all)$rank == ncol(design_all))

  d <- DGEList(cnt[pub, , drop = FALSE])              # fixed gene set
  d <- calcNormFactors(d, method = "TMM")             # Rmd's order: subset, then TMM
  v <- voom(d, design = design_all)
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
  stopifnot(identical(colnames(C), cells))
  fit2 <- eBayes(contrasts.fit(fit, C))

  bhat <- fit2$coefficients; shat <- fit2$coefficients / fit2$t
  ok <- apply(shat, 1, function(x) all(is.finite(x) & x > 0)) &
        apply(bhat, 1, function(x) all(is.finite(x)))
  bhat <- bhat[ok, ]; shat <- shat[ok, ]

  m1 <- mash_1by1(mash_set_data(bhat, shat))
  strong <- get_significant_results(m1, thresh = 0.05)
  set.seed(42)
  ri <- sample(seq_len(nrow(bhat)), min(20000, nrow(bhat)))   # gene-arm value
  Vhat <- estimate_null_correlation_simple(mash_set_data(bhat[ri, ], shat[ri, ]))
  md <- mash_set_data(bhat, shat, V = Vhat)
  U  <- if (length(strong) >= 5)
          c(cov_pca(md, npc = min(5, ncol(bhat) - 1), subset = strong), cov_canonical(md))
        else cov_canonical(md)
  mm <- mash(md, Ulist = U, outputlevel = 2)

  stopifnot(identical(colnames(get_lfsr(mm)), cells))  # no silent relabelling
  sig  <- get_lfsr(mm) < 0.05                          # Table 1: significant, either direction
  susc <- sig & (get_pm(mm) > 0)
  colnames(sig) <- colnames(susc) <- cells
  n_ct <- rowSums(susc); u <- sum(n_ct >= 1)

  list(label     = if (is.na(drop_donor)) "baseline (4 LAE donors)" else paste("drop", drop_donor),
       n_samples = ncol(cnt), n_in = nrow(susc), corr = corfit$consensus.correlation,
       per_ct    = colSums(susc), union = u,
       n_sig     = colSums(sig),                       # Table 1 numerator
       pct_susc_of_sig = 100 * colSums(susc) / colSums(sig),
       all4      = sum(n_ct == 4), mid = sum(n_ct %in% 2:3), single = sum(n_ct == 1),
       spec_by_ct = sapply(cells, function(x) sum(n_ct == 1 & susc[, x])),
       pairwise  = get_pairwise_sharing(mm),
       susc_ids  = rownames(susc)[n_ct >= 1], spec_ids = rownames(susc)[n_ct == 1])
}

fmt <- function(r) {
  u <- r$union
  cat(sprintf("\n--- %s ---\n", r$label))
  cat(sprintf("  samples %d | genes into mashr %d | within-donor corr %.3f\n",
              r$n_samples, r$n_in, r$corr))
  cat(sprintf("  significant (lfsr<0.05) per cell type: %s   [range %d-%d]\n",
              paste(sprintf("%s=%d", names(r$n_sig), r$n_sig), collapse = "  "),
              min(r$n_sig), max(r$n_sig)))
  cat(sprintf("  %% susceptible of significant: %s   [range %.0f-%.0f%%]\n",
              paste(sprintf("%s=%.1f%%", names(r$pct_susc_of_sig), r$pct_susc_of_sig),
                    collapse = "  "),
              min(r$pct_susc_of_sig), max(r$pct_susc_of_sig)))
  cat(sprintf("  NMD susceptible per cell type: %s\n",
              paste(sprintf("%s=%d", names(r$per_ct), r$per_ct), collapse = "  ")))
  cat(sprintf("  union %d genes\n", u))
  cat(sprintf("    all four      %5d  %5.1f%%\n", r$all4,   100 * r$all4   / u))
  cat(sprintf("    two or three  %5d  %5.1f%%\n", r$mid,    100 * r$mid    / u))
  cat(sprintf("    single        %5d  %5.1f%%\n", r$single, 100 * r$single / u))
  cat(sprintf("      by cell type: %s\n",
              paste(sprintf("%s=%d", names(r$spec_by_ct), r$spec_by_ct), collapse = "  ")))
  cat("      specificity (specific / own susceptible):")
  cat(paste0("  ", paste(sprintf("%s %.1f%%", names(r$per_ct),
      100 * r$spec_by_ct / r$per_ct), collapse = "  ")), "\n")
  cat("  pairwise sharing (mashr get_pairwise_sharing):\n")
  print(round(r$pairwise, 3))
}

cat("PUBLISHED GENE-LEVEL TARGET: 25,955 tested; LAE=3326 AT2=2276 FB=2066 MV=2310;\n")
cat("union 3,736; all four 1,672 (44.8%); two or three 717 (19.2%); single 1,347 (36.1%);\n")
cat("single by cell type LAE=1138 AT2=43 FB=44 MV=122\n")

out <- list(); out[["baseline"]] <- run_one(NA); fmt(out[["baseline"]])

# Hard gate: a baseline that does not reproduce must abort, not produce deltas.
b <- out[["baseline"]]
stopifnot(b$n_in == 25955L, b$union == 3736L,
          b$all4 == 1672L, b$mid == 717L, b$single == 1347L,
          b$per_ct[["LAE"]] == 3326L, b$per_ct[["AT2"]] == 2276L,
          b$per_ct[["FB"]]  == 2066L, b$per_ct[["MV"]]  == 2310L,
          b$spec_by_ct[["LAE"]] == 1138L, b$spec_by_ct[["AT2"]] == 43L,
          b$spec_by_ct[["FB"]]  == 44L,   b$spec_by_ct[["MV"]]  == 122L,
          # Table 1: significant 3,122-6,753 and 49-67% susceptible
          b$n_sig[["LAE"]] == 6753L, b$n_sig[["AT2"]] == 3638L,
          b$n_sig[["FB"]]  == 3122L, b$n_sig[["MV"]]  == 3428L,
          abs(min(b$pct_susc_of_sig) - 49.3) < 0.1,
          abs(max(b$pct_susc_of_sig) - 67.4) < 0.1)
cat("\nBASELINE REPRODUCES THE PUBLISHED GENE-LEVEL OUTPUT EXACTLY (13/13 checks)\n")

for (dd in sort(smp[cell == "LAE", unique(donor)])) { out[[dd]] <- run_one(dd); fmt(out[[dd]]) }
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
saveRDS(out, file.path(nmd_revision_out(), "donor_control_gene.rds"))
cat("\nwrote", file.path(nmd_revision_out(), "donor_control_gene.rds"), "\n")
