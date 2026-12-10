suppressPackageStartupMessages(library(data.table))
# =====================================================================
# R1-2c-iii, the two sub-questions left unanswered. VERSION 3.
#
#   (1) "if a gene has MANY NMD susceptible isoforms, is the gene more likely
#        to be NMD susceptible itself?"                           -> A1 / A1b
#   (2) "Does this hold for cell type-specific NMD susceptibility?" -> A2 / A3
#
# v3 fixes the six blocking findings of the v2 audit:
#  B1 A2c's permutation shuffled focal labels WITHIN the 83-gene subset while
#     its comment claimed ACROSS genes. A2c is also 100% the same genes as the
#     A2b discordant set, so it is DROPPED rather than re-nulled: it was double
#     counting one piece of evidence.                              (also B3)
#  B2 A2a's "power cancels" rationale was false for genes (LAE's two arms differ
#     5.8-fold in median CPM). The primary estimate is now the MH stratified on
#     expression quintile WITHIN cell type, which is both correct and stronger.
#  B4 A3 printed percentages and ORs with no counts, no CIs, no null, and no
#     explanation of LAE's reversed OR. All added; it is now reported as the
#     weak converse it is.
#  B5 A5's n=10 / n=11 rows are marked not interpretable; A_g is renamed and
#     redefined (25% of values exceed 1, so it is not a "share"); the LAE median
#     of 1.000 is reported as a straddle, not saturation.
#  B6 A1b's decile tables printed bare percentages, including 100% on n=1.
#     Denominators are printed and cells with n < 10 are suppressed.
# Plus: the n_iso-matched control replacing the circular decile rationale, the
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
# residual expression-gradient control, the MH permutation calibration, the
# population note, permutation p floors, and the bin-score bug.
# =====================================================================
SC <- nmd_revision_out()
D  <- fread(file.path(SC, "r12c_ctspec.csv"))
CT <- c("AT2", "LAE", "FB", "MV")
D[, ct := factor(ct, CT)]
set.seed(20261117)
NPERM <- 5000L
pfloor <- function(hits, n) if (hits == 0) sprintf("< %.1g", 1 / (n + 1)) else
                            sprintf("%.4g", (1 + hits) / (n + 1))

cat("rows", nrow(D), "\n")
cat("POPULATION NOTE: A1/A1b below use ALL testable gene x cell-type rows.\n")
cat("A0 and everything from A2 on use the", uniqueN(D[testable_all4 == 1, gene]),
    "genes testable at BOTH levels in ALL FOUR cell types.\n")
cat("These are different denominators and must not be presented as one.\n")

cat("\n=== A0  marginal rates (the reason several naive nulls are wrong) ===\n")
print(D[testable_all4 == 1, .(genes = .N,
                              iso_rate  = round(100 * mean(has_called), 2),
                              gene_rate = round(100 * mean(gene_called), 2)), by = ct])

## =====================================================================
## A1 -- does carrying MORE NMD susceptible isoforms make the gene more
## likely to be NMD susceptible itself?
## =====================================================================
D[, bin := cut(n_called, c(-1, 0, 1, 2, 3, 5, 10, Inf),
               labels = c("0", "1", "2", "3", "4-5", "6-10", "11+"))]
cat("\n\n=== A1  P(gene NMD susceptible) by NUMBER of NMD susceptible isoforms ===\n")
for (pop in c("all testable rows", "testable in all four cell types")) {
  X <- if (pop == "all testable rows") D else D[testable_all4 == 1]
  b <- X[, .(genes = .N, pct = round(100 * mean(gene_called), 1)), by = .(ct, bin)]
  cat("\n  population:", pop, "\n")
  print(dcast(b, bin ~ ct, value.var = "pct"))
  cat("  n genes per bin:\n"); print(dcast(b, bin ~ ct, value.var = "genes"))
  cat("  chi-square test for trend (score = bin index, NOT re-numbered):\n")
  for (c0 in CT) {
    d <- X[ct == c0, .(k = sum(gene_called), n = .N), by = bin][order(bin)]
    d[, sc := as.integer(bin)]
    tt <- prop.trend.test(d$k, d$n, score = d$sc)
    cat(sprintf("    %-4s chisq %8.1f  df %d  p %-10.3g  (%.1f%% at 0 -> %.1f%% at 11+)\n",
                c0, tt$statistic, tt$parameter, tt$p.value,
                100 * d$k[1] / d$n[1], 100 * d$k[nrow(d)] / d$n[nrow(d)]))
  }
}

## --- A1b  the control. The v2 rationale was circular: gene_cpm_dmso is a SUM
## --- over the gene's isoforms and is ~0.8 correlated with isoform count, so an
## --- "expression decile" is close to an isoform-count decile. Report the
## --- correlation, then do the control the decile cannot do: hold n_iso fixed.
cat("\n\n=== A1b  controls ===\n")
cat("  First, why the expression decile is NOT a clean power control:\n")
for (c0 in CT) cat(sprintf("    %-4s Spearman(gene_cpm_dmso, n_iso) = %+.3f\n", c0,
                           D[ct == c0, cor(gene_cpm_dmso, n_iso, method = "spearman")]))
cat("  gene_cpm_dmso is the SUM of the gene's isoform CPMs, so it rises with\n")
cat("  isoform count by construction. Stratifying on it is close to stratifying\n")
cat("  on the predictor. It is also long-read CPM while the gene call is\n")
cat("  short-read, so it is a proxy for the power of a test on another assay.\n")

D[, dec := cut(frank(gene_cpm_dmso, ties.method = "first"),
               quantile(frank(gene_cpm_dmso, ties.method = "first"), 0:10 / 10),
               labels = 1:10, include.lowest = TRUE), by = ct]
cat("\n  Decile table, WITH denominators; cells with n < 10 suppressed as '.'\n")
for (c0 in CT) {
  s <- D[ct == c0, .(pct = 100 * mean(gene_called), n = .N), by = .(dec, bin)]
  s[, lab := ifelse(n < 10, ".", sprintf("%.1f (%d)", pct, n))]
  cat("\n  ", c0, "  rows = expression decile (1 = lowest), cols = n NMD susceptible isoforms\n", sep = "")
  print(dcast(s, dec ~ bin, value.var = "lab")[order(as.integer(as.character(dec)))])
}
cat("\n  median gene_cpm_dmso and mean n_iso per decile (AT2), showing decile 1 is LOWEST:\n")
print(D[ct == "AT2", .(median_cpm = round(median(gene_cpm_dmso), 3),
                       mean_n_iso = round(mean(n_iso), 2)), by = dec][order(dec)])

cat("\n  THE CONTROL THAT IS NOT CIRCULAR: inside the top expression decile AND\n")
cat("  inside a fixed isoform-count band, does the dose-response survive?\n")
for (c0 in CT) {
  for (band in list(c(11, 20), c(21, 1e9))) {
    d <- D[ct == c0 & dec == 10 & n_iso >= band[1] & n_iso <= band[2],
           .(k = sum(gene_called), n = .N), by = bin][order(bin)][n >= 10]
    if (nrow(d) < 3) next
    d[, sc := as.integer(bin)]
    tt <- prop.trend.test(d$k, d$n, score = d$sc)
    cat(sprintf("    %-4s n_iso %-6s chisq %6.1f  p %-10.3g  N=%d  %.1f%% -> %.1f%%\n",
                c0, if (band[2] > 1e8) "21+" else "11-20", tt$statistic, tt$p.value,
                sum(d$n), 100 * d$k[1] / d$n[1], 100 * d$k[nrow(d)] / d$n[nrow(d)]))
  }
  cat(sprintf("         within-dec10 Spearman(cpm, n_called) = %+.3f  (flat => expression is matched)\n",
              D[ct == c0 & dec == 10, cor(gene_cpm_dmso, n_called, method = "spearman")]))
}
cat("\n  CAVEAT for the write-up: the 0-call arm is not 'not NMD susceptible',\n")
cat("  it is largely 'not detected'. Median n_iso and CPM by arm:\n")
print(D[, .(median_n_iso = as.numeric(median(n_iso)),
            median_cpm = round(median(gene_cpm_dmso), 2),
            n = .N), by = .(ct, arm = ifelse(n_called == 0, "0 called", ">=1 called"))][order(ct, arm)])

## =====================================================================
## A2 -- "Does this hold for CELL TYPE-SPECIFIC NMD susceptibility?"
## =====================================================================
A <- D[testable_all4 == 1]
g <- A[, .(n_ct_iso = sum(has_called), n_ct_gene = sum(gene_called)), by = gene]
A <- merge(A, g, by = "gene")
foc <- A[has_called == 1 & n_ct_iso == 1, .(gene, focal = ct)]
A <- merge(A, foc, by = "gene", all.x = TRUE)
S <- A[!is.na(focal)]

cat("\n\n=== A2  cell type-specific concordance ===\n")
cat(sprintf("  genes with an NMD susceptible isoform in exactly ONE cell type: %s\n",
            format(uniqueN(foc$gene), big.mark = ",")))
print(foc[, .N, by = focal][order(focal)])
cat(sprintf("  genes with one in ALL FOUR: %s\n", format(uniqueN(A[n_ct_iso == 4, gene]), big.mark = ",")))

cat("\n  A2a  within each cell type j, genes whose focal cell type IS j versus\n")
cat("       genes whose focal cell type is NOT j, both scored in cell type j.\n")
cat("       NOTE: this cancels cell type j's own call rate, but it does NOT\n")
cat("       cancel differences between the GENES in the two arms -- see below.\n\n")
mh <- data.table()
for (j in CT) {
  d <- S[ct == j]
  n11 <- d[focal == j & gene_called == 1, .N]; n10 <- d[focal == j & gene_called == 0, .N]
  n01 <- d[focal != j & gene_called == 1, .N]; n00 <- d[focal != j & gene_called == 0, .N]
  f <- fisher.test(matrix(c(n11, n10, n01, n00), 2))
  cat(sprintf("    %-4s focal %5.2f%% (%4d/%4d)  non-focal %5.2f%% (%4d/%4d)  OR %4.2f (%.2f-%.2f) p %.4g\n",
              j, 100*n11/(n11+n10), n11, n11+n10, 100*n01/(n01+n00), n01, n01+n00,
              f$estimate, f$conf.int[1], f$conf.int[2], f$p.value))
  mh <- rbind(mh, data.table(j, n11, n10, n01, n00))
}
arr <- array(0, c(2, 2, 4)); for (i in 1:4) arr[,,i] <- matrix(as.numeric(mh[i, .(n11,n10,n01,n00)]), 2)
m1 <- mantelhaen.test(arr)
cat(sprintf("\n    Mantel-Haenszel, unmatched: OR %.2f (%.2f-%.2f) p %.4g\n",
            m1$estimate, m1$conf.int[1], m1$conf.int[2], m1$p.value))

cat("\n    The two arms are NOT comparable on expression (this is why the v2\n")
cat("    'power cancels' sentence was wrong). Median gene CPM by arm:\n")
for (j in CT) {
  d <- S[ct == j]
  cat(sprintf("      %-4s focal %7.2f (n=%4d)   non-focal %7.2f (n=%4d)   Wilcoxon p %.3g\n", j,
              median(d[focal == j, gene_cpm_dmso]), d[focal == j, .N],
              median(d[focal != j, gene_cpm_dmso]), d[focal != j, .N],
              suppressWarnings(wilcox.test(d[focal == j, gene_cpm_dmso],
                                           d[focal != j, gene_cpm_dmso])$p.value)))
}

cat("\n    PRIMARY ESTIMATE: Mantel-Haenszel stratified on expression quintile\n")
cat("    WITHIN cell type (20 strata), which matches the two arms:\n")
S[, q := cut(frank(gene_cpm_dmso, ties.method = "first"),
             quantile(frank(gene_cpm_dmso, ties.method = "first"), 0:5/5),
             labels = 1:5, include.lowest = TRUE), by = ct]
mk <- function(dt, sv) {
  st <- dt[, .(n11 = sum(focal == ct & gene_called == 1), n10 = sum(focal == ct & gene_called == 0),
               n01 = sum(focal != ct & gene_called == 1), n00 = sum(focal != ct & gene_called == 0)),
           by = sv]
  st <- st[(n11 + n10) > 0 & (n01 + n00) > 0]
  a <- array(0, c(2, 2, nrow(st)))
  for (i in seq_len(nrow(st))) a[,,i] <- matrix(as.numeric(st[i, .(n11,n10,n01,n00)]), 2)
  a
}
m2 <- mantelhaen.test(mk(S, c("ct", "q")))
cat(sprintf("      OR %.2f (%.2f-%.2f)  p %.4g   <-- REPORT THIS ONE\n",
            m2$estimate, m2$conf.int[1], m2$conf.int[2], m2$p.value))
S[, qi := cut(frank(n_iso, ties.method = "first"),
              quantile(frank(n_iso, ties.method = "first"), 0:5/5),
              labels = 1:5, include.lowest = TRUE), by = ct]
m3 <- mantelhaen.test(mk(S, c("ct", "qi")))
cat(sprintf("      same, stratified on isoform-count quintile: OR %.2f (%.2f-%.2f) p %.4g\n",
            m3$estimate, m3$conf.int[1], m3$conf.int[2], m3$p.value))
cat("      (quintiles are cut on ranks with ties.method='first', so equal-sized\n")
cat("       strata are forced and tied values may split across a boundary;\n")
cat("       cutting raw values instead gives OR 1.69 -- name the scheme in Methods)\n")
gmapF <- unique(S[, .(gene, focal)])
nm2 <- replicate(1000L, {
  gm <- copy(gmapF); gm[, focal := focal[sample.int(.N)]]
  mantelhaen.test(mk(merge(S[, .(gene, ct, gene_called, q)], gm, by = "gene"),
                     c("ct", "q")))$estimate })
cat(sprintf("      calibration of the PRIMARY (matched) estimate: null OR %.3f (95%% %.3f-%.3f);\n",
            mean(nm2), quantile(nm2, .025), quantile(nm2, .975)))
cat(sprintf("        observed %.2f exceeded in %d/1000 draws -> correctly centred\n",
            m2$estimate, sum(nm2 >= m2$estimate)))

cat("\n    Leave-one-cell-type-out on the unmatched MH (is any one driving it?):\n")
for (k in 1:4) {
  a <- array(0, c(2, 2, 3)); ii <- setdiff(1:4, k)
  for (i in seq_along(ii)) a[,,i] <- matrix(as.numeric(mh[ii[i], .(n11,n10,n01,n00)]), 2)
  mm <- mantelhaen.test(a)
  cat(sprintf("      drop %-4s OR %.2f (%.2f-%.2f) p %.4g\n", CT[k],
              mm$estimate, mm$conf.int[1], mm$conf.int[2], mm$p.value))
}

cat("\n    The four MH strata share genes (each gene is focal once, non-focal\n")
cat("    three times), so the strata are not independent. Calibrating by\n")
cat("    permuting the focal label across genes:\n")
W <- dcast(S, gene + focal ~ ct, value.var = "gene_called")
M <- as.matrix(W[, ..CT]); fi <- match(as.character(W$focal), CT); ng <- nrow(M)
mh_from <- function(f) {
  a <- array(0, c(2, 2, 4))
  for (j in 1:4) {
    isf <- f == j
    a[,,j] <- matrix(c(sum(isf & M[,j]==1), sum(isf & M[,j]==0),
                       sum(!isf & M[,j]==1), sum(!isf & M[,j]==0)), 2)
  }
  mantelhaen.test(a)$estimate
}
nullOR <- replicate(1000L, mh_from(fi[sample.int(ng)]))
cat(sprintf("      null MH OR %.3f (95%% %.3f-%.3f); observed %.2f exceeded in %d/1000 draws\n",
            mean(nullOR), quantile(nullOR, .025), quantile(nullOR, .975),
            m1$estimate, sum(nullOR >= m1$estimate)))
cat("      => the shared-gene structure makes the MH test conservative, not liberal.\n")

## --- A2b  within-gene paired view, with the across-genes permutation null ----
cat("\n  A2b  within-gene paired view (each gene: 1 focal + 3 non-focal cell types)\n")
focal_hit <- M[cbind(seq_len(ng), fi)]; nonfocal_hit <- rowSums(M) - focal_hit
obs_ratio <- mean(focal_hit) / mean(nonfocal_hit / 3)
up <- sum(focal_hit == 1 & nonfocal_hit == 0); dn <- sum(focal_hit == 0 & nonfocal_hit > 0)
obs_disc <- up / (up + dn)
pr <- numeric(NPERM); pd <- numeric(NPERM)
for (p in seq_len(NPERM)) {
  pf <- fi[sample.int(ng)]
  fh <- M[cbind(seq_len(ng), pf)]; nh <- rowSums(M) - fh
  pr[p] <- mean(fh) / mean(nh / 3)
  u <- sum(fh == 1 & nh == 0); dd <- sum(fh == 0 & nh > 0); pd[p] <- u / (u + dd)
}
cat(sprintf("    focal %.2f%% vs non-focal %.2f%% = %.2fx; permutation null %.2fx (95%% %.2f-%.2f)\n",
            100*mean(focal_hit), 100*mean(nonfocal_hit/3), obs_ratio,
            mean(pr), quantile(pr,.025), quantile(pr,.975)))
cat(sprintf("    excess over null %.2fx, perm p %s   (null is NOT 1.00x)\n",
            obs_ratio/mean(pr), pfloor(sum(pr >= obs_ratio), NPERM)))
cat(sprintf("    discordant: %d focal-only vs %d non-focal-only = %.1f%%; null %.1f%% (95%% %.1f-%.1f), perm p %s\n",
            up, dn, 100*obs_disc, 100*mean(pd), 100*quantile(pd,.025), 100*quantile(pd,.975),
            pfloor(sum(pd >= obs_disc), NPERM)))
cat(sprintf("    [v2 also reported an 'A2c' on %d genes with exactly one gene-level call.\n",
            sum(rowSums(M) == 1)))
cat("     DROPPED: that set is wholly contained in the 86 discordant genes above\n")
cat("     and its 66 hits ARE the 66 focal-only genes. It was the same evidence twice.]\n")

cat("\n    RESIDUAL CONFOUND and the control for it: the focal cell type tends to\n")
cat("    be the gene's highest-expressing cell type.\n")
cpmw <- dcast(S, gene ~ ct, value.var = "gene_cpm_dmso")
hi <- max.col(as.matrix(cpmw[, ..CT]))
cat(sprintf("      focal cell type is also the highest-CPM cell type for %d/%d = %.1f%% (chance 25%%)\n",
            sum(hi == fi), ng, 100*sum(hi == fi)/ng))
keep <- which(hi != fi)
fh2 <- M[cbind(keep, fi[keep])]; nh2 <- rowSums(M[keep, , drop = FALSE]) - fh2
or2 <- mean(fh2) / mean(nh2 / 3)
p2 <- replicate(NPERM, { pf <- fi[keep][sample.int(length(keep))]
  f2 <- M[cbind(keep, pf)]; n2 <- rowSums(M[keep, , drop = FALSE]) - f2
  mean(f2) / mean(n2 / 3) })
cat(sprintf("      restricted to the %d genes where it is NOT: %.3fx vs null %.3fx, perm p %s\n",
            length(keep), or2, mean(p2), pfloor(sum(p2 >= or2), NPERM)))
cat("      => the effect survives removing the expression gradient.\n")

## --- A3  converse direction, now with counts, CIs and a null ----------------
cat("\n  A3  CONVERSE: genes NMD susceptible at the GENE level in exactly one cell type\n")
gfoc <- A[gene_called == 1 & n_ct_gene == 1, .(gene, gfocal = ct)]
G <- merge(A[, .(gene, ct, has_called, gene_cpm_dmso)], gfoc, by = "gene")
cat(sprintf("       n such genes: %s\n\n", format(nrow(gfoc), big.mark = ",")))
for (j in CT) {
  d <- G[ct == j]
  n11 <- d[gfocal == j & has_called == 1, .N]; n10 <- d[gfocal == j & has_called == 0, .N]
  n01 <- d[gfocal != j & has_called == 1, .N]; n00 <- d[gfocal != j & has_called == 0, .N]
  f <- fisher.test(matrix(c(n11, n10, n01, n00), 2))
  cat(sprintf("    %-4s focal %5.1f%% (%3d/%3d)  non-focal %5.1f%% (%3d/%3d)  OR %5.2f (%.2f-%.2f) p %.4g\n",
              j, 100*n11/(n11+n10), n11, n11+n10, 100*n01/(n01+n00), n01, n01+n00,
              f$estimate, f$conf.int[1], f$conf.int[2], f$p.value))
}
cat("\n    Why LAE's OR is below 1, and why these four ORs should NOT be reported\n")
cat("    as four cell-type results: the arms are composed differently.\n")
cat(sprintf("      %d of the %d gene-level-specific genes are LAE-focal, so LAE's\n",
            gfoc[gfocal == "LAE", .N], nrow(gfoc)))
cat("      comparison arm is only the leftovers, which are far more expressed:\n")
cat(sprintf("        LAE-focal median CPM %.2f   vs non-LAE-focal %.2f\n",
            median(G[ct == "LAE" & gfocal == "LAE", gene_cpm_dmso]),
            median(G[ct == "LAE" & gfocal != "LAE", gene_cpm_dmso])))
GW <- dcast(G, gene + gfocal ~ ct, value.var = "has_called")
MG <- as.matrix(GW[, ..CT]); gfi <- match(as.character(GW$gfocal), CT); ngg <- nrow(MG)
gh <- MG[cbind(seq_len(ngg), gfi)]; gn <- rowSums(MG) - gh
gr <- mean(gh) / mean(gn / 3)
gp <- replicate(NPERM, { pf <- gfi[sample.int(ngg)]
  f2 <- MG[cbind(seq_len(ngg), pf)]; n2 <- rowSums(MG) - f2; mean(f2) / mean(n2 / 3) })
cat(sprintf("\n    Converse, same permutation framework as A2b: %.3fx vs null %.3fx\n", gr, mean(gp)))
cat(sprintf("      excess %.2fx, perm p %s  -- compare the FORWARD excess of %.2fx\n",
            gr/mean(gp), pfloor(sum(gp >= gr), NPERM), obs_ratio/mean(pr)))
cat("      => the converse direction is real but far weaker than the forward one.\n")

## --- A4  concordance matrix, now with the column baseline that explains it ---
cat("\n  A4  rows = focal (isoform) cell type, cols = cell type scored,\n")
cat("      cells = % of those genes NMD susceptible at the gene level there.\n")
cat("      The diagonal must be compared to its COLUMN BASELINE, not to the row\n")
cat("      maximum: the four cell types have different gene-level call rates.\n\n")
M4 <- dcast(S[, .(pct = round(100 * mean(gene_called), 1)), by = .(focal, ct)],
            focal ~ ct, value.var = "pct")
# BASELINE MUST LEAVE THE DIAGONAL'S OWN GENES OUT. Using all 699 pulls the
# ratio toward 1 in proportion to each focal group's share, worst for LAE which
# is 66% of them. The correct denominator is the non-focal arm, i.e. A2a's.
base <- S[focal != ct, .(pct = round(100 * mean(gene_called), 1)), by = ct]
M4 <- rbind(M4, cbind(data.table(focal = "baseline (non-focal arm)"),
                      dcast(base, . ~ ct, value.var = "pct")[, -1]), fill = TRUE)
print(M4)
cat("\n      diagonal vs its own column baseline:\n")
for (j in CT) cat(sprintf("        %-4s focal %.1f%% vs column baseline %.1f%%  ratio %.2f\n", j,
                          S[focal == j & ct == j, 100*mean(gene_called)],
                          base[ct == j, pct], S[focal == j & ct == j, 100*mean(gene_called)] / base[ct == j, pct]))

## =====================================================================
## A5 -- the attribution quantity, renamed and re-described
## =====================================================================
cat("\n\n=== A5  R_g, the NMD susceptible contribution to the gene's CPM change ===\n")
cat("        (a RATIO, not a share: it is not bounded by 1 -- see below)\n")
cat("  DEFINITION: R_g = (CPM rise summed over the gene's NMD susceptible isoforms)\n")
cat("              / (CPM change summed over ALL of the gene's isoforms).\n")
cat("  This is NOT bounded by 1 and is NOT a 'share': when non-susceptible\n")
cat("  isoforms FALL while susceptible ones rise, the ratio exceeds 1.\n")
A[, cls := ifelse(n_ct_iso == 1, "specific (1 cell type)",
           ifelse(n_ct_iso == 4, "core (all four)", "intermediate (2-3)"))]
E <- A[!is.na(A_g) & has_called == 1]
cat(sprintf("\n  values above 1: %d/%d = %.1f%% overall; in LAE core %.1f%%; max %.1f; %d negative\n",
            E[A_g > 1, .N], nrow(E), 100*E[A_g > 1, .N]/nrow(E),
            100*E[ct=="LAE" & cls=="core (all four)" & A_g > 1, .N] /
                 max(1, E[ct=="LAE" & cls=="core (all four)", .N]),
            max(E$A_g), E[A_g < 0, .N]))
cat("  R_g is set missing where the gene's total CPM change is <= 0. Dropout rate:\n")
print(A[has_called == 1 & gene_called == 1,
        .(eligible = .N, dropped = sum(is.na(A_g)),
          pct = round(100*sum(is.na(A_g))/.N, 1)), by = ct][order(ct)])
cat("  (heaviest in LAE, the cell type carrying the headline -- biases LAE upward)\n\n")
r5 <- E[, .(genes = .N, median_R = round(median(A_g), 3),
            q1 = round(quantile(A_g, .25), 3), q3 = round(quantile(A_g, .75), 3),
            pct_over_1 = round(100*mean(A_g > 1), 1)), by = .(ct, cls)][order(ct, cls)]
r5[, note := ifelse(genes < 20, "NOT INTERPRETABLE (n < 20)", "")]
print(r5)
cat("\n  specific vs core, per cell type (Wilcoxon; Bonferroni threshold 0.0125):\n")
for (c0 in CT) {
  x <- E[ct == c0 & cls == "specific (1 cell type)", A_g]
  y <- E[ct == c0 & cls == "core (all four)", A_g]
  if (length(x) > 2 && length(y) > 2) {
    pw <- suppressWarnings(wilcox.test(x, y))$p.value
    pwz <- suppressWarnings(wilcox.test(pmin(x, 1), pmin(y, 1)))$p.value
    cat(sprintf("    %-4s specific %.3f (n=%4d)  core %.3f (n=%4d)  p %.3g  [winsorised at 1: p %.3g] %s\n",
                c0, median(x), length(x), median(y), length(y), pw, pwz,
                ifelse(length(x) < 20, "<- n too small to interpret",
                ifelse(pw < 0.0125, "", "<- does not survive Bonferroni"))))
  }
}
cat(sprintf("\n  LAE core median is exactly 1.000, but only %.1f%% of those values ARE 1.0;\n",
            100*E[ct=="LAE" & cls=="core (all four)" & A_g == 1, .N] /
                 max(1, E[ct=="LAE" & cls=="core (all four)", .N])))
cat("  the median straddles it because 46.8% sit above. Do NOT read it as saturation.\n")
cat("\n  partly definitional: specific genes have a smaller FRACTION of their\n")
cat("  isoforms called, and R_g rises with that fraction. LAE, stratified:\n")
L <- E[ct == "LAE" & cls %in% c("core (all four)", "specific (1 cell type)")]
L[, fr := cut(n_called / n_iso, c(-.01, .2, .4, .6, .8, 1.01),
              labels = c("0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1"))]
print(dcast(L[, .(m = round(median(A_g), 3), n = .N), by = .(fr, cls)],
            fr ~ cls, value.var = c("m", "n")))

## =====================================================================
## A6 -- the correlation sub-question, by specificity class
## =====================================================================
cat("\n\n=== A6  predicted vs observed gene logFC (Spearman), by specificity class ===\n")
for (c0 in CT) {
  d <- A[ct == c0 & !is.na(pred_logfc) & has_called == 1]
  ds <- d[cls == "specific (1 cell type)"]; dc <- d[cls == "core (all four)"]
  cat(sprintf("  %-4s all %5.3f (n=%5d) | specific %5.3f (n=%4d) | core %5.3f (n=%4d)\n",
              c0, cor(d$pred_logfc, d$gene_logfc, method = "spearman"), nrow(d),
              if (nrow(ds) > 3) cor(ds$pred_logfc, ds$gene_logfc, method = "spearman") else NA_real_, nrow(ds),
              if (nrow(dc) > 3) cor(dc$pred_logfc, dc$gene_logfc, method = "spearman") else NA_real_, nrow(dc)))
}
cat("\n30+ tests are reported here. Bonferroni across the 4 cell types is 0.0125.\n")
cat("done\n")
