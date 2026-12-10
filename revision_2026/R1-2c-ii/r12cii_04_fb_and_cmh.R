#!/usr/bin/env Rscript
# Two things, both load-bearing and neither yet done.
#
# (1) TEST MY FB EXPLANATION. I claimed FB's 3,254-up / 44-down asymmetry is a
#     power consequence of its dispersion (BCV 0.394 vs AT2's 0.230) rather than
#     a bug: only the biggest effects clear FB's noise, and the biggest effects
#     are increases. That is an educated guess until the numbers are in. The
#     decisive test: are AT2's significant DOWN junctions small enough in effect
#     that they would sit under FB's detection floor? Plus leave-one-donor-out on
#     FB, since FB029T (the "_clean" pair) carries 1.6x the depth of its peers.
#
# (2) RUN THE CMH. The plan makes cluster-stratified Cochran-Mantel-Haenszel the
#     PRIMARY control for Q2, and the pre-registered rule needs it (>=10 point
#     margin AND CMH OR >= 1.5, p < 0.05). It was never run, so the rule has not
#     actually been evaluated.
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
CT <- c("AT2","LAE","FB","MV"); ARM <- c(AT2="AT2", LAE="DD", FB="FB", MV="MV")

fitct <- function(a, drop_donor = NULL) {
  pc <- fread(file.path(SP, paste0("perind_", a, ".txt")), sep=" ", header=TRUE)
  idcol <- names(pc)[1]; samples <- setdiff(names(pc), idcol)
  don <- sub("^.*([0-9]{3}[A-Z])_.*$", "\\1", samples)
  trt <- ifelse(grepl("Smg1i", samples), "SMG1i", "DMSO")
  keepS <- if (is.null(drop_donor)) rep(TRUE, length(samples)) else don != drop_donor
  num <- as.data.table(lapply(samples[keepS], function(s) as.integer(sub("/.*","",pc[[s]]))))
  d <- factor(don[keepS]); t <- factor(trt[keepS], c("DMSO","SMG1i"))
  y <- DGEList(counts=as.matrix(num), genes=data.frame(intron=pc[[idcol]]))
  y <- y[filterByExpr(y, group=t), , keep.lib.sizes=FALSE]
  y <- normLibSizes(y, method="TMM")
  des <- model.matrix(~ d + t)
  y <- estimateDisp(y, des, robust=TRUE)
  fit <- glmQLFit(y, des, robust=TRUE)
  tt <- as.data.table(topTags(glmQLFTest(fit, coef=ncol(des)), n=Inf)$table)
  list(tt=tt, bcv=sqrt(y$common.dispersion))
}

## ================= (1) the FB explanation =================
cat("=============== TEST OF THE FB EXPLANATION ===============\n")
A <- fitct("AT2"); F <- fitct("FB")
adn <- A$tt[FDR < 0.05 & logFC < 0]
cat(sprintf("\nAT2 significant DOWN junctions: n = %s\n", format(nrow(adn), big.mark=",")))
cat("  |logFC| quantiles:\n"); print(round(quantile(abs(adn$logFC), c(.5,.75,.9,.95,.99)), 3))

fsig <- F$tt[FDR < 0.05]
floor_fb <- min(abs(fsig$logFC))
cat(sprintf("\nFB detection floor (smallest |logFC| reaching FDR<0.05): %.3f\n", floor_fb))
cat(sprintf("FB 5th percentile of |logFC| among significant: %.3f\n",
            quantile(abs(fsig$logFC), .05)))
cat(sprintf("\n==> %.1f%% of AT2's significant DOWN junctions have |logFC| BELOW FB's floor.\n",
            100*mean(abs(adn$logFC) < floor_fb)))
aup <- A$tt[FDR < 0.05 & logFC > 0]
cat(sprintf("    for comparison, %.1f%% of AT2's significant UP junctions are below it.\n",
            100*mean(abs(aup$logFC) < floor_fb)))
cat(sprintf("    AT2 median |logFC|: down %.3f vs up %.3f\n",
            median(abs(adn$logFC)), median(abs(aup$logFC))))

cat("\n-- counting FB at AT2's effect sizes: how many FB junctions exceed\n")
cat("   AT2's median significant |logFC|, regardless of significance? --\n")
for (thr in c(0.5, 1.0, 1.5)) {
  cat(sprintf("   |logFC| > %.1f :  FB up %s, FB down %s   |   AT2 up %s, AT2 down %s\n", thr,
      format(F$tt[logFC >  thr, .N], big.mark=","), format(F$tt[logFC < -thr, .N], big.mark=","),
      format(A$tt[logFC >  thr, .N], big.mark=","), format(A$tt[logFC < -thr, .N], big.mark=",")))
}

cat("\n-- leave-one-donor-out on FB (does FB029T, the 1.6x-depth '_clean' pair, drive it?) --\n")
for (dd in c("001V","027U","029T")) {
  r <- fitct("FB", drop_donor = dd)
  cat(sprintf("   drop %s : BCV %.3f | up %s, down %s | median logFC %+.3f\n", dd, r$bcv,
      format(r$tt[FDR<0.05 & logFC>0, .N], big.mark=","),
      format(r$tt[FDR<0.05 & logFC<0, .N], big.mark=","), median(r$tt$logFC)))
}

## ================= (2) the CMH that was never run =================
cat("\n\n=============== CLUSTER-STRATIFIED CMH (plan's PRIMARY Q2 control) ===============\n")
cat("Within each cluster, do junctions that GAIN reads sit in an NMD susceptible\n")
cat("isoform more often than junctions that LOSE reads in the SAME cluster?\n")
cat("Both arms share a gene, so gene-level confounding (expression, isoform count,\n")
cat("catalogue coverage) cancels. Only clusters with both a gainer and a loser count.\n\n")
res <- readRDS(file.path(SP, "r12cii_junctions.rds"))
out <- list()
for (ct in CT) {
  J <- res[[ct]]
  J <- J[!is.na(gainA) & cls %in% c("gains (arm A)","loses (arm A)") &
           cat %in% c("a_in_NMD_susceptible_isoform","b_only_non_susceptible")]
  J[, inNMD := as.integer(cat == "a_in_NMD_susceptible_isoform")]
  J[, gain  := as.integer(cls == "gains (arm A)")]
  ok <- J[, .(ng = sum(gain), nl = sum(1-gain)), by = cluster][ng > 0 & nl > 0, cluster]
  K <- J[cluster %in% ok]
  if (length(ok) < 5 || nrow(K) == 0) {
    # FB hits this: with only 44 losing junctions there are too few clusters
    # containing both a gainer and a loser to support a within-cluster test.
    cat(sprintf("  %-4s SKIPPED: only %d clusters contain both a gaining and a losing\n",
                ct, length(ok)))
    cat("       junction, so the within-cluster comparison has no usable strata.\n")
    out[[ct]] <- data.table(ct, clusters=length(ok), junctions=nrow(K),
                            CMH_OR=NA_real_, lo=NA_real_, hi=NA_real_, p=NA_real_,
                            mcn_b=NA_integer_, mcn_c=NA_integer_)
    next
  }
  tab <- table(factor(K$gain, c(1,0)), factor(K$inNMD, c(1,0)), K$cluster)
  tab <- tab[, , apply(tab, 3, function(m) all(rowSums(m) > 0) && all(colSums(m) > 0)),
             drop = FALSE]
  mh <- mantelhaen.test(tab, exact = FALSE)
  # 2-junction clusters only -> McNemar special case
  two <- K[, .N, by=cluster][N==2, cluster]
  K2 <- K[cluster %in% two]
  w <- dcast(K2[, .(cluster, gain, inNMD)], cluster ~ gain, value.var="inNMD")
  setnames(w, c("cluster","lose_inNMD","gain_inNMD"))
  b <- w[gain_inNMD==1 & lose_inNMD==0, .N]; c_ <- w[gain_inNMD==0 & lose_inNMD==1, .N]
  mc <- if (b + c_ > 0) binom.test(b, b + c_, 0.5) else NULL
  cat(sprintf("  %-4s clusters with both %s | junctions %s | CMH OR %.2f (%.2f-%.2f) p %.3g\n",
              ct, format(length(ok), big.mark=","), format(nrow(K), big.mark=","),
              mh$estimate, mh$conf.int[1], mh$conf.int[2], mh$p.value))
  cat(sprintf("       2-junction clusters: %s | discordant %d gain-only vs %d lose-only | p %.3g\n",
              format(length(two), big.mark=","), b, c_,
              if (!is.null(mc)) mc$p.value else NA_real_))
  out[[ct]] <- data.table(ct, clusters=length(ok), junctions=nrow(K),
                          CMH_OR=round(mh$estimate,2), lo=round(mh$conf.int[1],2),
                          hi=round(mh$conf.int[2],2), p=mh$p.value,
                          mcn_b=b, mcn_c=c_)
}
S <- rbindlist(out)
cat("\n--- pre-registered rule: margin >= 10 points AND CMH OR >= 1.5 with p < 0.05 ---\n")
marg <- data.table(ct=CT, gains=c(66.7,53.7,72.4,73.4), bg=c(34.6,30.9,36.8,38.6))
marg[, margin := gains - bg]
S <- merge(S, marg[, .(ct, margin)], by="ct")
S[, passes := margin >= 10 & CMH_OR >= 1.5 & p < 0.05]
print(S)
cat(sprintf("\nPASSES IN %d OF 4 CELL TYPES (rule needs >= 3 of 4)\n", sum(S$passes)))
fwrite(S, file.path(SP, "r12cii_cmh.csv"))
