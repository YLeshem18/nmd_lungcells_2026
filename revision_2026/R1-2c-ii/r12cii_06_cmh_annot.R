#!/usr/bin/env Rscript
# The CMH, stratified by junction annotation status.
# If the within-cluster enrichment is really inclusion-vs-skipping rather than NMD
# biology, it should collapse once annotated and novel-only junctions are compared
# separately. If it survives in BOTH strata, it is not a structural artifact.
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
CT <- c("AT2","LAE","FB","MV")

an  <- fread(file.path(SP, "intron_annot.tsv"))
an[, annot := fifelse(n_ref > 0, "annotated", "novel-only")]
res <- readRDS(file.path(SP, "r12cii_junctions.rds"))

cmh <- function(K) {
  ok <- K[, .(ng=sum(gain), nl=sum(1-gain)), by=cluster][ng>0 & nl>0, cluster]
  K <- K[cluster %in% ok]
  if (length(ok) < 5 || nrow(K) == 0) return(NULL)
  tab <- table(factor(K$gain,c(1,0)), factor(K$inNMD,c(1,0)), K$cluster)
  tab <- tab[,, apply(tab,3,function(m) all(rowSums(m)>0) && all(colSums(m)>0)), drop=FALSE]
  if (dim(tab)[3] < 2) return(NULL)
  m <- mantelhaen.test(tab, exact=FALSE)
  list(k=dim(tab)[3], n=nrow(K), or=m$estimate, lo=m$conf.int[1], hi=m$conf.int[2], p=m$p.value)
}

cat("=== Q2 compatibility by annotation status (gaining junctions) ===\n\n")
comp <- list(); strat <- list()
for (ct in CT) {
  J <- merge(res[[ct]], an[, .(chr,start,end,annot,n_ref,n_novel)],
             by=c("chr","start","end"), all.x=TRUE)
  J[is.na(annot), annot := "not in catalogue"]
  # compatibility rate by class x annotation
  cp <- J[!is.na(gainA) & cls %in% c("gains (arm A)","unchanged") & annot != "not in catalogue",
          .(n=.N, pct_inNMD = round(100*mean(cat=="a_in_NMD_susceptible_isoform"),1)),
          by=.(cls, annot)]
  cp[, ct := ct]; comp[[ct]] <- cp

  K <- J[!is.na(gainA) & cls %in% c("gains (arm A)","loses (arm A)") &
           cat %in% c("a_in_NMD_susceptible_isoform","b_only_non_susceptible")]
  K[, inNMD := as.integer(cat=="a_in_NMD_susceptible_isoform")]
  K[, gain  := as.integer(cls=="gains (arm A)")]
  all_r <- cmh(copy(K))
  for (a in c("annotated","novel-only")) {
    r <- cmh(K[annot == a])
    strat[[paste(ct,a)]] <- data.table(ct, stratum=a,
      clusters=if(is.null(r)) NA_integer_ else r$k, junctions=if(is.null(r)) NA_integer_ else r$n,
      OR=if(is.null(r)) NA_real_ else round(r$or,2),
      lo=if(is.null(r)) NA_real_ else round(r$lo,2),
      hi=if(is.null(r)) NA_real_ else round(r$hi,2),
      p=if(is.null(r)) NA_real_ else r$p)
  }
  strat[[paste(ct,"ALL")]] <- data.table(ct, stratum="all junctions",
      clusters=if(is.null(all_r)) NA_integer_ else all_r$k,
      junctions=if(is.null(all_r)) NA_integer_ else all_r$n,
      OR=if(is.null(all_r)) NA_real_ else round(all_r$or,2),
      lo=if(is.null(all_r)) NA_real_ else round(all_r$lo,2),
      hi=if(is.null(all_r)) NA_real_ else round(all_r$hi,2),
      p=if(is.null(all_r)) NA_real_ else all_r$p)

  # inclusion/skipping proxy: among 2-junction clusters, is the GAINER the novel one?
  two <- K[, .N, by=cluster][N==2, cluster]
  T2 <- K[cluster %in% two]
  w <- dcast(T2[, .(cluster, gain, annot)], cluster ~ gain, value.var="annot")
  setnames(w, c("cluster","lose_annot","gain_annot"))
  w <- w[!is.na(lose_annot) & !is.na(gain_annot)]
  nn <- w[gain_annot=="novel-only" & lose_annot=="annotated", .N]
  na <- w[gain_annot=="annotated" & lose_annot=="novel-only", .N]
  cat(sprintf("%-4s 2-junction clusters with mixed annotation: gainer novel/loser annotated %d,"
              , ct, nn))
  cat(sprintf(" reverse %d", na))
  if (nn+na > 0) cat(sprintf("  (binom p %.3g)", binom.test(nn, nn+na, 0.5)$p.value))
  cat("\n")
}
cat("\n--- compatibility %, gaining vs unchanged, within annotation stratum ---\n")
CP <- rbindlist(comp)
print(dcast(CP, annot + cls ~ ct, value.var="pct_inNMD"))
cat("\n--- CMH stratified by annotation status ---\n")
S <- rbindlist(strat)
print(S[order(ct, stratum)])
fwrite(S, file.path(SP, "r12cii_cmh_annot.csv"))
cat("\nIf the OR survives in BOTH annotated and novel-only strata, the within-cluster\n")
cat("enrichment is not simply inclusion-vs-skipping structure.\n")
