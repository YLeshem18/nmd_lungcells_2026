#!/usr/bin/env Rscript
# A2: leading-edge gene counts for the UPR-related pathways in the short-read gene GSEA.
#
# Reports (a) the leading-edge union of the three named pathways at several significance
# thresholds and under both cell-type rules, and (b) an exhaustive sweep over subsets of
# all UPR-related pathways, so the sensitivity of the count to those choices is visible.
# Candidates are not pre-filtered on significance: under the all-cell-types rule a
# never-significant pathway still contributes leading-edge genes.
suppressPackageStartupMessages(library(data.table))
local({a<-commandArgs(trailingOnly=FALSE);f<-sub("^--file=","",a[grep("^--file=",a)]);d<-if(length(f)) dirname(normalizePath(f)) else getwd();repeat{q<-file.path(d,"_lib","paths.R");if(file.exists(q)){source(q,local=globalenv());break};nd<-dirname(d);if(nd==d) stop("cannot locate _lib/paths.R");d<-nd}})
res <- readRDS(file.path(nmd_revision_out(), "a2_fgsea_sr.rds"))
CTS <- c("AT2","LAE","FB","MV")

pats <- unique(unlist(lapply(res, function(r) r$pathway)))
key  <- grep(paste0("UNFOLDED|TOPOLOGICALLY_INCORRECT|ENDOPLASMIC_RETICULUM_STRESS|",
                    "PERK|ATF4|ATF6|IRE1|XBP1|CHAPERON"), pats, value = TRUE)
cat(sprintf("%d candidate pathways (previous net found 22)\n", length(key)))

le <- function(p, sig_only, padj_cut = 0.05) {
  g <- character(0)
  for (ct in CTS) {
    r <- res[[ct]]; i <- which(r$pathway == p); if (!length(i)) next
    if (sig_only && (is.na(r$padj[i]) || r$padj[i] >= padj_cut || r$NES[i] <= 0)) next
    g <- union(g, r$leadingEdge[[i]])
  }
  g
}

TRIO <- c("GOBP_CELLULAR_RESPONSE_TO_TOPOLOGICALLY_INCORRECT_PROTEIN",
          "GOBP_CELLULAR_RESPONSE_TO_UNFOLDED_PROTEIN",
          "REACTOME_UNFOLDED_PROTEIN_RESPONSE_UPR")

cat("\n=== can the NAMED TRIO give 75 under ANY rule? ===\n")
for (cut in c(0.01, 0.05, 0.10, 0.25, 1.0)) {
  for (so in c(TRUE, FALSE)) {
    u <- length(Reduce(union, lapply(TRIO, le, sig_only = so, padj_cut = cut)))
    cat(sprintf("  union  padj<%-5s sig_only=%-5s -> %3d%s\n", cut, so, u,
                ifelse(u == 75, "   <== 75", "")))
  }
}
# intersection and per-cell-type readings
for (ct in CTS) {
  g <- character(0)
  for (p in TRIO) { r <- res[[ct]]; i <- which(r$pathway == p)
    if (length(i)) g <- union(g, r$leadingEdge[[i]]) }
  cat(sprintf("  union within %-4s alone (ignoring significance) -> %3d%s\n", ct, length(g),
              ifelse(length(g) == 75, "   <== 75", "")))
}
inter <- Reduce(intersect, lapply(TRIO, le, sig_only = TRUE))
cat(sprintf("  INTERSECTION of the trio (sig CTs) -> %d\n", length(inter)))

cat("\n=== complete subset sweep, NO pre-filter, sizes 1-4, both rules ===\n")
hits <- list()
for (k in 1:4) for (cb in combn(seq_along(key), k, simplify = FALSE)) {
  set <- key[cb]
  for (so in c(TRUE, FALSE)) {
    u <- length(Reduce(union, lapply(set, le, sig_only = so)))
    if (u %in% c(75, 95)) hits[[length(hits)+1]] <- list(n=u, so=so, set=set)
  }
}
cat(sprintf("  %d subsets give 75 or 95\n", length(hits)))
n75 <- sum(sapply(hits, function(h) h$n == 75))
n95 <- sum(sapply(hits, function(h) h$n == 95))
cat(sprintf("    %d give 75, %d give 95\n", n75, n95))
with_ire <- sum(sapply(hits, function(h)
  h$n == 75 && any(grepl("IRE1", h$set))))
cat(sprintf("    of the 75-hits, %d of %d contain an IRE1 term\n", with_ire, n75))
cat("\n  first 12 of the 75-hits:\n")
shown <- 0
for (h in hits) if (h$n == 75 && shown < 12) {
  shown <- shown + 1
  cat(sprintf("    sig_only=%-5s %s\n", h$so,
      paste(sub("^(GOBP|HALLMARK|REACTOME)_", "", h$set), collapse=" + ")))
}
