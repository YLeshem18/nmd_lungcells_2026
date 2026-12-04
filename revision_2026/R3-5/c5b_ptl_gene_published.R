#!/usr/bin/env Rscript
# Does the published PTL-gene (11.1% AT2 to 12.5% MV) come from LONG-READ isoform
# CPM aggregated to genes, as transcriptional_ouput.Rmd says it does?
#
# If this reproduces, it proves the short-read gene PTL is a DIFFERENT measure
# and not a like-for-like restriction of the published one.
#
# Published recipe (transcriptional_ouput.Rmd):
#   dge        <- readRDS("long_read/dge_isoform_longread_2026.3.3.rds")   # UNFILTERED
#   cpm_mat    <- cpm(dge[, samp$bam_id], normalized.lib.sizes = FALSE)    # line 133
#   keep_iso   <- intersect(rownames(cpm_mat), iso_to_gene$txid)           # line 472
#   cpm_gene   <- rowsum(cpm_mat[keep_iso, ], group = gene_ids)            # line 480
#   delta      <- pmax(SMG1i - DMSO, 0) per donor, summed; / sum(SMG1i)
suppressMessages({library(data.table); library(edgeR)})
# Run from the project root, or point NMD_PROJ at it.
if (nzchar(Sys.getenv("NMD_PROJ"))) setwd(Sys.getenv("NMD_PROJ"))
cells <- c("AT2","LAE","FB","MV")

dge <- readRDS("nmd_fig_data/dge_isoform_longread_2026.3.3.rds")
s <- as.data.table(dge$samples, keep.rownames = "skey")
s[, `:=`(cell = as.character(ct), donor = as.character(id),
         treat = as.character(treatment))]
stopifnot(nrow(s) == 26L, setequal(s$cell, cells))

cpm_mat <- cpm(dge, normalized.lib.sizes = FALSE, log = FALSE)
cat(sprintf("isoform CPM matrix: %d isoforms x %d samples\n", nrow(cpm_mat), ncol(cpm_mat)))

# isoform -> gene, from dge$genes$gene_id -- the map the Rmd actually uses
# (L108 iso_info <- dge$genes %>% select(txid, gene_id, hgnc_symbol);
#  L490 iso_to_gene <- filter(!is.na(gene_id) & gene_id != "")).
# NOT SQANTI associated_gene: that is a different partition (33,071 groups vs
# 30,355; 2,165 SQANTI genes split across >1 gene_id and 4,388 gene_ids merge
# >1 SQANTI gene) and it shifts PTL-gene by 0.04-0.10 pp, enough to push MV to
# 12.5545 -> 12.6 against the published 12.5.
g <- dge$genes
stopifnot(identical(rownames(dge$counts), as.character(g$txid)))   # row alignment
gid <- as.character(g$gene_id)
keep <- !is.na(gid) & gid != ""
cat(sprintf("isoforms with a gene_id: %d of %d\n", sum(keep), nrow(cpm_mat)))
cg <- rowsum(cpm_mat[keep, , drop = FALSE], group = gid[keep])
cat(sprintf("gene-aggregated CPM: %d genes\n\n", nrow(cg)))

ptl <- function(M, positive_only = TRUE, denom_all = TRUE) {
  o <- list()
  # NB the loop variable must NOT be called `ct`: s has a column of that name and
  # data.table would resolve `cell == ct` to the column, making the filter
  # always TRUE (every cell type then returns the same all-donor value).
  for (CT in cells) {
    x <- s[cell == CT]
    stopifnot(nrow(x) > 0L, all(x$cell == CT))
    don <- intersect(x[treat == "DMSO", donor], x[treat == "Smg1i", donor])
    num <- 0; den <- 0; per <- numeric(0)
    for (dd in don) {
      a <- x[donor == dd & treat == "Smg1i", skey]; b <- x[donor == dd & treat == "DMSO", skey]
      d <- M[, a] - M[, b]
      if (positive_only) d <- pmax(d, 0)
      num <- num + sum(d); den <- den + sum(M[, a]); per[dd] <- 100 * sum(d) / sum(M[, a])
    }
    o[[CT]] <- list(pct = 100 * num / den, per = per)
  }
  o
}
show <- function(r, lab, target = NULL) {
  cat(sprintf("--- %s ---\n", lab))
  for (ct in cells) cat(sprintf("  %-4s %7.2f%%   per-donor: %s\n", ct, r[[ct]]$pct,
      paste(sprintf("%s %.2f", names(r[[ct]]$per), r[[ct]]$per), collapse = "  ")))
  if (!is.null(target)) cat(sprintf("  [published: %s]\n", target))
  cat("\n")
}

show(ptl(cg,      positive_only = TRUE), "GENE level: positive-only, gene-aggregated long-read CPM",
     "PTL-gene 11.1% (AT2) to 12.5% (MV)")
show(ptl(cpm_mat, positive_only = TRUE), "ISOFORM level: positive-only, all isoforms",
     "PTL-iso 14.4 AT2 / 18.2 LAE")
show(ptl(cg,      positive_only = FALSE), "GENE level: signed over all genes (compositional check, ~0)")
