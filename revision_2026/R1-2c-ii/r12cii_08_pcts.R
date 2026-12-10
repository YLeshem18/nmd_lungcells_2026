#!/usr/bin/env Rscript
# The two plain percentages, framed as asked:
#   (a) of the junctions LeafCutter calls significant, what % lie in a gene that
#       carries at least one NMD susceptible isoform?
#   (b) of the genes carrying an NMD susceptible isoform, what % contain at least
#       one significant LeafCutter junction?
#
# LeafCutter significance is CLUSTER level, so a "significant junction" is one in
# a cluster with status Success and BH-adjusted p < 0.05. Reported with and
# without the conventional |deltapsi| >= 0.1 effect filter.
#
# Fixes applied from the audit:
#   - strip_ver now removes versions before "::" and "|" too, not just at the end
#   - "::" composite gene ids are split and both genes credited
#   - junctions deduplicated on the FULL intron id (chr:start:end:clu), since the
#     same coordinate triple can sit in more than one cluster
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
B  <- nmd_proj()
CT <- c("AT2","LAE","FB","MV"); SR <- c(AT2="at2", LAE="dd", FB="fb", MV="mv")
strip_ver <- function(x) gsub("\\.[0-9]+", "", x)
expand <- function(v) unique(unlist(strsplit(unique(v[!is.na(v)]), "[|:]+")))

gi <- fread(file.path(SP, "gene_iso.tsv")); gi[, gene_id := strip_ver(gene_id)]
res <- readRDS(file.path(SP, "r12cii_junctions.rds"))

out <- list()
for (ct0 in CT) {
  J <- unique(res[[ct0]], by = "intron")          # one row per leafcutter junction
  J[, gene_id := strip_ver(gene_id)]
  J[, sig  := status == "Success" & !is.na(padj) & padj < 0.05]
  J[, sig1 := sig & abs(deltapsi) >= 0.1]

  nmd_genes <- gi[ct == ct0 & n_iso_nmd > 0, gene_id]
  # universe: junctions leafcutter actually tested, in genes we can assess
  tested <- J[status == "Success" & !is.na(gene_id)]

  for (lab in c("significant", "significant & |dPSI|>=0.1")) {
    S <- if (lab == "significant") tested[sig == TRUE] else tested[sig1 == TRUE]
    # (a) junction-centric
    inNMDgene <- S[, any(expand(gene_id) %in% nmd_genes), by = intron]$V1
    a_pct <- 100 * mean(inNMDgene)
    # (b) gene-centric
    genes_with_sig <- expand(S$gene_id)
    assessable <- intersect(nmd_genes, expand(tested$gene_id))
    b_pct <- 100 * mean(assessable %in% genes_with_sig)
    out[[paste(ct0, lab)]] <- data.table(
      ct = ct0, definition = lab,
      n_junctions_tested = nrow(tested), n_significant = nrow(S),
      pct_sig_in_NMD_gene = round(a_pct, 1),
      n_NMD_genes_assessable = length(assessable),
      pct_NMD_genes_with_sig_junction = round(b_pct, 1))
  }
}
R <- rbindlist(out)
cat("=== LeafCutter significant junctions vs NMD susceptible genes ===\n")
cat("   (NMD susceptible gene = carries >=1 NMD susceptible isoform in that cell type)\n\n")
print(R[definition == "significant"])
cat("\n--- with the conventional |deltapsi| >= 0.1 effect filter ---\n")
print(R[definition != "significant"])

## same, against the SHORT-READ NMD susceptible gene calls (the paper's 3,736)
cat("\n\n=== against the short-read NMD susceptible gene calls ===\n")
srl <- list()
for (ct0 in CT) {
  d <- fread(file.path(B, "nmd_fig_data", sprintf("nmd_mashr_dge_%s_2026.3.10.csv", SR[[ct0]])))
  srl[[ct0]] <- strip_ver(d[adj.P.Val < 0.05 & logFC > 0, ensembl_gene_id_version])
}
for (ct0 in CT) {
  J <- unique(res[[ct0]], by = "intron"); J[, gene_id := strip_ver(gene_id)]
  tested <- J[status == "Success" & !is.na(gene_id)]
  S <- tested[status == "Success" & !is.na(padj) & padj < 0.05]
  a <- 100 * mean(S[, any(expand(gene_id) %in% srl[[ct0]]), by = intron]$V1)
  assessable <- intersect(srl[[ct0]], expand(tested$gene_id))
  b <- 100 * mean(assessable %in% expand(S$gene_id))
  cat(sprintf("  %-4s %.1f%% of significant junctions lie in a short-read NMD susceptible gene | %.1f%% of those genes (n=%s) contain one\n",
              ct0, a, b, format(length(assessable), big.mark = ",")))
}
fwrite(R, file.path(SP, "r12cii_pcts.csv"))
cat("\nwrote r12cii_pcts.csv\n")
