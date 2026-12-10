suppressPackageStartupMessages(library(data.table))
# The background these percentages need. "66% of significant junctions lie in an
# NMD susceptible gene" is meaningless unless we know what fraction of ALL tested
# junctions do. If the background is also ~66%, the statistic says nothing.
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
strip_ver <- function(x) gsub("\\.[0-9]+", "", x)
gi <- fread(file.path(SP, "gene_iso.tsv")); gi[, gene_id := strip_ver(gene_id)]
res <- readRDS(file.path(SP, "r12cii_junctions.rds"))
cat("ct    significant%   non-significant%   all tested%   ratio sig/nonsig\n")
for (ct0 in c("AT2","LAE","FB","MV")) {
  J <- unique(res[[ct0]], by = "intron"); J[, gene_id := strip_ver(gene_id)]
  te <- J[status == "Success" & !is.na(gene_id)]
  ng <- gi[ct == ct0 & n_iso_nmd > 0, gene_id]
  te[, inNMD := vapply(strsplit(gene_id, "[|:]+"), function(g) any(g %in% ng), logical(1))]
  s  <- te[!is.na(padj) & padj < 0.05]
  ns <- te[is.na(padj) | padj >= 0.05]
  cat(sprintf("%-4s %12.1f %18.1f %13.1f %15.2f\n", ct0,
              100*mean(s$inNMD), 100*mean(ns$inNMD), 100*mean(te$inNMD),
              mean(s$inNMD)/mean(ns$inNMD)))
}

