suppressPackageStartupMessages(library(data.table))
# Gene-side background: do genes WITHOUT an NMD susceptible isoform also contain
# a significant junction? With ~half of tested junctions significant, "contains
# one" may not discriminate at all.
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
expand <- function(v) unique(unlist(strsplit(unique(v[!is.na(v)]), "[|:]+")))
gi <- fread(file.path(SP, "gene_iso.tsv")); gi[, gene_id := strip_ver(gene_id)]
res <- readRDS(file.path(SP, "r12cii_junctions.rds"))
cat("ct    NMD genes with sig junction%   non-NMD genes with sig junction%   ratio\n")
for (ct0 in c("AT2","LAE","FB","MV")) {
  J <- unique(res[[ct0]], by="intron"); J[, gene_id := strip_ver(gene_id)]
  te <- J[status=="Success" & !is.na(gene_id)]
  withsig <- expand(te[!is.na(padj) & padj<0.05, gene_id])
  allg    <- expand(te$gene_id)
  nmd     <- intersect(gi[ct==ct0 & n_iso_nmd>0, gene_id], allg)
  nonnmd  <- intersect(gi[ct==ct0 & n_iso_nmd==0, gene_id], allg)
  a <- 100*mean(nmd %in% withsig); b <- 100*mean(nonnmd %in% withsig)
  cat(sprintf("%-4s %28.1f %33.1f %8.2f   (n NMD %s, n non-NMD %s)\n",
      ct0, a, b, a/b, format(length(nmd), big.mark=","), format(length(nonnmd), big.mark=",")))
}

