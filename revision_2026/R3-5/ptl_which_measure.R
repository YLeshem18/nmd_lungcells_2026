#!/usr/bin/env Rscript
# Which measure is more accurate: hybrid (NMD gain MINUS productive change) or
# NMD-gain-only? It turns on what the productive term is.
#
#   If it is RESIDUAL NORMALIZATION ERROR -> the hybrid corrects it, use hybrid.
#   If it is a REAL secondary transcriptional response to NMD inhibition -> it is
#      not "output lost to NMD", and subtracting it mislabels the measure.
#
# Diagnostic: genes with NO NMD susceptible isoform receive no within-gene
# re-anchoring; they move only through the global rescale. If the adjusted
# profile leaves THOSE genes unchanged against DMSO, the normalization is clean
# globally and the decline seen in NMD genes is not a normalization artifact.
suppressPackageStartupMessages({library(data.table)})
# Run from the project root, or point NMD_PROJ at it.
if (nzchar(Sys.getenv("NMD_PROJ"))) setwd(Sys.getenv("NMD_PROJ"))
P <- function(f) file.path("nmd_fig_data", f)
CT <- c("AT2","LAE","FB","MV"); LF <- 0.05

dge  <- readRDS(P("dge_isoform_longread_filtered_2026.3.3.rds"))
samp <- as.data.frame(dge$samples); samp$ct <- as.character(samp$ct)
samp$ct[samp$ct=="AT"] <- "AT2"; samp$ct[samp$ct=="DD"] <- "LAE"
samp$treatment <- as.character(samp$treatment); samp$sid <- as.character(samp$id)
samp <- samp[samp$ct %in% CT, ]; counts <- dge$counts[, rownames(samp)]
lf <- fread(P("mashr_isoform_lfsr_2026.3.10.csv"))
pm <- fread(P("mashr_isoform_posterior_means_2026.3.10.csv"))
resolve <- function(df, ct) df[[ grep(paste0("_in_", ct, "$"), names(df))[1] ]]
i2g <- data.table(isoform_id = lf$txid, gene_id = lf$gene_id)
sq <- fread(P("nmd_lungcells_classification.txt"), select = c("isoform","coding"))
PC <- merge(sq, unique(i2g), by.x="isoform", by.y="isoform_id")[
        , .(pc = any(coding=="coding")), by=gene_id][pc==TRUE, gene_id]

out <- rbindlist(lapply(CT, function(ct) {
  l <- resolve(lf, ct); p <- resolve(pm, ct)
  unp <- !is.na(l) & !is.na(p) & l < LF & p > 0
  cls <- setNames(ifelse(unp,"unprod","prod"), lf$txid)
  cs <- rownames(samp)[samp$ct==ct]; cnt <- counts[, cs, drop=FALSE]
  trt <- setNames(samp[cs,"treatment"], cs); don <- setNames(samp[cs,"sid"], cs)
  raw <- sweep(cnt, 2, colSums(cnt), "/")*1e6
  ids <- rownames(raw); g <- i2g$gene_id[match(ids, i2g$isoform_id)]; cl <- cls[ids]
  anc <- !is.na(g) & !grepl("::", g, fixed=TRUE) & !is.na(cl) & g %in% PC
  dmso <- cs[trt[cs]=="DMSO"]; smg <- cs[trt[cs]=="Smg1i"]
  dm <- rowMeans(raw[, dmso, drop=FALSE])
  pidx <- anc & cl=="prod"; Pd <- tapply(dm[pidx], g[pidx], sum)
  iu <- which(anc & cl=="unprod"); pg <- Pd[g[iu]]
  hp <- !is.na(pg) & pg>0; sh <- ifelse(hp, dm[iu]/pg, NA); ia <- iu[hp]; ina <- iu[!hp]
  # genes WITH vs WITHOUT any NMD susceptible isoform
  nmd_genes <- unique(g[anc & cl=="unprod"])
  inNMDgene <- anc & g %in% nmd_genes
  pure_prod <- anc & !(g %in% nmd_genes)          # no re-anchoring applied
  donors <- intersect(don[dmso], don[smg])
  a <- rbindlist(lapply(donors, function(d) {
    s <- smg[don[smg]==d][1]; dd <- dmso[don[dmso]==d][1]
    col <- raw[, s]
    Pgs <- tapply(col[pidx], g[pidx], sum); nc <- col
    nc[ia] <- Pgs[g[ia]]*sh[hp]; nc[ina] <- dm[ina]; nc[!is.finite(nc)] <- 0
    adj <- nc*(1e6/sum(nc))
    data.table(
      nonNMD_adj_minus_dmso = sum(adj[pure_prod] - raw[pure_prod, dd]),
      nonNMD_dmso           = sum(raw[pure_prod, dd]),
      NMDgene_prod_change   = sum(adj[inNMDgene & cl=="prod"] -
                                  raw[inNMDgene & cl=="prod", dd]),
      NMDgene_prod_dmso     = sum(raw[inNMDgene & cl=="prod", dd]))
  }))
  data.table(ct = ct,
    nonNMD_genes_pct_change = 100*sum(a$nonNMD_adj_minus_dmso)/sum(a$nonNMD_dmso),
    NMDgene_productive_pct_change = 100*sum(a$NMDgene_prod_change)/sum(a$NMDgene_prod_dmso))
}))
out[, (names(out)[-1]) := lapply(.SD, round, 2), .SDcols = -1]
print(out)
cat("\nIf the non-NMD-gene column is ~0, the global normalization is clean and the\n")
cat("productive decline inside NMD genes is a real response, not an artifact.\n")
