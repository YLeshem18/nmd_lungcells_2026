#!/usr/bin/env Rscript
# Three versions of "output lost", restricted to NMD susceptible isoforms:
#   (A) RAW CPM, no rescaling          - understates, because the library grew
#   (B) HYBRID as previously run       - mixes scales (NMD raw, productive un-deflated)
#   (C) SCALE-FACTOR                   - one factor per sample, no per-gene anchoring
#
# (C): k = sum_prod CPM_DMSO / sum_prod CPM_SMG1i puts the productive compartment
# back where DMSO had it; k * CPM_SMG1i is then the un-deflated profile.
#   PTL = sum_NMD ( k*CPM_SMG1i - CPM_DMSO ) / ( k * sum_all CPM_SMG1i )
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
  U <- anc & cl=="unprod"; Pr <- anc & cl=="prod"
  dmso <- cs[trt[cs]=="DMSO"]; smg <- cs[trt[cs]=="Smg1i"]
  dm <- rowMeans(raw[, dmso, drop=FALSE])
  pidx <- Pr; Pd <- tapply(dm[pidx], g[pidx], sum)
  iu <- which(U); pg <- Pd[g[iu]]; hp <- !is.na(pg) & pg>0
  sh <- ifelse(hp, dm[iu]/pg, NA); ia <- iu[hp]; ina <- iu[!hp]
  donors <- intersect(don[dmso], don[smg])
  a <- rbindlist(lapply(donors, function(d) {
    s <- smg[don[smg]==d][1]; dd <- dmso[don[dmso]==d][1]
    col <- raw[, s]; D <- raw[, dd]
    # (A) raw
    A_num <- sum(col[U] - D[U]); A_den <- sum(col[anc])
    # (B) hybrid as previously run
    Pgs <- tapply(col[pidx], g[pidx], sum); nc <- col
    nc[ia] <- Pgs[g[ia]]*sh[hp]; nc[ina] <- dm[ina]; nc[!is.finite(nc)] <- 0
    adjv <- nc*(1e6/sum(nc)); hyb <- adjv; hyb[U] <- col[U]
    B_num <- sum(hyb[U] - D[U]); B_den <- sum(hyb[anc])
    # (C) single scale factor
    k <- sum(D[Pr]) / sum(col[Pr])
    C_num <- sum(k*col[U] - D[U]); C_den <- k*sum(col[anc])
    data.table(k, A_num, A_den, B_num, B_den, C_num, C_den)
  }))
  data.table(ct = ct, mean_k = round(mean(a$k), 4),
             raw          = round(100*sum(a$A_num)/sum(a$A_den), 2),
             hybrid_prev  = round(100*sum(a$B_num)/sum(a$B_den), 2),
             scale_factor = round(100*sum(a$C_num)/sum(a$C_den), 2))
}))
print(out)
cat("\nk > 1 means the productive compartment was deflated under SMG1i and the\n")
cat("observed NMD gain understates the true gain by that factor.\n")
