#!/usr/bin/env Rscript
# =====================================================================
# R1-2c(ii): are junctions that gain reads under SMG1i in the same genes as the
# long-read NMD susceptible isoforms, and are they structurally compatible?
#
# Gates passed before this runs:
#   0a  deltapsi = DMSO - SMG1i, confirmed three ways (arithmetic identity, the
#       SRSF poison-exon control, and Sanika's own sign check). Rises = NEGATIVE.
#   0b  intron coordinate convention = (1-based end of left exon, 1-based start
#       of right exon). 75-86% of leafcutter IDs match; other 3 candidates 0.0%.
#
# DEVIATION FROM PLAN, stated: the plan asks for TMM size factors taken from the
# short-read gene matrix that produced Table 1. SummarizedExperiment is not
# installed locally, so that object cannot be opened here. We instead compute TMM
# on the junction numerator matrix. TMM is trimmed, so it is still robust to the
# minority of strongly-rising NMD junctions, which was the reason for avoiding
# raw library totals (para 949 library inflation). It is NOT identical to Table 1's
# factors. Revisit if the gene-level factors become readable.
# =====================================================================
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
ARM <- c(AT2 = "AT2", LAE = "DD", FB = "FB", MV = "MV")
CT  <- names(ARM)
FDR <- 0.05; DPSI <- 0.1

# ---------------------------------------------------------------- long-read side
# VERSION SUFFIXES: intron_flags and gene_spans carry versioned gene IDs
# (ENSG00000237491.11) straight from the GTF, while gene_iso was keyed on the
# version-stripped IDs used in Supplemental Table S6. Joining them unstripped
# silently yields an EMPTY intersection -- it produced "Q1 universe: 0 genes" on
# the first run. Strip once, here, on every side.
strip_ver <- function(x) gsub("\\.[0-9]+(?=(\\||$))", "", x, perl = TRUE)

fl <- fread(file.path(SP, "intron_flags.tsv"))
fl[, gene_id := strip_ver(gene_id)]
setkey(fl, chr, start, end)
gs <- fread(file.path(SP, "gene_spans.tsv"), col.names = c("chr","gstart","gend","gene_id"))
gs[, gene_id := strip_ver(gene_id)]
gi <- fread(file.path(SP, "gene_iso.tsv"))
gi[, gene_id := strip_ver(gene_id)]
stopifnot(!any(grepl("\\.[0-9]+$", c(fl$gene_id, gs$gene_id, gi$gene_id))))
cat(sprintf("isocall introns %s | gene spans %s\n",
            format(nrow(fl), big.mark=","), format(nrow(gs), big.mark=",")))

res <- list(); q1 <- list(); q2 <- list(); ctrl <- list()

for (ct in CT) {
  a <- ARM[[ct]]
  cat("\n==================== ", ct, " ====================\n", sep="")

  ## ---------- ARM A: absolute junction reads, donor-blocked NB model ----------
  pc <- fread(file.path(SP, paste0("perind_", a, ".txt")), sep = " ", header = TRUE)
  idcol <- names(pc)[1]; samples <- setdiff(names(pc), idcol)
  stopifnot(length(samples) == if (a == "DD") 8 else 6)
  num <- as.data.table(lapply(samples, function(s)
            as.integer(sub("/.*", "", pc[[s]]))))
  setnames(num, samples)
  jid <- pc[[idcol]]
  trt <- factor(ifelse(grepl("Smg1i", samples), "SMG1i", "DMSO"), c("DMSO","SMG1i"))
  # donor is the trailing 3-digit + letter token before the condition, e.g.
  # AT2001V_Smg1i -> 001V. A leading [A-Z]+ fails because "AT2" contains a digit.
  don <- factor(sub("^.*([0-9]{3}[A-Z])_.*$", "\\1", samples))
  stopifnot(nlevels(don) == if (a=="DD") 4 else 3, all(table(trt) == nlevels(don)))

  y <- DGEList(counts = as.matrix(num), genes = data.frame(intron = jid))
  keep <- filterByExpr(y, group = trt)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  design <- model.matrix(~ don + trt)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  tt <- as.data.table(topTags(glmQLFTest(fit, coef = ncol(design)), n = Inf)$table)
  tt[, c("chr","start","end","clu") := tstrsplit(intron, ":", fixed = TRUE)]
  tt[, `:=`(start = as.integer(start), end = as.integer(end),
            cluster = paste(chr, clu, sep = ":"))]
  tt[, gainA := FDR < 0.05 & logFC > 0]
  cat(sprintf("  arm A: %s junctions tested of %s; prior df %.1f; %s gain, %s lose\n",
              format(nrow(tt), big.mark=","), format(length(jid), big.mark=","),
              fit$df.prior[1], format(sum(tt$gainA), big.mark=","),
              format(sum(tt$FDR<0.05 & tt$logFC<0), big.mark=",")))

  ## ---------- ARM B: leafcutter relative usage ----------
  ef <- fread(file.path(SP, paste0("eff_", a, ".txt")))
  setnames(ef, c("intron","deltapsi"))
  cs <- fread(file.path(SP, paste0("clusig_", a, ".txt")))
  setnames(cs, "p.adjust", "padj")
  ef[, c("chr","start","end","clu") := tstrsplit(intron, ":", fixed = TRUE)]
  ef[, `:=`(start = as.integer(start), end = as.integer(end),
            cluster = paste(chr, clu, sep = ":"))]
  ef <- merge(ef, cs[, .(cluster, status, padj)], by = "cluster", all.x = TRUE)
  ef[, gainB := status == "Success" & !is.na(padj) & padj < FDR & deltapsi <= -DPSI]
  ef[, loseB := status == "Success" & !is.na(padj) & padj < FDR & deltapsi >=  DPSI]
  cat(sprintf("  arm B: %s clusters Success, %s significant; %s junctions gain, %s lose\n",
              format(sum(cs$status=="Success"), big.mark=","),
              format(sum(cs$status=="Success" & cs$padj<FDR, na.rm=TRUE), big.mark=","),
              format(sum(ef$gainB), big.mark=","), format(sum(ef$loseB), big.mark=",")))

  J <- merge(ef[, .(chr,start,end,cluster,intron,deltapsi,status,padj,gainB,loseB)],
             tt[, .(chr,start,end,logFC,FDR,gainA)], by = c("chr","start","end"), all.x = TRUE)
  cat(sprintf("  arms agree on direction for %.1f%% of junctions tested in both\n",
              100*mean(J[!is.na(gainA) & (gainA|gainB), gainA == gainB])))

  ## ---------- attach long-read structure ----------
  J <- merge(J, fl, by = c("chr","start","end"), all.x = TRUE)
  J[, in_catalogue := !is.na(n_tx)]
  nmdcol <- paste0("n_nmd_", ct)
  J[, n_nmd := get(nmdcol)]
  # gene: exact-intron gene when catalogued, else containment in a gene span
  setkey(gs, chr, gstart, gend)
  nomatch <- J[is.na(gene_id)]
  if (nrow(nomatch)) {
    ov <- foverlaps(nomatch[, .(chr, gstart = start, gend = end, intron)],
                    gs, by.x = c("chr","gstart","gend"), type = "within", nomatch = NULL)
    sp <- ov[, .(gene_id = paste(sort(unique(gene_id)), collapse="|")), by = intron]
    J[sp, gene_id := i.gene_id, on = "intron"]
  }
  J[, has_gene := !is.na(gene_id) & gene_id != "NA"]

  ## ---------- Q2: compatibility categories ----------
  J[, cat := fifelse(!has_gene, "d_gene_not_in_catalogue",
              fifelse(!in_catalogue, "c_absent_from_all_isoforms",
              fifelse(n_nmd > 0, "a_in_NMD_susceptible_isoform",
                                 "b_only_non_susceptible")))]
  J[, cls := fifelse(gainA %in% TRUE, "gains (arm A)",
              fifelse(FDR < 0.05 & logFC < 0, "loses (arm A)", "unchanged"))]
  tabA <- dcast(J[!is.na(gainA), .N, by = .(cls, cat)], cat ~ cls, value.var="N", fill=0)
  pct  <- dcast(J[!is.na(gainA), .(p = round(100*.N/sum(.N),1)), by = .(cls, cat)][
                 , .(cat, cls, p)], cat ~ cls, value.var="p", fill=0)
  cat("\n  Q2 compatibility, counts:\n"); print(tabA)
  cat("  Q2 compatibility, % within class:\n")
  print(J[!is.na(gainA), .(n=.N), by=.(cls,cat)][, pct := round(100*n/sum(n),1), by=cls][
          order(cls,cat)])

  ## ---------- Q1: gene-set overlap ----------
  gset <- unique(J[gainA %in% TRUE & has_gene, .(gene_id)])[, gene_id]
  gset <- unique(unlist(strsplit(gset, "|", fixed = TRUE)))
  ctx <- ct                      # avoid the column/variable name clash in gi
  gnmd <- gi[ct == ctx & n_iso_nmd > 0, gene_id]
  gtest<- gi[ct == ctx, gene_id]
  # testable by both: gene has a Success cluster AND a tested isoform
  gsucc <- unique(J[status == "Success" & has_gene, gene_id])
  gsucc <- unique(unlist(strsplit(gsucc, "|", fixed = TRUE)))
  univ <- intersect(gsucc, gtest)
  # fail loudly: an ID-format mismatch shows up as an empty universe, which the
  # first run printed as a row of zeros instead of an error.
  stopifnot(length(univ) > 1000, length(gset) > 0, length(gnmd) > 0)
  A <- intersect(gset, univ); B <- intersect(gnmd, univ)
  n11 <- length(intersect(A,B)); n10 <- length(setdiff(A,B))
  n01 <- length(setdiff(B,A));  n00 <- length(univ) - n11 - n10 - n01
  ft <- fisher.test(matrix(c(n11,n10,n01,n00), 2))
  cat(sprintf("\n  Q1 universe (Success cluster AND tested isoform): %s genes\n",
              format(length(univ), big.mark=",")))
  cat(sprintf("     junction-gain genes %s | NMD susceptible isoform genes %s | overlap %s\n",
              format(length(A),big.mark=","), format(length(B),big.mark=","),
              format(n11,big.mark=",")))
  cat(sprintf("     Jaccard %.3f | Fisher OR %.2f (%.2f-%.2f) p %.3g\n",
              n11/length(union(A,B)), ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value))

  q1[[ct]] <- data.table(ct, universe=length(univ), gain_genes=length(A),
                         nmd_genes=length(B), overlap=n11,
                         jaccard=round(n11/length(union(A,B)),3),
                         OR=round(ft$estimate,2), p=ft$p.value)
  q2[[ct]] <- J[!is.na(gainA), .(n=.N), by=.(cls,cat)][, ct := ct][]
  res[[ct]] <- J
}

cat("\n\n================ Q1 SUMMARY ================\n"); print(rbindlist(q1))
cat("\n================ Q2 SUMMARY (% within class) ================\n")
qq <- rbindlist(q2)[, pct := round(100*n/sum(n),1), by=.(ct,cls)]
print(dcast(qq[cls=="gains (arm A)"], cat ~ ct, value.var="pct", fill=0))
cat("\nsame, for unchanged junctions (the background):\n")
print(dcast(qq[cls=="unchanged"], cat ~ ct, value.var="pct", fill=0))
saveRDS(res, file.path(SP, "r12cii_junctions.rds"))
fwrite(rbindlist(q1), file.path(SP, "r12cii_q1.csv"))
fwrite(qq, file.path(SP, "r12cii_q2.csv"))
cat("\nwrote r12cii_q1.csv, r12cii_q2.csv, r12cii_junctions.rds\n")
