suppressPackageStartupMessages({library(data.table); library(edgeR)})
# Run from the project root, or point NMD_PROJ at it.
if (nzchar(Sys.getenv("NMD_PROJ"))) setwd(Sys.getenv("NMD_PROJ"))
P <- function(f) file.path("nmd_fig_data", f)
CT <- c("AT2","LAE","FB","MV"); LF <- 0.05
dge <- readRDS(P("dge_isoform_longread_2026.3.3.rds"))
sa <- as.data.frame(dge$samples); sa$ct <- as.character(sa$ct)
sa$ct[sa$ct=="AT"] <- "AT2"; sa$ct[sa$ct=="DD"] <- "LAE"
sa$treatment <- as.character(sa$treatment); sa$donor <- as.character(sa$id)
sa$bam <- rownames(sa); sa <- sa[sa$ct %in% CT, ]
m <- cpm(dge[, sa$bam], normalized.lib.sizes = FALSE, log = FALSE)
lf <- fread(P("mashr_isoform_lfsr_2026.3.10.csv"))
pm <- fread(P("mashr_isoform_posterior_means_2026.3.10.csv"))
rs <- function(df, ct) df[[ grep(paste0("_in_", ct, "$"), names(df))[1] ]]

per <- rbindlist(lapply(CT, function(ct) {
  l <- rs(lf, ct); p <- rs(pm, ct)
  U <- rownames(m) %in% lf$txid[!is.na(l) & !is.na(p) & l < LF & p > 0]
  ss <- sa[sa$ct == ct, ]
  don <- intersect(ss$donor[ss$treatment=="Smg1i"], ss$donor[ss$treatment=="DMSO"])
  rbindlist(lapply(don, function(d) {
    S <- m[, ss$bam[ss$donor==d & ss$treatment=="Smg1i"][1]]
    D <- m[, ss$bam[ss$donor==d & ss$treatment=="DMSO"][1]]
    data.table(ct, donor = d, gain = sum(S[U]-D[U]), tot = sum(S),
               pct = 100*sum(S[U]-D[U])/sum(S))
  }))
}))
cat("=== per-donor PTL ===\n"); print(per[, .(ct, donor, pct = round(pct,2))])
cat("\n=== pooled (ratio of sums) vs mean of per-donor ratios ===\n")
print(per[, .(n = .N,
              pooled = round(100*sum(gain)/sum(tot), 3),
              mean_of_ratios = round(mean(pct), 3),
              sd_across_donors = round(sd(pct), 2),
              min = round(min(pct),2), max = round(max(pct),2)), by = ct])
cat("\nEvery sample's CPM column sums to 1e6, so the per-donor denominators are\n")
cat("identical and the two estimators coincide exactly.\n")
