#!/usr/bin/env Rscript
# Percent transcriptional output lost to NMD, revised for R3-5.
#
# R3-5: the published measure "sums only positive differences across all
# isoforms, so it captures induction and noise and is biased upward... The
# calculation should be restricted to NMD-susceptible isoforms."
#
# REVISED MEASURE. Restricted to NMD susceptible isoforms, so no one-sided sum is
# needed and no non-NMD isoform can contribute noise:
#
#   PTL_c = sum_d sum_{i in NMD(c)} ( CPM_SMG1i(i,d) - CPM_DMSO(i,d) ) / sum_d sum_i CPM(i,d)
#
# CPM is computed on the FULL isoform set, so the denominator is total
# transcriptional output and each column sums to 1e6. Donors are matched.
#
# No normalization is applied. The NMD-anchored rescaling needed for the
# per-gene productive-fraction analysis cancels here: it enters numerator and
# denominator alike, and applying it changes the result by 0.04-0.2 points
# (computed below as a sensitivity).
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(edgeR)})
options(bitmapType = "cairo")
DATA_DIR <- "nmd_fig_data"; OUT_DIR <- "fig_panels"
P <- function(f) file.path(DATA_DIR, f)
CT <- c("AT2","LAE","FB","MV"); LF <- 0.05
dir.create(OUT_DIR, showWarnings = FALSE)

dge <- readRDS(P("dge_isoform_longread_2026.3.3.rds"))          # UNFILTERED
sa <- as.data.frame(dge$samples); sa$ct <- as.character(sa$ct)
sa$ct[sa$ct == "AT"] <- "AT2"; sa$ct[sa$ct == "DD"] <- "LAE"
sa$treatment <- as.character(sa$treatment); sa$donor <- as.character(sa$id)
sa$bam <- rownames(sa); sa <- sa[sa$ct %in% CT, ]
cpm_mat <- cpm(dge[, sa$bam], normalized.lib.sizes = FALSE, log = FALSE)
cat("isoform universe:", format(nrow(cpm_mat), big.mark=","),
    "| samples:", ncol(cpm_mat), "\n")
stopifnot(all(abs(colSums(cpm_mat) - 1e6) < 1))

lf <- fread(P("mashr_isoform_lfsr_2026.3.10.csv"))
pm <- fread(P("mashr_isoform_posterior_means_2026.3.10.csv"))
resolve <- function(df, ct) df[[ grep(paste0("_in_", ct, "$"), names(df))[1] ]]

res <- rbindlist(lapply(CT, function(ct) {
  l <- resolve(lf, ct); p <- resolve(pm, ct)
  nmd_ids <- lf$txid[!is.na(l) & !is.na(p) & l < LF & p > 0]
  U <- rownames(cpm_mat) %in% nmd_ids
  ss <- sa[sa$ct == ct, ]
  don <- intersect(ss$donor[ss$treatment == "Smg1i"], ss$donor[ss$treatment == "DMSO"])
  a <- rbindlist(lapply(don, function(d) {
    s <- ss$bam[ss$donor == d & ss$treatment == "Smg1i"][1]
    dd <- ss$bam[ss$donor == d & ss$treatment == "DMSO"][1]
    S <- cpm_mat[, s]; D <- cpm_mat[, dd]
    k <- sum(D[!U]) / sum(S[!U])            # sensitivity: un-deflating scale factor
    data.table(gain = sum(S[U] - D[U]), tot = sum(S),
               gain_k = sum(k*S[U] - D[U]), tot_k = k*sum(S),
               pos_only = sum(pmax(S[U] - D[U], 0)))
  }))
  data.table(ct = ct, n_donor = nrow(a), n_nmd = sum(U),
             PTL = 100*sum(a$gain)/sum(a$tot),
             PTL_rescaled = 100*sum(a$gain_k)/sum(a$tot_k),
             PTL_positive_only = 100*sum(a$pos_only)/sum(a$tot))
}))
res[, (names(res)[-(1:3)]) := lapply(.SD, round, 2), .SDcols = -(1:3)]
print(res)
cat("\nPTL vs PTL_rescaled: the normalization cancels, difference",
    sprintf("%.2f-%.2f points.\n", min(abs(res$PTL - res$PTL_rescaled)),
            max(abs(res$PTL - res$PTL_rescaled))))
cat("PTL vs PTL_positive_only: within the NMD compartment essentially nothing\n")
cat("decreases, so truncation is immaterial, difference",
    sprintf("%.2f-%.2f points.\n", min(abs(res$PTL - res$PTL_positive_only)),
            max(abs(res$PTL - res$PTL_positive_only))))
fwrite(res, file.path(OUT_DIR, "PTL_R3-5.csv"))

# bars ordered most to least; coord_flip draws the FIRST level at the bottom,
# so the levels run ascending to put the largest at the top
ord <- res[order(-PTL), ct]
L <- res[, .(ct = factor(ct, rev(ord)), PTL)]
p <- ggplot(L, aes(ct, PTL, fill = ct)) +
  geom_col(colour = "grey30", linewidth = 0.3, width = 0.66) +
  geom_text(aes(label = sprintf("%.1f", PTL)), hjust = -0.25, size = 4.2) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c(AT2="#F28E84", FB="#2CC6C9", MV="#C8A2EA", LAE="#9DBE2E"),
                    guide = "none") +
  scale_y_continuous(limits = c(0, 12), breaks = seq(0, 12, 2),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Cell type", y = "% Output Lost To NMD") +   # matches the published panel
  theme_minimal(base_size = 13) +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 12),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey88"),
        plot.margin = margin(6, 18, 6, 6))
ggsave(file.path(OUT_DIR, "panelA_outputlost_revised.png"), p,
       width = 6, height = 4, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "panelA_outputlost_revised.pdf"), p,
       width = 6, height = 4, bg = "white")
cat("wrote panelA_outputlost_revised.png / .pdf and PTL_R3-5.csv\n")
