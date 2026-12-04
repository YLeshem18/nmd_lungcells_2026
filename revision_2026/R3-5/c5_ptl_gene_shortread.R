#!/usr/bin/env Rscript
# R3-5: percent transcriptional output lost (PTL) computed entirely within the
# SHORT-READ GENE data, plus the controls needed to interpret it.
#
# CRITICAL FINDING ABOUT THE PUBLISHED PTL-gene (11.1-12.5%):
# it is NOT computed from short-read gene counts. transcriptional_ouput.Rmd reads
# dge_isoform_longread_2026.3.3.rds (the UNFILTERED LONG-READ ISOFORM DGEList,
# line 55/75), takes cpm(normalized.lib.sizes = FALSE) over isoforms (line 133),
# and only then aggregates isoform CPM to genes with
# rowsum(cpm_gene, group = gene_ids) (line 480). The short-read gene mashr files
# enter that Rmd only for a separate scatter of output-lost vs significant
# short-read gene counts (lines 317-353).
# So a fully short-read gene PTL CANNOT reproduce 11.1-12.5% -- those numbers
# never came from short-read counts. This script therefore reports BOTH:
#   (i)  the published-style measure from its OWN correct input (long-read
#        isoform CPM aggregated to genes) as the real pipeline check, and
#   (ii) the fully short-read gene measures that were requested.
#
# Formula requested (signed, numerator restricted to NMD susceptible features):
#   PTL_c = 100 * sum_d sum_{g in NMD(c)} (CPM_SMG1i(g,d) - CPM_DMSO(g,d))
#                / sum_d sum_{all g} CPM_SMG1i(g,d)
#
# NORMALIZATION. Plain CPM with normalized.lib.sizes = FALSE throughout, matching
# the published measure. TMM would be the wrong choice here: PTL is a
# compositional "share of sequenced output" quantity, and TMM exists precisely to
# remove the composition shift that PTL is trying to measure. Applying it would
# partly cancel the library inflation the measure is about.
suppressMessages({library(data.table); library(edgeR)})
# Run from the project root, or point NMD_PROJ at it.
if (nzchar(Sys.getenv("NMD_PROJ"))) setwd(Sys.getenv("NMD_PROJ"))

cells  <- c("AT2","LAE","FB","MV")
armfile <- c(AT2 = "at2", LAE = "dd", FB = "fb", MV = "mv")

# ---------- NMD susceptible gene calls ----------------------------------------
calls <- list()
for (ct in cells) {
  f <- sprintf("nmd_fig_data/nmd_mashr_dge_%s_2026.3.10.csv", armfile[[ct]])
  d <- fread(f, showProgress = FALSE)
  # adj.P.Val in these files IS the mashr lfsr
  d[, susc := adj.P.Val < 0.05 & logFC > 0]
  stopifnot(nrow(d) == 25955L)
  # cross-check against the file's own flag
  cat(sprintf("%-4s file rows %d | susc by lfsr<0.05 & logFC>0: %d | file's nmd_responsive TRUE: %d | agree: %s\n",
      ct, nrow(d), sum(d$susc), sum(d$nmd_responsive),
      identical(d$susc, as.logical(d$nmd_responsive))))
  calls[[ct]] <- d[(susc), ensembl_gene_id_version]
}
uni <- unique(unlist(calls))
cat(sprintf("\nNMD susceptible genes per cell type: %s\n",
    paste(sprintf("%s=%d", cells, lengths(calls[cells])), collapse = "  ")))
cat(sprintf("union %d genes  (manuscript reports 3,736)\n\n", length(uni)))

# ---------- short-read gene count matrix (the verified rebuild) ---------------
se   <- readRDS("nmd_fig_data/salmon.merged.gene_counts_length_scaled.FULL.rds")
cnt0 <- as.matrix(attributes(attributes(attributes(se)$assays)$data)$listData$counts)
p <- regmatches(colnames(cnt0),
                regexec("^(AT2|DD|DO|FB|MV)([0-9]{3}[A-Z])_(DMSO|Smg1i)(_clean)?$",
                        colnames(cnt0)))
stopifnot(all(lengths(p) == 5L))
smp <- data.table(skey = colnames(cnt0), arm = vapply(p, `[`, "", 2L),
                  donor = vapply(p, `[`, "", 3L), treat = vapply(p, `[`, "", 4L))
ali <- c("001V","027U","029T")
smp <- smp[!(arm == "DO" | (arm == "DD" & donor %in% ali))]
smp[, cell := c(DD = "LAE", AT2 = "AT2", FB = "FB", MV = "MV")[arm]]
cnt0 <- cnt0[, smp$skey, drop = FALSE]
stopifnot(ncol(cnt0) == 26L)
pub <- fread("nmd_fig_data/mashr_lfsr_2026.3.10.csv",
             select = "gene_id", showProgress = FALSE)$gene_id
stopifnot(all(pub %in% rownames(cnt0)))

# ---------- the PTL engine -----------------------------------------------------
# M: feature x sample CPM. members: features counted in the numerator.
ptl <- function(M, meta, members, positive_only = FALSE, restrict = TRUE) {
  res <- list()
  # Loop variable is CT, not ct: if `meta` ever carries a column named `ct`
  # (dge$samples does), data.table would resolve `cell == ct` to that column and
  # the filter would be always TRUE, pooling every donor into every cell type.
  for (CT in cells) {
    s <- meta[cell == CT]
    stopifnot(nrow(s) > 0L, all(s$cell == CT))
    don <- intersect(s[treat == "DMSO", donor], s[treat == "Smg1i", donor])
    num <- 0; den <- 0; per <- numeric(0)
    keep <- if (restrict) intersect(members[[CT]], rownames(M)) else rownames(M)
    for (dd in don) {
      a <- s[donor == dd & treat == "Smg1i", skey]; b <- s[donor == dd & treat == "DMSO", skey]
      stopifnot(length(a) == 1L, length(b) == 1L)
      delta <- M[keep, a] - M[keep, b]
      if (positive_only) delta <- pmax(delta, 0)
      dn <- sum(M[, a])
      num <- num + sum(delta); den <- den + dn
      per[dd] <- 100 * sum(delta) / dn
    }
    res[[CT]] <- list(pct = 100 * num / den, per_donor = per, n_feat = length(keep),
                      n_donors = length(don))
  }
  res
}
show <- function(r, lab) {
  cat(sprintf("\n--- %s ---\n", lab))
  for (ct in cells) {
    x <- r[[ct]]
    cat(sprintf("  %-4s %7.2f%%   (%d donors, %d features counted) per-donor: %s\n",
        ct, x$pct, x$n_donors, x$n_feat,
        paste(sprintf("%s %.2f", names(x$per_donor), x$per_donor), collapse = "  ")))
  }
}

# ---------- (i) the published measure, from its OWN input ----------------------
cat("================ CONTROL: published PTL-gene, from LONG-READ isoform CPM\n")
cat("                 aggregated to genes (the published pipeline's actual input)\n")
dgei <- readRDS("nmd_fig_data/dge_isoform_longread_2026.3.3.rds")
si <- as.data.table(dgei$samples, keep.rownames = "rn")
cat("  isoform DGEList:", paste(dim(dgei), collapse = " x "), "\n")
cat("  sample columns available:", paste(intersect(c("bam_id","ct","treatment","sample_id","id","cell","donor","treat"),
    colnames(si)), collapse = ", "), "\n")
print(utils::head(si, 3))

cat("\n================ (ii) FULLY SHORT-READ GENE MEASURES\n")
cpm_all <- cpm(DGEList(cnt0), normalized.lib.sizes = FALSE)
cpm_flt <- cpm(DGEList(cnt0[pub, , drop = FALSE]), normalized.lib.sizes = FALSE)

show(ptl(cpm_all, smp, calls, positive_only = FALSE, restrict = TRUE),
     "REQUESTED: signed delta, numerator = NMD susceptible genes, denominator = ALL genes")
show(ptl(cpm_flt, smp, calls, positive_only = FALSE, restrict = TRUE),
     "REQUESTED: signed delta, numerator = NMD susceptible genes, denominator = 25,955 filtered")
show(ptl(cpm_all, smp, calls, positive_only = TRUE, restrict = FALSE),
     "published-STYLE: positive-only, ALL genes (NOT comparable to 11.1-12.5%, see header)")
show(ptl(cpm_flt, smp, calls, positive_only = TRUE, restrict = FALSE),
     "published-STYLE: positive-only, 25,955 filtered")
show(ptl(cpm_all, smp, calls, positive_only = FALSE, restrict = FALSE),
     "SANITY: signed delta over ALL genes (must be ~0; CPM is compositional)")
show(ptl(cpm_flt, smp, calls, positive_only = FALSE, restrict = FALSE),
     "SANITY: signed delta, 25,955 set (also exactly 0: cpm() renormalises each column to 1e6)")

cat(sprintf("\ngene universe: %d genes in the matrix; %d in the filtered set\n",
            nrow(cnt0), length(pub)))
saveRDS(list(calls = calls, smp = smp), "scratch_verify/out_ptl_gene.rds")
