#!/usr/bin/env Rscript
# SF6 data export — pairwise effect-size sharing at gene and isoform resolution,
# under the donor-number control (revision 2026).
#
# Reads the fits produced by analysis/donor_control/donor_control_sharing.R and writes one
# tidy table. Run that script at BOTH levels first:
#   Rscript analysis/donor_control/donor_control_sharing.R --level gene
#   Rscript analysis/donor_control/donor_control_sharing.R --level isoform
#
# Emits both arms so the figure can show either and the shift stays auditable:
#   arm = "baseline"  all four LAE donors, i.e. the published SF6 values
#   arm = "loo_mean"  mean across the four leave-one-LAE-donor-out refits
#
# Output: data_pairwise_sharing_donor_control.csv
source(file.path(if (nzchar(Sys.getenv("NMD_PROJ"))) Sys.getenv("NMD_PROJ") else ".",
                 "revision_2026", "_lib", "paths.R"))
suppressPackageStartupMessages(library(data.table))

HERE  <- file.path(nmd_proj(), "Figures", "SF06_EffectSizeSharing")
CELLS <- c("LAE", "AT2", "FB", "MV")

tidy_one <- function(M, level, arm) {
  rownames(M) <- gsub("^Smg1i_in_", "", rownames(M))
  colnames(M) <- gsub("^Smg1i_in_", "", colnames(M))
  stopifnot(setequal(rownames(M), CELLS), setequal(colnames(M), CELLS))
  M <- M[CELLS, CELLS]
  as.data.table(expand.grid(CT1 = CELLS, CT2 = CELLS,
                            stringsAsFactors = FALSE))[
    , `:=`(sharing = as.vector(M), level = level, arm = arm)]
}

out <- rbindlist(lapply(c(gene = "gene", isoform = "isoform"), function(lv) {
  f <- file.path(nmd_revision_out(), sprintf("donor_control_%s.rds", lv))
  if (!file.exists(f))
    stop("missing ", f, "\n  Run revision_2026/donor_control/donor_control_", lv,
         ".R first.", call. = FALSE)
  res  <- readRDS(f)
  loo  <- res[setdiff(names(res), "baseline")]
  stopifnot(length(loo) == 4L)                 # four LAE donors, four refits
  # Average each CELL of the matrix across the four refits, then tidy. Averaging the
  # matrices (not the summary ranges) keeps every pair independently recoverable.
  mean_M <- Reduce(`+`, lapply(loo, function(r) r$pairwise[CELLS, CELLS])) / length(loo)
  rbind(tidy_one(res[["baseline"]]$pairwise, lv, "baseline"),
        tidy_one(mean_M, lv, "loo_mean"))
}), use.names = TRUE)

fwrite(out, file.path(HERE, "data_pairwise_sharing_donor_control.csv"))
cat("wrote", file.path(HERE, "data_pairwise_sharing_donor_control.csv"),
    sprintf("(%d rows)\n", nrow(out)))

# Print the ranges the manuscript quotes, so a wrong vintage is visible here rather than
# after a panel number is already wrong.
for (lv in c("gene", "isoform")) for (ar in c("baseline", "loo_mean")) {
  d <- out[level == lv & arm == ar & CT1 != CT2]
  lae <- d[CT1 == "LAE" | CT2 == "LAE", range(100 * sharing)]
  tri <- d[CT1 != "LAE" & CT2 != "LAE", range(100 * sharing)]
  cat(sprintf("  %-7s %-8s  LAE comparisons %.0f-%.0f%%   AT2/FB/MV trio %.0f-%.0f%%\n",
              lv, ar, lae[1], lae[2], tri[1], tri[2]))
}
