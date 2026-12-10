#!/usr/bin/env Rscript
# Numbers only for the R1-2a placement question. Writes nothing to fig_panels.
# Adds what make_SF_depth_R1-2a.R does not: the DMSO-ONLY depth ranking, because
# Fig 1B / para 94 is a DMSO-only analysis and the SF currently averages all 26.
suppressPackageStartupMessages({library(data.table); library(scales)})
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
B <- nmd_proj()
CT_LEVELS <- c("AT2","LAE","FB","MV")

cm   <- fread(file.path(B,"nmd_fig_data","nmd_lungcells_filtered.count_matrix.txt"), sep=",")
cols <- setdiff(names(cm), "id")
d <- data.table(sample=cols, reads=vapply(cols, function(k) sum(cm[[k]]), numeric(1)))
d[, arm   := sub("^Sample[0-9]+_([A-Za-z]+(_ALI)?)_.*$", "\\1", sample)]
d[, donor := sub("^.*_([0-9]{3}[A-Z])_.*$", "\\1", sample)]
d[, trt   := ifelse(grepl("Smg1i$", sample), "SMG1i", "DMSO")]
d <- d[arm %in% c("AT","DD","FB","MV")]
d[, ct := factor(c(AT="AT2", DD="LAE", FB="FB", MV="MV")[arm], CT_LEVELS)]
stopifnot(nrow(d)==26L, uniqueN(d$sample)==26L)

f <- function(x) sprintf("%.2f", x/1e6)
cat("=== ALL 26 SAMPLES (what the SF plots) ===\n")
a <- d[, .(n=.N, donors=uniqueN(donor), mean=mean(reads), sd=sd(reads),
           min=min(reads), max=max(reads), total=sum(reads)), by=ct][order(-mean)]
print(a[, .(ct, n, donors, mean=f(mean), sd=f(sd), min=f(min), max=f(max), total=f(total))])
cat("grand total:", comma(sum(d$reads)), " | manuscript 341,638,920 | diff",
    comma(341638920-sum(d$reads)), "\n")

cat("\n=== DMSO ONLY (13 samples - the population behind Fig 1B / para 94) ===\n")
b <- d[trt=="DMSO", .(n=.N, mean=mean(reads), sd=sd(reads), total=sum(reads)), by=ct][order(-mean)]
print(b[, .(ct, n, mean=f(mean), sd=f(sd), total=f(total))])

cat("\n=== SMG1i ONLY (13) ===\n")
s <- d[trt=="SMG1i", .(n=.N, mean=mean(reads), total=sum(reads)), by=ct][order(-mean)]
print(s[, .(ct, n, mean=f(mean), total=f(total))])

# ---- the two quantities the reviewer says depth might be driving ----
restricted <- c(LAE=8087, AT2=2267, MV=2015, FB=1131)          # para 94 / Fig 1B
cat("\n=== rank correlations: per-sample depth vs the Fig 1B counts ===\n")
for (nm in c("ALL","DMSO")) {
  m <- if (nm=="ALL") a else b
  v <- setNames(m$mean, as.character(m$ct))[names(restricted)]
  cat(sprintf("  %-5s depth order: %s | Spearman vs cell type-restricted = %.2f\n",
              nm, paste(as.character(m$ct), collapse=" > "),
              suppressWarnings(cor(v, restricted, method="spearman"))))
}
cat("\nTOTAL (not per-sample) depth, all 26, vs Fig 1B counts: Spearman =",
    sprintf("%.2f", suppressWarnings(cor(
      setNames(a$total, as.character(a$ct))[names(restricted)], restricted,
      method="spearman"))), "\n")
cat("TOTAL DMSO depth vs Fig 1B counts: Spearman =",
    sprintf("%.2f", suppressWarnings(cor(
      setNames(b$total, as.character(b$ct))[names(restricted)], restricted,
      method="spearman"))), "\n")
