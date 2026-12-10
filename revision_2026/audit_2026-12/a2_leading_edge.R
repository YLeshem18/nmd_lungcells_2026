#!/usr/bin/env Rscript
# A2: leading-edge genes for the short-read gene-level GSEA.
# Reruns make_gsea_tables.R's short-read arm with identical parameters and KEEPS fgsea's
# leadingEdge column, which make_gsea_tables.R drops in its final select(). Writes the
# fitted object so a2_sweep.R and a2_threshold.R can read it without refitting.
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(fgsea); library(msigdbr)
})
local({a<-commandArgs(trailingOnly=FALSE);f<-sub("^--file=","",a[grep("^--file=",a)]);d<-if(length(f)) dirname(normalizePath(f)) else getwd();repeat{p<-file.path(d,"_lib","paths.R");if(file.exists(p)){source(p,local=globalenv());break};nd<-dirname(d);if(nd==d) stop("cannot locate _lib/paths.R");d<-nd}})
DATA <- nmd_fig_data()
CT_ORDER <- c("AT2","LAE","FB","MV"); CODE <- c(AT2="at2", LAE="dd", FB="fb", MV="mv")
MIN <- 15; MAX <- 500; SEED <- 42

H    <- msigdbr(species="Homo sapiens", collection="H")
BP   <- msigdbr(species="Homo sapiens", collection="C5", subcollection="GO:BP")
KEGG <- tryCatch(msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:KEGG_LEGACY"),
                 error=function(e) msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:KEGG"))
REAC <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:REACTOME")
mk <- function(df) split(df$gene_symbol, df$gs_name)
pw <- c(mk(H), mk(BP), mk(KEGG), mk(REAC))
pw <- pw[sapply(pw,length) >= MIN & sapply(pw,length) <= MAX]
cat(sprintf("%d pathways in size window\n", length(pw)))

res <- list()
for (ct in CT_ORDER) {
  f <- list.files(DATA, pattern=sprintf("nmd_mashr_dge_%s_.*csv$", CODE[[ct]]), full.names=TRUE)[1]
  d <- fread(file = f)
  d <- d[!is.na(hgnc_symbol) & hgnc_symbol != "" & !is.na(logFC) & !grepl("^ENSG", hgnc_symbol)]
  d <- d[order(-abs(logFC))][!duplicated(hgnc_symbol)]
  set.seed(SEED)
  r <- as.data.frame(fgsea(pathways=pw, stats=setNames(d$logFC, d$hgnc_symbol),
                           minSize=MIN, maxSize=MAX, scoreType="std"))
  r$ct <- ct
  res[[ct]] <- r
  cat(sprintf("  %-4s ranked genes %d | significant NES>0 %d\n",
              ct, nrow(d), sum(!is.na(r$padj) & r$padj < 0.05 & r$NES > 0)))
}
saveRDS(res, file.path(nmd_revision_out(), "a2_fgsea_sr.rds"))

sig <- function(r) r[!is.na(r$padj) & r$padj < 0.05 & r$NES > 0, ]
allsig <- rbindlist(lapply(res, function(r) as.data.table(sig(r))[, .(pathway, ct)]))
n_ct <- allsig[, .(n_ct = uniqueN(ct), cts = paste(sort(unique(ct)), collapse="/")), by=pathway]

TARGET <- c("GOBP_CELLULAR_RESPONSE_TO_TOPOLOGICALLY_INCORRECT_PROTEIN",
            "GOBP_CELLULAR_RESPONSE_TO_UNFOLDED_PROTEIN",
            "REACTOME_UNFOLDED_PROTEIN_RESPONSE_UPR",
            "HALLMARK_UNFOLDED_PROTEIN_RESPONSE")
cat("\n=== the candidate pathways, and in how many cell types each is significant ===\n")
print(n_ct[pathway %in% TARGET])

le <- function(p, cts=NULL) {
  g <- c()
  for (ct in CT_ORDER) {
    if (!is.null(cts) && !(ct %in% cts)) next
    r <- res[[ct]]; i <- which(r$pathway == p)
    if (!length(i)) next
    if (is.na(r$padj[i]) || r$padj[i] >= 0.05 || r$NES[i] <= 0) next
    g <- union(g, r$leadingEdge[[i]])
  }
  g
}

cat("\n=== leading-edge union over the three named pathways ===\n")
trio_go <- TARGET[1:3]; trio_hm <- TARGET[c(1,2,4)]
for (nm in c("GO x2 + Reactome UPR", "GO x2 + Hallmark UPR", "all four")) {
  set <- switch(nm, "GO x2 + Reactome UPR"=trio_go, "GO x2 + Hallmark UPR"=trio_hm, TARGET)
  u <- Reduce(union, lapply(set, le))
  cat(sprintf("  %-22s union %3d genes\n", nm, length(u)))
}
cat("\n=== per pathway, leading edge size (union over significant cell types) ===\n")
for (p in TARGET) cat(sprintf("  %-58s %3d\n", p, length(le(p))))

cat("\n=== per pathway x cell type leading-edge sizes ===\n")
for (p in TARGET) for (ct in CT_ORDER) {
  r <- res[[ct]]; i <- which(r$pathway == p); if (!length(i)) next
  cat(sprintf("  %-58s %-4s n=%3d padj=%.3g NES=%.2f%s\n", p, ct,
      length(r$leadingEdge[[i]]), r$padj[i], r$NES[i],
      ifelse(!is.na(r$padj[i]) && r$padj[i] < 0.05 && r$NES[i] > 0, "  SIG", "")))
}
mk_chk <- c(75, 95)
cat(sprintf("\ntargets to hit: %s\n", paste(mk_chk, collapse=" / ")))
