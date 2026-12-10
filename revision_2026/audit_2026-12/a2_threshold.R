suppressPackageStartupMessages(library(data.table))
local({a<-commandArgs(trailingOnly=FALSE);f<-sub("^--file=","",a[grep("^--file=",a)]);d<-if(length(f)) dirname(normalizePath(f)) else getwd();repeat{q<-file.path(d,"_lib","paths.R");if(file.exists(q)){source(q,local=globalenv());break};nd<-dirname(d);if(nd==d) stop("cannot locate _lib/paths.R");d<-nd}})
res <- readRDS(file.path(nmd_revision_out(), "a2_fgsea_sr.rds")); CTS <- c("AT2","LAE","FB","MV")
TRIO <- c("GOBP_CELLULAR_RESPONSE_TO_TOPOLOGICALLY_INCORRECT_PROTEIN",
          "GOBP_CELLULAR_RESPONSE_TO_UNFOLDED_PROTEIN",
          "REACTOME_UNFOLDED_PROTEIN_RESPONSE_UPR")
cat("padj per pathway x cell type (NES>0 throughout):\n")
for (p in TRIO) {
  v <- sapply(CTS, function(ct){ r<-res[[ct]]; i<-which(r$pathway==p); r$padj[i] })
  cat(sprintf("  %-58s %s\n", sub("^(GOBP|REACTOME)_","",p),
      paste(sprintf("%s=%.4f", CTS, v), collapse="  ")))
}
cat("\nnumber of cell types significant, by threshold:\n")
for (cut in c(0.05, 0.10)) {
  cat(sprintf("  padj < %.2f :\n", cut))
  for (p in TRIO) {
    sig <- CTS[sapply(CTS, function(ct){ r<-res[[ct]]; i<-which(r$pathway==p)
      !is.na(r$padj[i]) && r$padj[i] < cut && r$NES[i] > 0 })]
    cat(sprintf("    %-56s %d  (%s)\n", sub("^(GOBP|REACTOME)_","",p),
        length(sig), paste(sig, collapse="/")))
  }
}
