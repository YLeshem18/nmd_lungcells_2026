#!/usr/bin/env Rscript
# Full GSEA pathway tables (manuscript format: Cell type | Pathway | Database | NES | p.adj | Size).
# Mirrors die_mashr_enrichment_part2: fgsea over Hallmark + GO:BP + KEGG + Reactome (size 15-500, seed 42).
#  - SR table: per-CT short-read gene mashr logFC ranking.
#  - LR table: per-CT long-read, ranked by each gene's most NMD-susceptible isoform
#    (largest positive logFC among NMD-responsive isoforms only).
# FULL tables: every pathway with NES>0 & padj<0.05 (not just top 10).
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr); library(fgsea); library(msigdbr); library(edgeR)
})
select<-dplyr::select; filter<-dplyr::filter
options(bitmapType="cairo")
DATA<-file.path(if (nzchar(Sys.getenv("NMD_PROJ"))) Sys.getenv("NMD_PROJ") else ".", "nmd_fig_data")
OUT<-file.path(if (nzchar(Sys.getenv("NMD_PROJ"))) Sys.getenv("NMD_PROJ") else ".", "supplement_tables_final")
P<-function(f) file.path(DATA,f)
CT_ORDER<-c("AT2","LAE","FB","MV"); CODE<-c(AT2="at2",LAE="dd",FB="fb",MV="mv")
MIN<-15; MAX<-500; SEED<-42

# ---- gene sets with database labels ----
cat("Loading MSigDB gene sets...\n")
grab<-function(...){ a<-list(...); tryCatch(msigdbr(...), error=function(e) NULL) }
H  <-msigdbr(species="Homo sapiens", collection="H")
BP <-msigdbr(species="Homo sapiens", collection="C5", subcollection="GO:BP")
KEGG<-tryCatch(msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:KEGG_LEGACY"),
               error=function(e) msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:KEGG"))
REAC<-msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:REACTOME")
mk<-function(df) split(df$gene_symbol, df$gs_name)
pw<-c(mk(H), mk(BP), mk(KEGG), mk(REAC))
db_of<-c(setNames(rep("Hallmark",length(unique(H$gs_name))), unique(H$gs_name)),
         setNames(rep("GO:BP",  length(unique(BP$gs_name))), unique(BP$gs_name)),
         setNames(rep("KEGG",   length(unique(KEGG$gs_name))), unique(KEGG$gs_name)),
         setNames(rep("Reactome",length(unique(REAC$gs_name))), unique(REAC$gs_name)))
pw<-pw[sapply(pw,length)>=MIN & sapply(pw,length)<=MAX]
cat(sprintf("  %d pathways in size window [%d,%d]\n", length(pw), MIN, MAX))
FIX<-c(TRNA="tRNA", RRNA="rRNA", MRNA="mRNA", SNORNA="snoRNA", SNRNA="snRNA", NCRNA="ncRNA",
       IRE1ALPHA="IRE1α")
ACR<-c("RNA","DNA","UPR","ER","ERAD","NMD","EJC","ATF4","ATF6","PERK","IRE1","EIF2AK1","EIF2AK3",
       "HRI","XBP1","HSF1","NFKB","TNF","MAPK","GTP","ATP","NADH","ROS","UV","ECM","TGF","WNT",
       "JAK","STAT","II","III","IV","V")
pretty1<-function(nm){
  x<-tolower(gsub("_"," ", sub("^(HALLMARK|GOBP|GOMF|GOCC|KEGG|KEGG_LEGACY|REACTOME)_","",nm)))
  x<-sub("^(.)", "\\U\\1", x, perl=TRUE)                       # sentence case
  toks<-strsplit(x," ")[[1]]
  toks<-vapply(toks, function(t){ u<-toupper(t)
    if(u %in% names(FIX)) FIX[[u]] else if(u %in% ACR) u else t }, character(1))
  x<-paste(toks, collapse=" ")
  sub("Vitamin d", "Vitamin D", x)
}
pretty<-function(v) vapply(v, pretty1, character(1), USE.NAMES=FALSE)

suppressPackageStartupMessages(library(writexl))
# full=TRUE -> all tested pathways (significance-flagged); full=FALSE -> significant NES>0 only
run_gsea<-function(ranked, ct, full=FALSE, scoreType="std"){
  set.seed(SEED)
  r<-as.data.frame(fgsea(pathways=pw, stats=ranked, minSize=MIN, maxSize=MAX, scoreType=scoreType))
  r<-r %>% mutate(`Cell type`=ct, Pathway=pretty(pathway), Database=db_of[pathway],
                  NES=round(NES,2), pval=signif(pval,3), p.adj=signif(padj,3), Size=size,
                  significant=!is.na(padj)&padj<0.05&NES>0)
  if(!full) r<-r %>% filter(NES>0, padj<0.05)
  r %>% arrange(p.adj) %>% select(`Cell type`,Pathway,Database,NES,pval,p.adj,Size,significant)
}
write_tabs<-function(df, path){
  df<-df %>% mutate(`Cell type`=factor(`Cell type`,levels=CT_ORDER))
  sheets<-lapply(CT_ORDER, function(ct) df %>% filter(`Cell type`==ct) %>% select(-`Cell type`))
  names(sheets)<-CT_ORDER
  writexl::write_xlsx(sheets, path)
}

# ============ SR (short-read gene): significant NES>0 (manuscript), tab per CT ============
cat("SR GSEA...\n")
sr_tab<-bind_rows(lapply(CT_ORDER, function(ct){
  d<-fread(list.files(DATA, pattern=sprintf("nmd_mashr_dge_%s_.*csv$",CODE[[ct]]), full.names=TRUE)[1])
  d<-d[!is.na(d$hgnc_symbol)&d$hgnc_symbol!=""&!is.na(d$logFC)&!grepl("^ENSG",d$hgnc_symbol),]
  d<-d[order(-abs(d$logFC)),]; d<-d[!duplicated(d$hgnc_symbol),]
  run_gsea(setNames(d$logFC, d$hgnc_symbol), ct, full=FALSE)
})) %>% select(-significant)
fwrite(sr_tab, file.path(OUT,"ST_gsea_shortread_gene.csv"))
write_tabs(sr_tab, file.path(OUT,"ST_gsea_shortread_gene.xlsx"))
cat(sprintf("  SR: %d significant pathway rows\n", nrow(sr_tab))); print(sr_tab %>% count(`Cell type`,name="n"))

# ============ LR (long-read): APPROACH 2 (most NMD-susceptible isoform per gene), FULL results, tab per CT ============
# NMD-focused: restrict to NMD-susceptible isoforms (lfsr<0.05 & pm>0, i.e. nmd_responsive),
# then represent each gene by its strongest NMD isoform (largest positive logFC).
cat("LR GSEA (approach 2 = most NMD-susceptible isoform; full results)...\n")
lr_tab<-bind_rows(lapply(CT_ORDER, function(ct){
  d<-fread(list.files(DATA, pattern=sprintf("nmd_mashr_die_%s_.*csv$",CODE[[ct]]), full.names=TRUE)[1])
  d<-d[!is.na(d$hgnc_symbol)&d$hgnc_symbol!=""&!is.na(d$logFC)&!grepl("^ENSG",d$hgnc_symbol),]
  d<-d[d$nmd_responsive %in% c(TRUE,"TRUE"),]                      # NMD-susceptible isoforms only
  d<-d[order(-d$logFC),]; d<-d[!duplicated(d$hgnc_symbol),]        # gene = its strongest NMD isoform
  # ranking is all-positive (NMD-responsive only) -> scoreType="pos" (enrichment toward top)
  run_gsea(setNames(d$logFC, d$hgnc_symbol), ct, full=TRUE, scoreType="pos")
}))
fwrite(lr_tab, file.path(OUT,"ST_gsea_longread_isoform.csv"))
write_tabs(lr_tab, file.path(OUT,"ST_gsea_longread_isoform.xlsx"))
cat(sprintf("  LR: %d total pathway rows (%d significant NES>0)\n", nrow(lr_tab), sum(lr_tab$significant)))
print(lr_tab %>% group_by(`Cell type`) %>% summarise(n_total=n(), n_sig=sum(significant)))
cat("Done. Tables (+ per-CT xlsx tabs) in supplement_tables_final/.\n")
