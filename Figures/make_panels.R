#!/usr/bin/env Rscript
# =====================================================================
# make_panels.R — manuscript multipanel figure A-F (NMD long-read paper)
# Single patchwork composite, figures/lib conventions:
#   - theme_classic, NO panel border / frame
#   - two-font hierarchy, compact legends, all data shown
#   - panels are equal-sized cells (patchwork), tags A-F one size
#   A SR vs LR gene correlation | B isoform landscape sharing
#   C DIE volcano              | D productive logFC SR vs LR
#   E NMD-susceptible sharing  | F KEGG ER pathway (LAE)
#
# Usage: Rscript make_panels.R [DATA_DIR] [OUT_DIR] [REPO_DIR]
# =====================================================================

# 2026-11-16: dependency trim. tidyr (pivot_longer -> data.table melt),
# patchwork (-> cowplot) and magick (only needed by the removed panel F) are
# gone, so this runs on a stock R install. hexbin is still needed by panel A's
# geom_hex; without it panel A falls back to geom_bin2d and says so.
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tibble)
  library(ggplot2); library(scales); library(cowplot)
})
HAVE_HEXBIN <- requireNamespace("hexbin", quietly = TRUE)
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename
options(bitmapType = "cairo")

args     <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- if (length(args) >= 1) args[1] else "nmd_fig_data"
OUT_DIR  <- if (length(args) >= 2) args[2] else "fig_panels"
REPO_DIR <- if (length(args) >= 3) args[3] else "repo_clone_test/nmd_isopair_analysis"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
P <- function(f) file.path(DATA_DIR, f)

CT_LEVELS <- c("AT2", "LAE", "FB", "MV")
LFSR_THR  <- 0.05
code2disp <- c(at = "AT2", at2 = "AT2", dd = "LAE", lae = "LAE", fb = "FB", mv = "MV")

# ---- theme: clean, no frame, two fonts ----
# R2-9 ("All axis labels in all figures need to be made larger. Most of the text
# within the figures is illegible."): every size below raised. Panels render at
# 6x4 in and are then placed in a 12x12 in composite, so on-page text was
# ~0.5x these nominal sizes. Previous values: base 13, title 14, text 11,
# legend 10/11, strip 13.
THEME <- theme_classic(base_size = 15) +
  theme(axis.title   = element_text(size = 17),
        axis.text    = element_text(size = 14),
        axis.line    = element_line(linewidth = 0.45),
        legend.text  = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.key.size = unit(0.46, "cm"),
        strip.background = element_blank(),
        strip.text   = element_text(face = "bold", size = 15),
        plot.title    = element_blank(),
        plot.subtitle = element_blank(),
        plot.margin   = margin(4, 6, 4, 6))

run <- function(fn, nm) tryCatch(fn(), error = function(e){ cat("PANEL", nm, "FAILED:", conditionMessage(e), "\n"); NULL })

# =====================================================================
# A — SR vs LR gene correlation (hexbin); thin colorbar legend
# =====================================================================
panelA <- function(){
  suppressPackageStartupMessages(library(edgeR))
  CT_OK <- c("AT","DD","FB","MV")
  lr_key <- function(nm){ f <- strsplit(nm,"_")[[1]]
    di <- which(grepl("^[0-9]{3}[A-Z]$", f))[1]; if (is.na(di)) return(NA_character_)
    ct <- paste(f[2:(di-1)], collapse="_"); if (!(ct %in% CT_OK)) return(NA_character_)
    paste(ct, f[di], f[length(f)], sep="_") }
  agg <- function(mat, keys){ ok <- !is.na(keys); t(rowsum(t(mat[, ok, drop=FALSE]), keys[ok])) }

  g <- readRDS(P("dge_gene_unfiltered_2026.1.2.rds"))
  sct <- as.character(g$samples$ct); sct[sct=="AT2"] <- "AT"
  skey <- paste(sct, g$samples$sample_id, g$samples$treatment, sep="_"); skey[!(sct %in% CT_OK)] <- NA
  cm <- g$counts; rownames(cm) <- sub("\\..*","",rownames(cm))
  s_short <- agg(cm, skey)

  ci <- fread(P("nmd_lungcells_filtered.count_matrix.txt"), data.table=FALSE)
  di <- readRDS(P("dge_isoform_longread_2026.3.3.rds"))
  tx2gene <- unique(di$genes[!is.na(di$genes$txid), c("txid","gene_id")])
  rownames(ci) <- ci$id; ci$id <- NULL; cmat <- round(as.matrix(ci))
  ix <- match(rownames(cmat), tx2gene$txid); has <- !is.na(ix)
  lg <- rowsum(cmat[has,], group = sub("\\..*","",tx2gene$gene_id[ix[has]]))
  s_long <- agg(lg, vapply(colnames(lg), lr_key, character(1)))

  cg <- intersect(rownames(s_short), rownames(s_long)); cs <- intersect(colnames(s_short), colnames(s_long))
  s <- s_short[cg,cs]; l <- s_long[cg,cs]; kp <- rowSums(s)>0 | rowSums(l)>0; s<-s[kp,]; l<-l[kp,]
  cs1 <- cpm(calcNormFactors(DGEList(s),"TMM"), normalized.lib.sizes=TRUE, log=TRUE)
  cl1 <- cpm(calcNormFactors(DGEList(l),"TMM"), normalized.lib.sizes=TRUE, log=TRUE)
  rp <- mean(vapply(seq_len(ncol(cs1)), function(i) cor(cs1[,i],cl1[,i]), numeric(1)))
  rs <- mean(vapply(seq_len(ncol(cs1)), function(i) cor(cs1[,i],cl1[,i],method="spearman"), numeric(1)))
  pd <- data.frame(short=as.vector(cs1), long=as.vector(cl1))
  ggplot(pd, aes(short, long)) +
    (if (HAVE_HEXBIN) geom_hex(bins = 55) else geom_bin2d(bins = 55)) +
    scale_fill_gradientn(colors=c("white","lightblue","blue","darkblue","red"), trans="log10", name="Count") +
    annotate("text", x=min(pd$short), y=max(pd$long), hjust=0, vjust=1, size=4.4,
             label=sprintf("Spearman = %.3f\nPearson = %.3f", rs, rp)) +
    labs(x="Short-Read Gene log2(CPM)", y="Long-Read Gene log2(CPM)") +
    guides(fill = guide_colourbar(barwidth=unit(0.35,"cm"), barheight=unit(2.6,"cm"))) +
    THEME + theme(legend.position="right", panel.grid=element_blank())
}

# =====================================================================
# B — isoform landscape: shared vs cell-type-specific (split y-axis)
# =====================================================================
panelB <- function(){
  dge <- readRDS(P("dge_isoform_longread_filtered_2026.3.3.rds"))
  ct <- as.character(dge$samples$ct); ct[ct=="AT"]<-"AT2"; ct[ct=="DD"]<-"LAE"; dge$samples$ct <- ct
  keep <- ct %in% CT_LEVELS & as.character(dge$samples$treatment)=="DMSO"
  dge <- dge[, keep, keep.lib.sizes=FALSE]; samp <- dge$samples
  cts <- sort(unique(as.character(samp$ct)))
  ct_iso <- lapply(cts, function(c){ idx<-which(as.character(samp$ct)==c)
    rownames(dge$counts)[rowSums(dge$counts[,idx,drop=FALSE])>0] }); names(ct_iso) <- cts
  il <- rbindlist(lapply(names(ct_iso), function(c) data.table(iso=ct_iso[[c]], ct=c)))
  spec <- il[, .(n=uniqueN(ct)), by=iso][n==1, iso]
  ud <- data.table(ct=names(ct_iso), n_total=sapply(ct_iso,length),
                   n_specific=sapply(ct_iso,function(x) sum(x %in% spec)))
  ud[, n_shared := n_total - n_specific]
  us <- as.data.frame(melt(ud[, .(ct, n_shared, n_specific)], id.vars="ct",
                           variable.name="category", value.name="n")) %>%
    # TERMINOLOGY (2026-11-16): was "Cell-Type-Specific". The manuscript calls
    # this quantity "cell type-restricted" (detected in only one cell type under
    # DMSO) and reserves "cell type-specific" for the NMD CALLS in panel E. Two
    # different quantities were sharing one label, which is part of what R1
    # found confusing about 1B/1E.
    mutate(category=ifelse(category=="n_specific","Cell type-restricted","Shared (2+ cell types)"))
  # ORDER (2026-11-16): was arrange(desc(total)), giving LAE/MV/AT2/FB -- the only
  # panel in Figure 1 not in CT_LEVELS order. Now matches A, C, D and E.
  us$ct <- factor(us$ct, levels=CT_LEVELS)
  fv <- c("Cell type-restricted"="#F4A582","Shared (2+ cell types)"="#2166AC")
  shared_tot <- tapply(us$n[us$category=="Shared (2+ cell types)"],
                       us$ct[us$category=="Shared (2+ cell types)"], sum)
  brk <- floor(min(shared_tot, na.rm=TRUE))*0.985
  # R1-m6d: mark the total expressed isoforms per cell type -- these are the
  # Fig 1B numbers quoted in Results, and previously only the two stacked
  # segments were labelled, never their sum.
  tot_b <- data.frame(ct=factor(ud$ct, CT_LEVELS), n_total=ud$n_total)
  ymax_b <- max(tot_b$n_total)
  top <- ggplot(us, aes(ct,n,fill=category)) + geom_col(alpha=.85) +
    geom_text(aes(label=comma(n)), position=position_stack(vjust=.5), size=3.7) +
    geom_text(data=tot_b, aes(ct, n_total, label=comma(n_total)), inherit.aes=FALSE,
              vjust=-0.55, size=3.9, fontface="bold", colour="grey15") +
    scale_fill_manual(values=fv) + scale_y_continuous(labels=comma) +
    coord_cartesian(ylim=c(brk, ymax_b*1.035)) + labs(y=NULL,x=NULL,fill=NULL) +
    THEME + theme(legend.position="top", axis.text.x=element_blank(), axis.ticks.x=element_blank(),
                  axis.line.x=element_blank(), panel.grid=element_blank())
  bot <- ggplot(us, aes(ct,n,fill=category)) + geom_col(alpha=.85) +
    scale_fill_manual(values=fv) +
    # explicit breaks: the lower segment of the broken axis is only a quarter of
    # the panel height, so the default 0/20,000/40,000 ticks collided once R2-9
    # raised the tick-label size.
    scale_y_continuous(labels=comma, breaks=c(0, 40000)) +
    coord_cartesian(ylim=c(0, brk*0.45)) + labs(x="Cell Type", y=NULL, fill=NULL) +
    THEME + theme(legend.position="none", panel.grid=element_blank())
  stack <- cowplot::plot_grid(top, bot, ncol = 1, rel_heights = c(3, 1),
                              align = "v", axis = "lr")
  # R1-m4 "Please label the y axis in Fig 1B." The axis is broken across two
  # stacked plots, so neither can carry the title on its own without sitting
  # off-centre. One rotated title spans both.
  cowplot::ggdraw() +
    cowplot::draw_plot(stack, x = 0.072, y = 0, width = 0.928, height = 1) +
    # two lines: at 17 pt the single-line string is ~4.0 in long and a 4 in
    # panel clipped both ends of it.
    cowplot::draw_label("Number of expressed\nisoforms",
                        x = 0.040, y = 0.5, angle = 90, size = 17,
                        lineheight = 0.95)
}

# =====================================================================
# C — DIE volcano; compact one-row legend (no clipping)
# =====================================================================
load_die <- function(){
  files <- list.files(DATA_DIR, pattern="^nmd_mashr_die_.*\\.csv$", full.names=TRUE)
  rbindlist(lapply(files, function(f){ code<-sub("^nmd_mashr_die_(.+)_2026.*","\\1",basename(f))
    d<-fread(f); d$ct<-code2disp[[code]]; d }), fill=TRUE)
}
panelC <- function(){
  d <- load_die(); d$ct <- factor(d$ct, levels=CT_LEVELS)
  d[, status := fifelse(logFC>0 & adj.P.Val<LFSR_THR, "NMD susceptible",
                fifelse(logFC<0 & adj.P.Val<LFSR_THR, "Other Significant", "Not significant"))]
  d$status <- factor(d$status, levels=c("NMD susceptible","Other Significant","Not significant"))
  # R1-m6d "Please mark the relevant numbers in the figures whenever possible":
  # the per-cell-type NMD susceptible isoform counts are quoted in the text and
  # in Table 2, so print them on the volcano they come from.
  nlab <- d[status=="NMD susceptible", .(n=.N), by=ct]
  nlab[, lab := paste0("n = ", comma(n))]
  cat("  [C] NMD susceptible per cell type:",
      paste(nlab$ct, comma(nlab$n), collapse="; "), "\n")
  ggplot(d, aes(logFC, -log10(adj.P.Val+1e-300), color=status)) +
    geom_point(alpha=.5, size=.5) + facet_wrap(~ct, ncol=2) +
    # top-LEFT, on a white label: every volcano's points sit on the right, so a
    # top-right annotation landed on top of the LAE cloud.
    geom_label(data=nlab, aes(x=-Inf, y=Inf, label=lab), inherit.aes=FALSE,
               hjust=-0.10, vjust=1.25, size=3.8, fontface="bold",
               colour="#2B5D7D", fill="white", alpha=0.85,
               label.size=0, label.padding=unit(0.12,"lines")) +
    scale_color_manual(values=c("NMD susceptible"="steelblue","Other Significant"="coral","Not significant"="gray70")) +
    coord_cartesian(ylim=c(0,50)) +
    geom_hline(yintercept=-log10(LFSR_THR), linetype=2, color="black") +
    geom_vline(xintercept=0, linetype=2, color="black") +
    labs(x="Posterior Mean log2FC (SMG1i Vs DMSO)", y=expression(-log[10]("lfsr")), color=NULL) +
    guides(color=guide_legend(override.aes=list(size=4, alpha=1), nrow=1)) +
    THEME + theme(legend.position="top", legend.text=element_text(size=11),
                  legend.spacing.x=unit(0.2,"cm"))
}

# =====================================================================
# D & E — SR gene vs LR isoform
# =====================================================================
load_sr <- function(){
  files <- list.files(DATA_DIR, pattern="^nmd_mashr_dge_.*\\.csv$", full.names=TRUE)
  rbindlist(lapply(files, function(f){ code<-sub("^nmd_mashr_dge_(.+)_2026.*","\\1",basename(f))
    d<-fread(f); d$ct<-code2disp[[code]]; setnames(d,"ensembl_gene_id_version","gene_id",skip_absent=TRUE)
    d[,.(ct,gene_id,logFC,adj.P.Val)] }), fill=TRUE)
}
panelDE <- function(){
  sr<-load_sr(); die<-load_die()
  sr[, gc:=sub("\\..*","",gene_id)]; die[, gc:=sub("\\..*","",gene_id)]
  EPS<-1e-3
  lrg <- die[, .(logFC=sum(pmax(-log10(adj.P.Val),EPS)*logFC)/sum(pmax(-log10(adj.P.Val),EPS)),
                 lfsr=min(adj.P.Val,na.rm=TRUE)), by=.(ct,gc)]
  comb <- rbind(sr[,.(analysis="Short-Read Gene",ct,gc,logFC,lfsr=adj.P.Val)],
                lrg[,.(analysis="Long-Read Isoform",ct,gc,logFC,lfsr)])
  comb[,`:=`(analysis=factor(analysis,c("Short-Read Gene","Long-Read Isoform")),
             ct=factor(ct,CT_LEVELS), is_nmd=lfsr<LFSR_THR & logFC>0)]
  nmd<-comb[is_nmd==TRUE]; om<-median(nmd$logFC,na.rm=TRUE)
  pD <- ggplot(nmd, aes(ct,logFC,fill=analysis)) +
    geom_hline(yintercept=0,color="grey85") +
    geom_boxplot(alpha=.85, outlier.size=.4, outlier.alpha=.4, position=position_dodge(.75), width=.7) +
    scale_fill_manual(values=c("Short-Read Gene"="#7B8DC9","Long-Read Isoform"="#7BB07B")) +
    # wrapped: the single-line title was clipped at both ends once R2-9 raised
    # the axis-title size to 17 pt on a 4 in tall panel.
    labs(x="Cell Type", y="Posterior Mean logFC\n(SMG1i Vs DMSO)", fill=NULL) +
    coord_cartesian(ylim=c(0, quantile(nmd$logFC,.99,na.rm=TRUE))) +
    THEME + theme(legend.position="top", panel.grid=element_blank())

  srf <- sr[adj.P.Val<LFSR_THR & logFC>0, .(analysis="Short-Read Gene", ct, feature=gc)]
  lrf <- die[adj.P.Val<LFSR_THR & logFC>0, .(analysis="Long-Read Isoform", ct, feature=txid)]
  ft <- rbind(srf,lrf); ft[, analysis:=factor(analysis,c("Short-Read Gene","Long-Read Isoform"))]
  sh <- ft[, .(n_cts=uniqueN(ct)), by=.(analysis,feature)]
  shl <- merge(ft, sh, by=c("analysis","feature")); shl[, bin:=factor(as.character(n_cts), levels=as.character(1:4))]
  ss <- shl[, .(n=.N), by=.(analysis,ct,bin)]; ss[, ct:=factor(ct,CT_LEVELS)]
  # ===================================================================
  # E — folded in from make_panelE_v2.R on 2026-11-16. That fix lived in a
  # SEPARATE script, so running make_panels.R used to silently regress panel E
  # to the version R1 complained about. Both reviewer points are handled here:
  #
  # R1-m6d "the 19,803 core target isoforms number could be marked in the
  #         barplot shown in Fig 1E"
  #   -> dashed reference line at the core count, per facet, with an inline
  #      label. The "4 (all)" segment is the bottom of every stack, so one line
  #      sits exactly on its top edge in all four bars.
  #
  # R1-m6e "the numbers and percentages are confusing. Numbers seem to
  #         correspond to total isoforms, while percentages seem to correspond
  #         to the proportion that is unique."
  #   -> the per-bar label was comma(n_total) + "(" + pct-unique + "%)": the
  #      column TOTAL paired with the share of the BOTTOM category only. Two
  #      different quantities in one label. Both now refer to the SAME quantity,
  #      the cell type-specific (shared-in-1) group.
  # ===================================================================
  core_lr <- sh[analysis=="Long-Read Isoform" & n_cts==4, .N]
  core_sr <- sh[analysis=="Short-Read Gene"   & n_cts==4, .N]
  stopifnot(core_lr == 19803L)
  stopifnot(sh[analysis=="Long-Read Isoform" & n_cts==1, .N] == 9154L)
  stopifnot(sh[analysis=="Long-Read Isoform", .N] == 34387L)
  stopifnot(sh[analysis=="Short-Read Gene",   .N] == 3736L)
  # a single line can only mark the core if that segment is identical in every bar
  stopifnot(length(unique(ss[analysis=="Long-Read Isoform" & bin=="4", n])) == 1L)
  cat("  [E] regression guards passed: core LR =", core_lr, " core SR =", core_sr, "\n")

  ref <- data.table(
    analysis = factor(c("Short-Read Gene","Long-Read Isoform"),
                      c("Short-Read Gene","Long-Read Isoform")),
    yint = c(core_sr, core_lr),
    lab  = c(paste0(comma(core_sr), " core"), paste0(comma(core_lr), " core")))

  lab_dt <- ss[, .(n_total=sum(n), n_spec=sum(n[bin=="1"])), by=.(analysis,ct)]
  lab_dt[, pct := round(100*n_spec/n_total, 1)]
  lab_dt[, lab := paste0(comma(n_spec), "\n(", pct, "%)")]

  fp <- c("1"="#D6604D","2"="#92C5DE","3"="#4393C3","4"="#2166AC")
  pE <- ggplot(ss, aes(ct,n,fill=bin)) + geom_col(alpha=.9,width=.7) +
    geom_text(data=lab_dt, aes(ct, n_total, label=lab, fill=NULL),
              vjust=-.2, size=3.3, lineheight=.85) +
    geom_hline(data=ref, aes(yintercept=yint),
               linetype="dashed", linewidth=.45, colour="grey25") +
    geom_label(data=ref, aes(x=0.40, y=yint, label=lab), inherit.aes=FALSE,
               hjust=0, vjust=-0.30, size=3.4, fontface="bold", colour="grey15",
               fill="white", alpha=0.85, label.size=0,
               label.padding=unit(0.10,"lines")) +
    facet_wrap(~analysis, ncol=2, scales="free_y") +
    scale_fill_manual(values=fp, name="Shared in # CTs", labels=c("1"="1 (unique)","2"="2","3"="3","4"="4 (all)")) +
    scale_y_continuous(labels=comma, expand=expansion(mult=c(0,.20))) +
    labs(x="Cell Type", y="Number Of Features") +
    guides(fill=guide_legend(nrow=1)) +
    THEME + theme(legend.position="top", panel.grid=element_blank())
  list(D=pD, E=pE)
}

# ---- build all panels, save each at the multipanel system's uniform cell ----
# (figures/multipanel convention: CELL_W x CELL_H = 6.0 x 4.0 in, NO tight bbox,
#  so the composite GridSpec(3,2) has identical cells with zero distortion.)
CELL_W <- 6.0; CELL_H <- 4.0
if (!HAVE_HEXBIN)
  cat("NOTE: hexbin not installed -- panel A uses geom_bin2d (squares) instead\n",
      "      of geom_hex (hexagons). Install hexbin to restore the published look.\n")

pA<-run(panelA,"A"); pB<-run(panelB,"B"); pC<-run(panelC,"C")
de<-run(panelDE,"D/E"); pD<-de$D; pE<-de$E
blank <- function() ggplot()+theme_void()

# 2026-11-16: panel F (KEGG ER pathway) REMOVED from Figure 1 -- it moves to the
# supplement. Figure 1 is now A-E. A-D keep the 6x4 cell; E is rendered at FULL
# WIDTH (12x4) because it is a two-facet plot that now occupies row 3 alone.
# writeF() and the magick dependency went with it; hsa04141.*.png are untouched
# on disk for the supplementary figure.
panels <- list(A=pA, B=pB, C=pC, D=pD)
files  <- c(A="panelA_correlation.png", B="panelB_landscape.png",
            C="panelC_volcano.png",    D="panelD_logfc_box.png")
for (k in names(panels)) {
  p <- panels[[k]]; if (is.null(p)) p <- blank()
  ggsave(file.path(OUT_DIR, files[k]), p, width = CELL_W, height = CELL_H, dpi = 300, bg = "white")
  cat("  wrote", files[k], "\n")
}
if (is.null(pE)) pE <- blank()
ggsave(file.path(OUT_DIR, "panelE_sharing.png"), pE,
       width = CELL_W * 2, height = CELL_H, dpi = 300, bg = "white")
cat("  wrote panelE_sharing.png (full width", CELL_W*2, "x", CELL_H, "in)\n")
cat("Figure 1 is now A-E; panel F (KEGG) removed to the supplement.\n")
cat("Compose with figure_composite.py\n")
