# -*- coding: utf-8 -*-
"""Recompute the gene-level numbers against the CURRENT manuscript's mapping.

The manuscript moved from 7,105 to 7,139 unique NMD susceptible genes and from
2,326 (62%) to 2,337 (63%) short-read genes with an NMD susceptible isoform.
My earlier numbers matched the OLD values, so the isoform-to-gene mapping changed.

Prime suspect, flagged in the audit: my prep used sv = x.split(".")[0], which on a
composite gene_id like "ENSGA.17::ENSGB.3" keeps only "ENSGA" and silently drops
the second gene. Splitting "::" and crediting BOTH genes should recover the extra
genes. Test that directly before recomputing anything downstream.
"""
import os, importlib.util
from collections import defaultdict

B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib")
CT = ["AT2", "LAE", "FB", "MV"]
SR = {"AT2": "at2", "LAE": "dd", "FB": "fb", "MV": "mv"}

spec = importlib.util.spec_from_file_location("xlsx_read", os.path.join(SP, "xlsx_read.py"))
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)

def strip_ver(g):   return g.split(".")[0]
def genes_first(g): return [strip_ver(g)]                       # OLD behaviour
def genes_split(g): return [strip_ver(p) for p in g.split("::")]  # split composites

ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")
nmd = {c: set() for c in CT}
nmd_old = {c: set() for c in CT}
ncomp = 0
for sh, _ in xr.sheets(ST6):
    if sh not in nmd:
        continue
    rows = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rows[0])}
    for r in rows[1:]:
        if len(r) <= max(ix.values()):
            continue
        gid = str(r[ix["gene_id"]])
        if "::" in gid and sh == "AT2":
            ncomp += 1
        try:
            lf = float(r[ix["logFC"]]); lfsr = float(r[ix["adj.P.Val"]])
        except (TypeError, ValueError):
            continue
        if lfsr < 0.05 and lf > 0:
            nmd[sh].update(genes_split(gid))
            nmd_old[sh].update(genes_first(gid))

u_new = set().union(*nmd.values()); u_old = set().union(*nmd_old.values())
print(f"composite (::) rows in the AT2 sheet: {ncomp:,}")
print(f"unique NMD susceptible genes, composites SPLIT : {len(u_new):,}   (manuscript: 7,139)")
print(f"unique NMD susceptible genes, OLD first-gene-only: {len(u_old):,}   (old manuscript: 7,105)")

# short-read NMD susceptible genes
import csv, glob
sr = set()
for ct in CT:
    f = glob.glob(os.path.join(B, "nmd_fig_data", f"nmd_mashr_dge_{SR[ct]}_2026.3.10.csv"))[0]
    with open(f, newline="", encoding="utf8") as fh:
        for r in csv.DictReader(fh):
            try:
                if float(r["adj.P.Val"]) < 0.05 and float(r["logFC"]) > 0:
                    sr.add(strip_ver(r["ensembl_gene_id_version"]))
            except (TypeError, ValueError, KeyError):
                pass
print(f"\nshort-read NMD susceptible genes: {len(sr):,}   (manuscript: 3,736)")
for lab, u in (("SPLIT", u_new), ("old first-gene-only", u_old)):
    k = len(sr & u)
    print(f"  with an NMD susceptible isoform, {lab:20s}: {k:,} = {100*k/len(sr):.1f}%"
          f"   (manuscript: 2,337 = 63%)")

# write the corrected per-cell-type gene table for the junction recount
with open(os.path.join(SP, "gene_iso_v2.tsv"), "w", encoding="utf8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["gene_id", "ct", "n_iso_nmd"])
    for ct in CT:
        per = defaultdict(int)
        for g in nmd[ct]:
            per[g] += 1
        for g in sorted(nmd[ct]):
            w.writerow([g, ct, 1])
print(f"\nwrote {os.path.join(SP, 'gene_iso_v2.tsv')}")
