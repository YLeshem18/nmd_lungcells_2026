# -*- coding: utf-8 -*-
"""Rebuild the per-gene table with composite (::) gene ids SPLIT, so it matches
the current manuscript (7,139 NMD susceptible genes; 2,337 of the 3,736).
The v1 table kept only the first gene of each composite and matched the OLD
manuscript values (7,105 / 2,326)."""
import csv, os, importlib.util
from collections import defaultdict

B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib")
CT = ["AT2", "LAE", "FB", "MV"]
spec = importlib.util.spec_from_file_location("xlsx_read", os.path.join(SP, "xlsx_read.py"))
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)

def genes_of(g):
    return [p.split(".")[0] for p in str(g).split("::")]

ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")
tested = {c: defaultdict(int) for c in CT}
nmd    = {c: defaultdict(int) for c in CT}
for sh, _ in xr.sheets(ST6):
    if sh not in tested:
        continue
    rows = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rows[0])}
    for r in rows[1:]:
        if len(r) <= max(ix.values()):
            continue
        for g in genes_of(r[ix["gene_id"]]):
            tested[sh][g] += 1
        try:
            lf = float(r[ix["logFC"]]); lfsr = float(r[ix["adj.P.Val"]])
        except (TypeError, ValueError):
            continue
        if lfsr < 0.05 and lf > 0:
            for g in genes_of(r[ix["gene_id"]]):
                nmd[sh][g] += 1

out = os.path.join(SP, "gene_iso_v2.tsv")
with open(out, "w", encoding="utf8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["gene_id", "ct", "n_iso_tested", "n_iso_nmd"])
    for c in CT:
        for g in sorted(tested[c]):
            w.writerow([g, c, tested[c][g], nmd[c].get(g, 0)])
        print(f"{c}: {len(tested[c]):,} tested genes, "
              f"{sum(1 for g in tested[c] if nmd[c].get(g,0)>0):,} with an NMD susceptible isoform")
u = set()
for c in CT:
    u |= {g for g in tested[c] if nmd[c].get(g, 0) > 0}
print(f"\nunion across cell types: {len(u):,}   (manuscript: 7,139)")
print(f"wrote {out}")
