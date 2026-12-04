# -*- coding: utf-8 -*-
"""R1-2b groundwork: how do cell-type-specific NMD isoforms distribute over genes?

specific = NMD-susceptible isoform called in exactly 1 cell type
shared   = called in >= 2 cell types
Gene rule: ST6 gene_id, split on '::', strip version (settled 2026-11-06).
"""
import importlib.util
from collections import defaultdict

import os
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib", "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(xr)

ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")

tx2genes, called_in = {}, defaultdict(set)
for sh, _ in xr.sheets(ST6):
    rows = list(xr.rows(ST6, sh))
    ix = {h: k for k, h in enumerate(rows[0])}
    ti, gi, pi, li = ix["txid"], ix["gene_id"], ix["adj.P.Val"], ix["logFC"]
    for r in rows[1:]:
        if len(r) <= max(ti, gi, pi, li):
            continue
        tx = str(r[ti])
        tx2genes[tx] = tuple(p.split(".")[0] for p in str(r[gi]).split("::"))
        try:
            if float(r[pi]) < 0.05 and float(r[li]) > 0:
                called_in[tx].add(sh)
        except (TypeError, ValueError):
            pass

specific = {t for t, s in called_in.items() if len(s) == 1}
shared = {t for t, s in called_in.items() if len(s) >= 2}
core = {t for t, s in called_in.items() if len(s) == 4}
print(f"isoforms tested                 : {len(tx2genes):,}")
print(f"NMD-susceptible (any cell type) : {len(called_in):,}")
print(f"  cell-type specific (1 CT)     : {len(specific):,}")
print(f"  shared (>=2 CT)               : {len(shared):,}")
print(f"  core (all 4 CT)               : {len(core):,}")

g_spec, g_shar, g_any = defaultdict(int), defaultdict(int), set()
for t in called_in:
    for g in tx2genes[t]:
        g_any.add(g)
        if t in specific:
            g_spec[g] += 1
        else:
            g_shar[g] += 1

only_spec = {g for g in g_any if g_spec[g] and not g_shar[g]}
both = {g for g in g_any if g_spec[g] and g_shar[g]}
only_shar = {g for g in g_any if g_shar[g] and not g_spec[g]}
allg = {g for t in tx2genes for g in tx2genes[t]}

print(f"\ngenes in the universe           : {len(allg):,}")
print(f"genes with >=1 NMD isoform      : {len(g_any):,}")
print(f"  ONLY cell-type-specific       : {len(only_spec):,}  "
      f"({100*len(only_spec)/len(g_any):.1f}% of NMD genes)")
print(f"  BOTH specific and shared      : {len(both):,}  "
      f"({100*len(both)/len(g_any):.1f}%)")
print(f"  ONLY shared                   : {len(only_shar):,}  "
      f"({100*len(only_shar)/len(g_any):.1f}%)")
print(f"  check {len(only_spec)+len(both)+len(only_shar):,} == {len(g_any):,}")
print(f"genes with NO NMD isoform       : {len(allg - g_any):,}")

# how many specific isoforms does an only-specific gene carry?
from statistics import median
n_iso = [g_spec[g] for g in only_spec]
if n_iso:
    print(f"\nonly-specific genes: median {median(n_iso):g} specific isoform(s), "
          f"max {max(n_iso)}, {sum(1 for x in n_iso if x == 1):,} carry exactly one")

# per cell type: of that CT's specific isoforms, how many sit in only-specific genes?
print("\nper cell type, specific isoforms and the genes holding them:")
for sh in ("AT2", "LAE", "FB", "MV"):
    s = {t for t in specific if next(iter(called_in[t])) == sh}
    gs = {g for t in s for g in tx2genes[t]}
    print(f"  {sh:4s} {len(s):6,} specific isoforms in {len(gs):6,} genes; "
          f"{len(gs & only_spec):6,} of those genes are only-specific")
