# -*- coding: utf-8 -*-
"""Verify R1-5b: how many ATF4 / SRSF2 isoforms are called NMD susceptible, and
what share of the SMG1i-induced increase in gene abundance they carry."""
import importlib.util
from collections import defaultdict

import os, sys
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)

import os as _os
B = _os.environ.get("NMD_PROJ",
    _os.path.join(_os.path.expanduser("~"), "Desktop", "claude NMD"))
CT = ["AT2", "LAE", "FB", "MV"]
ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}
GENES = {"ENSG00000128272": "ATF4", "ENSG00000161547": "SRSF2"}
sv = lambda x: x.split(".")[0]

iso = defaultdict(dict)      # ct -> txid -> called
tx2g = {}
ST6 = B + r"\supplemental_tables\Supplemental_Table_S6.xlsx"
for sh, _ in xr.sheets(ST6):
    rows = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rows[0])}
    for r in rows[1:]:
        if len(r) <= max(ix.values()):
            continue
        tx = str(r[ix["txid"]]); g = sv(str(r[ix["gene_id"]]))
        if g not in GENES:
            continue
        tx2g[tx] = GENES[g]
        try:
            iso[sh][tx] = (float(r[ix["adj.P.Val"]]) < 0.05 and float(r[ix["logFC"]]) > 0)
        except (TypeError, ValueError):
            iso[sh][tx] = False

cmf = B + r"\nmd_fig_data\nmd_lungcells_filtered.count_matrix.txt"
with open(cmf, encoding="utf8") as fh:
    cols = fh.readline().rstrip("\n").split(",")[1:]
    meta = []
    for c in cols:
        p = c.split("_")
        meta.append((p[1] + ("_ALI" if len(p) > 4 and p[2] == "ALI" else ""),
                     "SMG1i" if c.endswith("Smg1i") else "DMSO"))
    keep = [i for i, (a, t) in enumerate(meta) if a in ("AT", "DD", "FB", "MV")]
    km = [meta[i] for i in keep]
    cnt, lib = {}, [0.0] * len(keep)
    for line in fh:
        f = line.rstrip("\n").split(",")
        v = [float(f[i + 1]) for i in keep]
        for i, x in enumerate(v):
            lib[i] += x
        if f[0] in tx2g:
            cnt[f[0]] = v
IDX = {(a, t): [i for i, (x, y) in enumerate(km) if x == a and y == t]
       for a in ("AT", "DD", "FB", "MV") for t in ("DMSO", "SMG1i")}
mc = lambda tx, a, t: sum(1e6 * cnt[tx][i] / lib[i] for i in IDX[(a, t)]) / len(IDX[(a, t)])

for gname in ("ATF4", "SRSF2"):
    txs = sorted(t for t, g in tx2g.items() if g == gname and t in cnt)
    print(f"\n=== {gname} : {len(txs)} isoforms in the catalogue ===")
    allcalled = {t for ct in CT for t in txs if iso[ct].get(t)}
    print(f"    called NMD susceptible in >=1 cell type: {len(allcalled)}")
    for ct in CT:
        called = [t for t in txs if iso[ct].get(t)]
        arm = ARM[ct]
        d_all = sum(max(mc(t, arm, "SMG1i") - mc(t, arm, "DMSO"), 0) for t in txs)
        d_cal = sum(max(mc(t, arm, "SMG1i") - mc(t, arm, "DMSO"), 0) for t in called)
        share = 100 * d_cal / d_all if d_all > 0 else float("nan")
        print(f"    {ct:4s} called {len(called):2d}/{len(txs):2d}   "
              f"share of the positive SMG1i increase: {share:5.1f}%")
