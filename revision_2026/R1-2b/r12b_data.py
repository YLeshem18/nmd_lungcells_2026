# -*- coding: utf-8 -*-
"""R1-2b data prep.

Panel 1 (SMG1i, isoform level): within each cell type, CPM of NMD-susceptible
isoforms called ONLY in that cell type vs called in that cell type AND >=1 other.

Panel 2 (DMSO, gene level): gene CPM for three mutually exclusive groups --
genes whose NMD-susceptible isoforms are only cell-type-specific, both, only shared.

import os
Gene rule: ST6 gene_id split on '::', version stripped. Composite isoforms (435 of
162,800) are EXCLUDED from gene expression sums so no CPM is double counted; they
are retained for group membership. Noted in the output.
"""
import csv
import importlib.util
from collections import defaultdict

SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib", "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(xr)

import sys as _sys, os as _os
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "_lib"))
from paths import proj as _proj, revision_out as _revision_out
B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
ST6 = B + r"\supplemental_tables\Supplemental_Table_S6.xlsx"
CM = B + r"\nmd_fig_data\nmd_lungcells_filtered.count_matrix.txt"
OUT = _revision_out()

ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}

tx2gid, called_in = {}, defaultdict(set)
for sh, _ in xr.sheets(ST6):
    rows = list(xr.rows(ST6, sh))
    ix = {h: k for k, h in enumerate(rows[0])}
    ti, gi, pi, li = ix["txid"], ix["gene_id"], ix["adj.P.Val"], ix["logFC"]
    for r in rows[1:]:
        if len(r) <= max(ti, gi, pi, li):
            continue
        tx = str(r[ti])
        tx2gid[tx] = str(r[gi])
        try:
            if float(r[pi]) < 0.05 and float(r[li]) > 0:
                called_in[tx].add(sh)
        except (TypeError, ValueError):
            pass
print(f"isoforms {len(tx2gid):,}   NMD-susceptible {len(called_in):,}")

# ---- CPM per sample ----
with open(CM, encoding="utf8") as fh:
    hdr = fh.readline().rstrip("\n").split(",")
    cols = hdr[1:]
    meta = []
    for c in cols:
        p = c.split("_")
        arm = p[1] + ("_ALI" if len(p) > 4 and p[2] == "ALI" else "")
        meta.append((arm, "SMG1i" if c.endswith("Smg1i") else "DMSO"))
    keep = [i for i, (a, t) in enumerate(meta) if a in ("AT", "DD", "FB", "MV")]
    km = [meta[i] for i in keep]
    cnt, lib = {}, [0.0] * len(keep)
    for line in fh:
        f = line.rstrip("\n").split(",")
        v = [float(f[i + 1]) for i in keep]
        if f[0] in tx2gid:
            cnt[f[0]] = v
        for i, x in enumerate(v):
            lib[i] += x
print(f"library sizes from all 645,272 rows; tested isoforms kept {len(cnt):,}")


def cpm(tx, arm, trt):
    idx = [i for i, (a, t) in enumerate(km) if a == arm and t == trt]
    v = cnt[tx]
    return sum(1e6 * v[i] / lib[i] for i in idx) / len(idx)


# ---- panel 1 ----
with open(OUT + r"\r12b_panel1.csv", "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh); w.writerow(["ct", "group", "txid", "cpm_smg1i"])
    n = defaultdict(int)
    for ct, arm in ARM.items():
        for tx, s in called_in.items():
            if ct not in s:
                continue
            g = "Cell type-specific" if len(s) == 1 else "Shared"
            w.writerow([ct, g, tx, f"{cpm(tx, arm, 'SMG1i'):.6f}"])
            n[(ct, g)] += 1
print("\npanel 1 n:", dict(n))

# ---- panel 2 ----
sv = lambda x: x.split(".")[0]
g_spec, g_shar, g_all = defaultdict(int), defaultdict(int), set()
for tx, gid in tx2gid.items():
    gs = [sv(p) for p in gid.split("::")]
    g_all.update(gs)
    if tx in called_in:
        for g in gs:
            if len(called_in[tx]) == 1:
                g_spec[g] += 1
            else:
                g_shar[g] += 1


def grp(g):
    if g_spec[g] and g_shar[g]:
        return "Both"
    if g_spec[g]:
        return "Only cell type-specific"
    if g_shar[g]:
        return "Only shared"
    return None


# gene DMSO CPM, composites excluded from the sum
gexp = defaultdict(float)
n_comp = 0
for tx, gid in tx2gid.items():
    if "::" in gid:
        n_comp += 1
        continue
    gexp[sv(gid)] += sum(cpm(tx, a, "DMSO") for a in ARM.values()) / 4.0
print(f"composite isoforms excluded from gene sums: {n_comp:,}")

with open(OUT + r"\r12b_panel2.csv", "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh); w.writerow(["gene", "group", "cpm_dmso"])
    n2 = defaultdict(int)
    for g in g_all:
        k = grp(g)
        if k is None:
            continue
        w.writerow([g, k, f"{gexp.get(g, 0.0):.6f}"])
        n2[k] += 1
print("panel 2 n:", dict(n2))
print("wrote r12b_panel1.csv and r12b_panel2.csv")
