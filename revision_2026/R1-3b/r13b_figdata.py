# -*- coding: utf-8 -*-
"""Emit every CSV the two R1-3b supplementary figures need.

SF-N1  landscape under DMSO / SMG1i / COMBINED
       A detected per cell type      -> r13b_counts.csv
       B cell type-restricted        -> r13b_counts.csv
       C Jaccard heatmaps            -> r13b_jaccard.csv
       D Spearman heatmaps           -> r13b_spearman.csv

SF-N2  what adding SMG1i actually adds
       A NMD susceptible fraction    -> r13b_isoforms.csv
       B abundance distribution      -> r13b_isoforms.csv
       C SQANTI category composition -> r13b_isoforms.csv

Sample sets: DMSO 13, SMG1i 13 (same donors, equal-n control), COMBINED 26.
The paper's 26 are AT 6, DD submerged 8 (4 donors), FB 6, MV 6; DD_ALI and DO
are excluded -- the "_ALI" suffix MUST be preserved when parsing arms.
"""
import csv, os, math, importlib.util
from collections import defaultdict

SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib", "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)

import sys as _sys, os as _os
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "_lib"))
from paths import proj as _proj, revision_out as _revision_out
B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = _revision_out()
CT = ["AT2", "LAE", "FB", "MV"]
ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}
SETS = {"DMSO": ("DMSO",), "SMG1i": ("SMG1i",), "COMBINED": ("DMSO", "SMG1i")}

# ---- catalogue + NMD calls ----
ST6 = B + r"\supplemental_tables\Supplemental_Table_S6.xlsx"
cat, nmd_any = set(), set()
for sh, _ in xr.sheets(ST6):
    rows = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rows[0])}
    for r in rows[1:]:
        if len(r) <= max(ix.values()):
            continue
        tx = str(r[ix["txid"]]); cat.add(tx)
        try:
            if float(r[ix["adj.P.Val"]]) < 0.05 and float(r[ix["logFC"]]) > 0:
                nmd_any.add(tx)
        except (TypeError, ValueError):
            pass
print(f"catalogue {len(cat):,} | NMD susceptible in >=1 cell type {len(nmd_any):,}")

# ---- counts ----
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
        if f[0] in cat:
            cnt[f[0]] = v
assert len(keep) == 26, len(keep)
libm = [l / 1e6 for l in lib]
IDX = {(ct, s): [i for i, (a, t) in enumerate(km) if a == ARM[ct] and t in trts]
       for ct in CT for s, trts in SETS.items()}

# ---- detection + restriction ----
det = {(ct, s): set() for ct in CT for s in SETS}
for tx, v in cnt.items():
    for ct in CT:
        for s in SETS:
            if sum(v[i] for i in IDX[(ct, s)]) >= 1:
                det[(ct, s)].add(tx)
restricted = {}
for s in SETS:
    n_ct = defaultdict(int)
    for ct in CT:
        for tx in det[(ct, s)]:
            n_ct[tx] += 1
    for ct in CT:
        restricted[(ct, s)] = {tx for tx in det[(ct, s)] if n_ct[tx] == 1}

with open(os.path.join(OUT, "r13b_counts.csv"), "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["ct", "sample_set", "n_samples", "n_detected", "n_restricted",
                "pct_restricted"])
    for ct in CT:
        for s in ("DMSO", "SMG1i", "COMBINED"):
            d, r = len(det[(ct, s)]), len(restricted[(ct, s)])
            w.writerow([ct, s, len(IDX[(ct, s)]), d, r, round(100 * r / d, 4)])
print("wrote r13b_counts.csv")

# ---- Jaccard ----
with open(os.path.join(OUT, "r13b_jaccard.csv"), "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh); w.writerow(["sample_set", "ct_a", "ct_b", "jaccard"])
    for s in ("DMSO", "SMG1i", "COMBINED"):
        for a in CT:
            for b in CT:
                i = len(det[(a, s)] & det[(b, s)]); u = len(det[(a, s)] | det[(b, s)])
                w.writerow([s, a, b, round(i / u, 5)])
print("wrote r13b_jaccard.csv")

# ---- Spearman of mean log2-CPM ----
order = sorted(cnt)
def meanlog(ct, s):
    ii = IDX[(ct, s)]
    return [sum(math.log2(cnt[t][i] / libm[i] + 1) for i in ii) / len(ii) for t in order]
def rank(a):
    o = sorted(range(len(a)), key=lambda i: a[i]); r = [0.0] * len(a); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and a[o[j + 1]] == a[o[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            r[o[k]] = avg
        i = j + 1
    return r
def spearman(rx, ry):
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    return sxy / math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
with open(os.path.join(OUT, "r13b_spearman.csv"), "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh); w.writerow(["sample_set", "ct_a", "ct_b", "rho"])
    for s in ("DMSO", "SMG1i", "COMBINED"):
        R = {ct: rank(meanlog(ct, s)) for ct in CT}
        for a in CT:
            for b in CT:
                w.writerow([s, a, b, round(spearman(R[a], R[b]), 5)])
        print(f"   spearman {s} done")
print("wrote r13b_spearman.csv")

# ---- SQANTI structural category ----
sq = {}
cf = B + r"\nmd_fig_data\nmd_lungcells_classification.txt"
with open(cf, encoding="utf8", errors="replace") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ii, ic = hdr.index("isoform"), hdr.index("structural_category")
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) > ic and f[ii] in cat:
            sq[f[ii]] = f[ic]
print(f"SQANTI categories recovered for {len(sq):,} of {len(cat):,} catalogue isoforms")

# ---- per-isoform table for SF-N2 ----
anyd = {s: set().union(*[det[(ct, s)] for ct in CT]) for s in SETS}
gained = anyd["COMBINED"] - anyd["DMSO"]
print(f"gained (detected only once SMG1i added): {len(gained):,}")

with open(os.path.join(OUT, "r13b_isoforms.csv"), "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["txid", "group", "nmd_susceptible", "peak_cpm", "sqanti_category"])
    for tx in sorted(anyd["COMBINED"]):
        v = cnt[tx]
        pk = max(v[i] / libm[i] for i in range(len(v)))
        w.writerow([tx, "SMG1i-gained" if tx in gained else "DMSO-detected",
                    int(tx in nmd_any), round(pk, 5), sq.get(tx, "NA")])
print("wrote r13b_isoforms.csv")

# ---- console summary for the captions ----
print("\nSF-N2 panel A  NMD susceptible fraction")
for grp, S in (("SMG1i-gained", gained), ("DMSO-detected", anyd["DMSO"])):
    print(f"   {grp:14s} {len(S & nmd_any):>7,} / {len(S):>8,} = "
          f"{100*len(S & nmd_any)/len(S):5.1f}%")
print("\nSF-N2 panel C  SQANTI composition")
for grp, S in (("SMG1i-gained", gained), ("DMSO-detected", anyd["DMSO"])):
    tot = len(S); c = defaultdict(int)
    for tx in S:
        c[sq.get(tx, "NA")] += 1
    top = sorted(c.items(), key=lambda kv: -kv[1])[:7]
    print(f"   {grp}  (n={tot:,})")
    for k, n in top:
        print(f"      {k:28s} {n:>7,}  {100*n/tot:5.1f}%")
