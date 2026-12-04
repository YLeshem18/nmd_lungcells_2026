# -*- coding: utf-8 -*-
"""R1-3b: re-characterise the isoform catalogue using DMSO + SMG1i.

Reviewer 1 (R1-3b): "Characterize the isoforms using the combined DMSO and SMG1i
samples and investigate whether the NMD landscape changes substantially."

The paper's catalogue characterisation (Supp Methods, manuscript_v15.txt line 52):
  - start from the SQANTI3-filtered, filterByExpr-passed set, n = 162,800
  - an isoform is EXPRESSED in a cell type if summed count >= 1 across that cell
    type's DMSO samples
  - CELL TYPE-RESTRICTED = detected in only one of the four cell types
  - pairwise overlap by Jaccard on binary detection vectors
  - pairwise similarity by Spearman/Pearson of mean log2-CPM

This script recomputes every one of those under three sample sets:
  DMSO      (13 samples: AT2 3, LAE 4, FB 3, MV 3)   <- what the paper used
  SMG1i     (13 samples, the SAME donors)            <- equal-n control
  COMBINED  (all 26)                                  <- what the reviewer asked for

The SMG1i column matters: COMBINED has twice the samples of DMSO, so any rise in
"expressed" counts is partly just more libraries. DMSO vs SMG1i is the matched
comparison that isolates treatment from sample number.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "_lib"))
from paths import proj as _proj, revision_out as _revision_out
import csv, os, math, importlib.util
from collections import defaultdict

SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib", "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)

B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = _revision_out()
CT = ["AT2", "LAE", "FB", "MV"]
ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}

# ---- the 162,800 catalogue + per-cell-type NMD calls, from ST6 ----
ST6 = B + r"\supplemental_tables\Supplemental_Table_S6.xlsx"
cat, nmd = set(), defaultdict(set)
for sh, _ in xr.sheets(ST6):
    rows = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rows[0])}
    for r in rows[1:]:
        if len(r) <= max(ix.values()):
            continue
        tx = str(r[ix["txid"]]); cat.add(tx)
        try:
            if float(r[ix["adj.P.Val"]]) < 0.05 and float(r[ix["logFC"]]) > 0:
                nmd[sh].add(tx)
        except (TypeError, ValueError):
            pass
print(f"catalogue (ST6): {len(cat):,} isoforms")
print("NMD susceptible calls per cell type:", {c: len(nmd[c]) for c in CT})

# ---- counts ----
cmf = B + r"\nmd_fig_data\nmd_lungcells_filtered.count_matrix.txt"
with open(cmf, encoding="utf8") as fh:
    cols = fh.readline().rstrip("\n").split(",")[1:]
    # NOTE: the matrix holds 38 samples across 5 arms (AT, DD submerged, DD_ALI,
    # DO, FB, MV). The paper's 26 are AT 6, DD submerged 8 (4 donors), FB 6, MV 6.
    # DD_ALI (3 donors, air-liquid interface) and DO are NOT in the paper, so the
    # "_ALI" suffix must be preserved or ALI samples leak into LAE.
    meta = []
    for c in cols:
        p = c.split("_")
        arm = p[1] + ("_ALI" if len(p) > 4 and p[2] == "ALI" else "")
        meta.append((arm, "SMG1i" if c.endswith("Smg1i") else "DMSO"))
    keep = [i for i, (a, t) in enumerate(meta) if a in ("AT", "DD", "FB", "MV")]
    km = [meta[i] for i in keep]
    cnt = {}
    lib = [0.0] * len(keep)
    for line in fh:
        f = line.rstrip("\n").split(",")
        v = [float(f[i + 1]) for i in keep]
        for i, x in enumerate(v):
            lib[i] += x
        if f[0] in cat:
            cnt[f[0]] = v
assert len(keep) == 26, len(keep)
print(f"\nsamples used: {len(keep)} | catalogue rows found in count matrix: {len(cnt):,}")

SETS = {"DMSO": ("DMSO",), "SMG1i": ("SMG1i",), "COMBINED": ("DMSO", "SMG1i")}
IDX = {(ct, s): [i for i, (a, t) in enumerate(km) if a == ARM[ct] and t in trts]
       for ct in CT for s, trts in SETS.items()}
print("\nsamples per cell type x set:")
for ct in CT:
    print("   ", ct, {s: len(IDX[(ct, s)]) for s in SETS})

# ---- detection: summed count >= 1 across that cell type's samples ----
det = {(ct, s): set() for ct in CT for s in SETS}
for tx, v in cnt.items():
    for ct in CT:
        for s in SETS:
            if sum(v[i] for i in IDX[(ct, s)]) >= 1:
                det[(ct, s)].add(tx)

# ---- cell type-restricted: detected in exactly one of the four ----
restricted = {}
for s in SETS:
    n_ct = defaultdict(int)
    for ct in CT:
        for tx in det[(ct, s)]:
            n_ct[tx] += 1
    for ct in CT:
        restricted[(ct, s)] = {tx for tx in det[(ct, s)] if n_ct[tx] == 1}

print("\n" + "=" * 78)
print("TABLE 1  isoforms detected per cell type (summed count >= 1)")
print("=" * 78)
print(f"{'cell type':10s} {'n samp':>7} {'DMSO':>9} {'SMG1i':>9} {'COMBINED':>9} "
      f"{'comb-DMSO':>10} {'% change':>9}")
for ct in CT:
    d, s1, c0 = (len(det[(ct, x)]) for x in ("DMSO", "SMG1i", "COMBINED"))
    print(f"{ct:10s} {len(IDX[(ct,'DMSO')]):>3}/{len(IDX[(ct,'COMBINED')]):<3} "
          f"{d:>9,} {s1:>9,} {c0:>9,} {c0-d:>+10,} {100*(c0-d)/d:>8.1f}%")

print("\n" + "=" * 78)
print("TABLE 2  CELL TYPE-RESTRICTED isoforms (detected in only one cell type)")
print("=" * 78)
print(f"{'cell type':10s} {'DMSO':>9} {'% of ct':>8} {'SMG1i':>9} {'% of ct':>8} "
      f"{'COMBINED':>9} {'% of ct':>8}")
for ct in CT:
    row = [ct]
    for s in ("DMSO", "SMG1i", "COMBINED"):
        r, d = len(restricted[(ct, s)]), len(det[(ct, s)])
        row += [f"{r:,}", f"{100*r/d:.1f}%"]
    print(f"{row[0]:10s} {row[1]:>9} {row[2]:>8} {row[3]:>9} {row[4]:>8} "
          f"{row[5]:>9} {row[6]:>8}")
tot = {s: sum(len(restricted[(ct, s)]) for ct in CT) for s in SETS}
print(f"{'TOTAL':10s} {tot['DMSO']:>9,} {'':>8} {tot['SMG1i']:>9,} {'':>8} "
      f"{tot['COMBINED']:>9,}")
print("\nshare of all cell type-restricted isoforms that are LAE:")
for s in ("DMSO", "SMG1i", "COMBINED"):
    print(f"   {s:9s} {100*len(restricted[('LAE',s)])/tot[s]:.1f}%")

# ---- union catalogue: detected anywhere ----
anyd = {s: set().union(*[det[(ct, s)] for ct in CT]) for s in SETS}
print("\n" + "=" * 78)
print("TABLE 3  catalogue coverage: isoforms detected in at least one cell type")
print("=" * 78)
for s in ("DMSO", "SMG1i", "COMBINED"):
    print(f"   {s:9s} {len(anyd[s]):>8,}  ({100*len(anyd[s])/len(cat):.1f}% of the "
          f"{len(cat):,} catalogue)")
gained = anyd["COMBINED"] - anyd["DMSO"]
print(f"\n   isoforms detected ONLY with SMG1i samples added: {len(gained):,}")

# ---- what are the gained isoforms? ----
print("\n" + "=" * 78)
print("TABLE 4  the isoforms gained by adding SMG1i -- are they the reviewer's")
print("         'highly used, highly degraded NMD transcripts'?")
print("=" * 78)
allnmd = set().union(*[nmd[c] for c in CT])
print(f"   gained isoforms that are an NMD susceptible call in >=1 cell type: "
      f"{len(gained & allnmd):,} / {len(gained):,} = "
      f"{100*len(gained & allnmd)/max(1,len(gained)):.1f}%")
print(f"   same rate among isoforms already detected under DMSO: "
      f"{100*len(anyd['DMSO'] & allnmd)/len(anyd['DMSO']):.1f}%")

libm = [l / 1e6 for l in lib]
def maxcpm(tx):
    v = cnt[tx]
    return max(v[i] / libm[i] for i in range(len(v)))
if gained:
    g = sorted(maxcpm(t) for t in gained)
    ref = sorted(maxcpm(t) for t in anyd["DMSO"])
    q = lambda a, p: a[min(len(a) - 1, int(p * len(a)))]
    print(f"\n   peak CPM of GAINED isoforms      median {q(g,.5):.3f}  "
          f"q75 {q(g,.75):.3f}  q95 {q(g,.95):.3f}  max {g[-1]:.1f}")
    print(f"   peak CPM of DMSO-detected ones   median {q(ref,.5):.3f}  "
          f"q75 {q(ref,.75):.3f}  q95 {q(ref,.95):.3f}  max {ref[-1]:.1f}")
    for thr in (1, 5, 10):
        print(f"   gained isoforms reaching >= {thr:2d} CPM in some sample: "
              f"{sum(1 for x in g if x >= thr):,} "
              f"({100*sum(1 for x in g if x >= thr)/len(g):.2f}%)")

# ---- Jaccard ----
print("\n" + "=" * 78)
print("TABLE 5  pairwise Jaccard of binary detection vectors")
print("=" * 78)
for s in ("DMSO", "COMBINED"):
    print(f"\n   {s}")
    print("        " + "".join(f"{c:>8}" for c in CT))
    for a in CT:
        row = f"   {a:5s}"
        for b in CT:
            i = len(det[(a, s)] & det[(b, s)]); u = len(det[(a, s)] | det[(b, s)])
            row += f"{i/u:>8.3f}"
        print(row)

# ---- Spearman of mean log2-CPM ----
print("\n" + "=" * 78)
print("TABLE 6  Spearman correlation of mean log2-CPM across isoforms")
print("         (log2(CPM + 1) per sample, then averaged within cell type;")
print("          Spearman is rank-based so the prior count does not move it much)")
print("=" * 78)
order = sorted(cnt)
def meanlog(ct, s):
    ii = IDX[(ct, s)]
    return [sum(math.log2(cnt[t][i] / libm[i] + 1) for i in ii) / len(ii) for t in order]
def spearman(x, y):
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
    rx, ry = rank(x), rank(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    return sxy / math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
for s in ("DMSO", "COMBINED"):
    V = {ct: meanlog(ct, s) for ct in CT}
    print(f"\n   {s}")
    print("        " + "".join(f"{c:>8}" for c in CT))
    for a in CT:
        print(f"   {a:5s}" + "".join(f"{spearman(V[a], V[b]):>8.3f}" for b in CT))

# ---- write tidy CSV for the figure ----
f = os.path.join(OUT, "r13b_catalogue.csv")
with open(f, "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["ct", "sample_set", "n_samples", "n_detected", "n_restricted",
                "pct_restricted"])
    for ct in CT:
        for s in ("DMSO", "SMG1i", "COMBINED"):
            d, r = len(det[(ct, s)]), len(restricted[(ct, s)])
            w.writerow([ct, s, len(IDX[(ct, s)]), d, r, round(100 * r / d, 3)])
print(f"\nwrote {f}")
