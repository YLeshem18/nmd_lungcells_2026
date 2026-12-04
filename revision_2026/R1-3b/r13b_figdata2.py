# -*- coding: utf-8 -*-
"""Addendum after the audit returned BLOCK on SF45.

Three defects to fix:
  1. "99.6% of gained isoforms are NMD susceptible vs 20.2%" is near-tautological:
     the gained set IS the zero-DMSO-read stratum and the NMD call is the
     SMG1i-vs-DMSO contrast. Replace with (a) the DMSO-read-depth gradient, which
     makes the tautology visible, and (b) the directional asymmetry, which is not
     definitional: how many isoforms appear only when SMG1i samples are added
     versus only when DMSO samples are added.
  2. Peak CPM (max over all 26 samples) is the most generous abundance statistic.
     Add mean CPM within the cell type where the isoform is detected.
  3. Nothing here changes SQANTI composition (panel C), which stands.

Reuses r13b_isoforms.csv for the SQANTI category and NMD flag so the 386 MB
classification file is not re-parsed.
"""
import csv, os
from collections import defaultdict

B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = _revision_out()
CT = ["AT2", "LAE", "FB", "MV"]
ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}

import sys as _sys, os as _os
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "_lib"))
from paths import proj as _proj, revision_out as _revision_out
prev = {}
with open(os.path.join(OUT, "r13b_isoforms.csv"), newline="", encoding="utf8") as fh:
    for r in csv.DictReader(fh):
        prev[r["txid"]] = (int(r["nmd_susceptible"]), r["sqanti_category"],
                           float(r["peak_cpm"]))
print(f"previous table: {len(prev):,} isoforms")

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
        if f[0] in prev:
            cnt[f[0]] = v
assert len(keep) == 26, len(keep)
libm = [l / 1e6 for l in lib]
D_IDX = [i for i, (a, t) in enumerate(km) if t == "DMSO"]
S_IDX = [i for i, (a, t) in enumerate(km) if t == "SMG1i"]
CT_IDX = {ct: {s: [i for i, (a, t) in enumerate(km)
                   if a == ARM[ct] and (s == "ALL" or t == s)]
               for s in ("DMSO", "SMG1i", "ALL")} for ct in CT}

# detection per cell type under DMSO-only / SMG1i-only / combined
det = {(ct, s): set() for ct in CT for s in ("DMSO", "SMG1i", "ALL")}
for tx, v in cnt.items():
    for ct in CT:
        for s in ("DMSO", "SMG1i", "ALL"):
            if sum(v[i] for i in CT_IDX[ct][s]) >= 1:
                det[(ct, s)].add(tx)
anyd = {s: set().union(*[det[(ct, s)] for ct in CT])
        for s in ("DMSO", "SMG1i", "ALL")}

gained_smg1i = anyd["ALL"] - anyd["DMSO"]      # need SMG1i samples to see at all
gained_dmso = anyd["ALL"] - anyd["SMG1i"]      # need DMSO samples to see at all
print("\n=== THE ASYMMETRY (replaces the tautological 99.6%) ===")
print(f"   detected only once SMG1i samples are added : {len(gained_smg1i):,}")
print(f"   detected only once DMSO  samples are added : {len(gained_dmso):,}")
print(f"   ratio: {len(gained_smg1i) / max(1, len(gained_dmso)):,.0f} to 1")

# mean CPM within the cell type where detected (max over detected cell types)
def mean_cpm_ct(tx, ct):
    ii = CT_IDX[ct]["ALL"]
    return sum(cnt[tx][i] / libm[i] for i in ii) / len(ii)

rows = []
for tx in sorted(anyd["ALL"]):
    nmdf, sq, peak = prev[tx]
    dreads = sum(cnt[tx][i] for i in D_IDX)
    sreads = sum(cnt[tx][i] for i in S_IDX)
    cts = [ct for ct in CT if tx in det[(ct, "ALL")]]
    mcpm = max(mean_cpm_ct(tx, ct) for ct in cts) if cts else 0.0
    rows.append([tx, "SMG1i-gained" if tx in gained_smg1i else "DMSO-detected",
                 nmdf, round(peak, 5), round(mcpm, 5), int(dreads), int(sreads), sq])

f = os.path.join(OUT, "r13b_isoforms2.csv")
with open(f, "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["txid", "group", "nmd_susceptible", "peak_cpm", "mean_cpm_ct",
                "dmso_reads", "smg1i_reads", "sqanti_category"])
    w.writerows(rows)
print(f"\nwrote {f}")

print("\n=== abundance of the gained set, two statistics ===")
for grp in ("SMG1i-gained", "DMSO-detected"):
    v1 = sorted(r[3] for r in rows if r[1] == grp)
    v2 = sorted(r[4] for r in rows if r[1] == grp)
    q = lambda a, p: a[min(len(a) - 1, int(p * len(a)))]
    print(f"   {grp:14s} n={len(v1):>7,}")
    print(f"      peak CPM (max of 26 samples)   median {q(v1,.5):7.3f}  "
          f">=1 CPM {sum(1 for x in v1 if x>=1):>6,} ({100*sum(1 for x in v1 if x>=1)/len(v1):4.1f}%)")
    print(f"      mean CPM within its cell type  median {q(v2,.5):7.3f}  "
          f">=1 CPM {sum(1 for x in v2 if x>=1):>6,} ({100*sum(1 for x in v2 if x>=1)/len(v2):4.1f}%)")

# the gradient that makes the tautology visible
print("\n=== NMD susceptible rate by total DMSO reads (the tautology, shown) ===")
BINS = [(0, 0, "0"), (1, 1, "1"), (2, 2, "2"), (3, 5, "3-5"), (6, 10, "6-10"),
        (11, 20, "11-20"), (21, 50, "21-50"), (51, 200, "51-200"),
        (201, 10 ** 12, ">200")]
grad = []
for lo, hi, lab in BINS:
    sel = [r for r in rows if lo <= r[5] <= hi]
    if sel:
        k = sum(r[2] for r in sel)
        grad.append([lab, len(sel), k, round(100 * k / len(sel), 2)])
        print(f"   {lab:>7s}  n={len(sel):>7,}  NMD susceptible {100*k/len(sel):5.1f}%")
with open(os.path.join(OUT, "r13b_gradient.csv"), "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["dmso_reads_bin", "n", "n_nmd", "pct_nmd"]); w.writerows(grad)
print("wrote r13b_gradient.csv")
