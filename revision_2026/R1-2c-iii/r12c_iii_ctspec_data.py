# -*- coding: utf-8 -*-
"""R1-2c-iii, the two UNANSWERED sub-questions.

  (1) "if a gene has MANY NMD susceptible isoforms, is the gene more likely to be
      NMD susceptible itself?"   -> dose-response, raw and stratified by expression
  (2) "Does this hold for cell-type specific NMD susceptibility?"

This script only BUILDS the per-gene x per-cell-type table; the tests live in
r12c_iii_ctspec_stats.R so the arithmetic is separable from the data handling.

Filters (identical to r12c_iii_v2.py, so numbers are comparable to the answered parts):
  - gene_id containing "::"            -> isoform dropped
  - <=2 raw reads in that cell type    -> isoform dropped (DMSO + SMG1i summed)
  - isoform call  = lfsr < 0.05 and logFC > 0      (ST6 adj.P.Val IS the mashr lfsr)
  - gene call     = lfsr < 0.05 and logFC > 0      (short-read gene-level mashr)

Per-gene-per-cell-type columns written:
  ct, gene, n_iso, n_called, has_called, gene_called, gene_logfc,
  gene_cpm_dmso, A_g (attribution, only where the gene rises and has a call),
  pred_logfc (baseline-share-weighted prediction, only where a call exists),
  testable_all4 (gene is testable at BOTH levels in all four cell types)
"""
import csv, glob, os, math, importlib.util
from collections import defaultdict

import sys as _sys, os as _os
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "_lib"))
from paths import proj as _proj, revision_out as _revision_out
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib", "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)

B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = _revision_out()
ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}
SRC = {"AT2": "at2", "LAE": "dd", "FB": "fb", "MV": "mv"}
CT = ["AT2", "LAE", "FB", "MV"]
sv = lambda x: x.split(".")[0]

# ---------------- isoform level ----------------
iso, tx2gid = defaultdict(dict), {}
ST6 = B + r"\supplemental_tables\Supplemental_Table_S6.xlsx"
for sh, _ in xr.sheets(ST6):
    rows = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rows[0])}
    for r in rows[1:]:
        if len(r) <= max(ix.values()):
            continue
        tx = str(r[ix["txid"]]); tx2gid[tx] = str(r[ix["gene_id"]])
        try:
            lf = float(r[ix["logFC"]]); p = float(r[ix["adj.P.Val"]])
        except (TypeError, ValueError):
            continue
        iso[sh][tx] = (lf, p < 0.05 and lf > 0)
print("isoforms in ST6:", len(tx2gid), "| sheets:", list(iso))

# ---------------- short-read gene level ----------------
srg = defaultdict(dict)
for ct, code in SRC.items():
    f = glob.glob(os.path.join(B, "nmd_fig_data", f"nmd_mashr_dge_{code}_2026*.csv"))[0]
    with open(f, newline="", encoding="utf8") as fh:
        for r in csv.DictReader(fh):
            k = [c for c in r if "gene" in c.lower()][0]
            try:
                srg[ct][sv(r[k])] = (float(r["logFC"]), float(r["adj.P.Val"]))
            except (TypeError, ValueError, KeyError):
                pass
print("short-read genes tested per CT:", {c: len(v) for c, v in srg.items()})

# ---------------- counts / CPM ----------------
cmf = B + r"\nmd_fig_data\nmd_lungcells_filtered.count_matrix.txt"
with open(cmf, encoding="utf8") as fh:
    cols = fh.readline().rstrip("\n").split(",")[1:]
    meta = [(c.split("_")[1] + ("_ALI" if len(c.split("_")) > 4 and c.split("_")[2] == "ALI" else ""),
             "SMG1i" if c.endswith("Smg1i") else "DMSO") for c in cols]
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
assert len(keep) == 26, len(keep)
IDX = {(a, t): [i for i, (x, y) in enumerate(km) if x == a and y == t]
       for a in ("AT", "DD", "FB", "MV") for t in ("DMSO", "SMG1i")}
ALLIDX = {a: [i for i, (x, y) in enumerate(km) if x == a] for a in ("AT", "DD", "FB", "MV")}

mean_cpm = lambda tx, a, t: sum(1e6 * cnt[tx][i] / lib[i] for i in IDX[(a, t)]) / len(IDX[(a, t)])
raw_tot = lambda tx, a: sum(cnt[tx][i] for i in ALLIDX[a])

# ---------------- per cell type, measurable isoforms per gene ----------------
gi = {}                       # ct -> gene -> [txids]
for ct, arm in ARM.items():
    d = defaultdict(list)
    for tx in iso[ct]:
        if "::" in tx2gid[tx] or raw_tot(tx, arm) <= 2:
            continue
        d[sv(tx2gid[tx])].append(tx)
    gi[ct] = d
    print(f"{ct}: {len(d):,} genes with >=1 measurable non-composite isoform")

# testable at BOTH levels, in ALL FOUR cell types
both = {ct: set(gi[ct]) & set(srg[ct]) for ct in CT}
all4 = set.intersection(*[both[ct] for ct in CT])
print("\ngenes testable at both levels, per cell type:", {c: len(both[c]) for c in CT})
print("genes testable at both levels in ALL FOUR cell types:", f"{len(all4):,}")

# ---------------- write per gene x cell type ----------------
rows = []
for ct in CT:
    arm = ARM[ct]
    for g in sorted(both[ct]):
        txs = gi[ct][g]
        called = [t for t in txs if iso[ct][t][1]]
        glf, gp = srg[ct][g]
        gcall = int(gp < 0.05 and glf > 0)
        gdn = int(gp < 0.05 and glf < 0)
        gd = sum(mean_cpm(t, arm, "DMSO") for t in txs)

        Ag = ""
        if gcall and called:
            dall = sum(mean_cpm(t, arm, "SMG1i") - mean_cpm(t, arm, "DMSO") for t in txs)
            dcal = sum(mean_cpm(t, arm, "SMG1i") - mean_cpm(t, arm, "DMSO") for t in called)
            if dall > 0:
                Ag = f"{dcal / dall:.6f}"

        pred = ""
        if called and gd > 0:
            s = sum((mean_cpm(t, arm, "DMSO") / gd) * (2 ** iso[ct][t][0]) for t in txs)
            if s > 0:
                pred = f"{math.log2(s):.6f}"

        rows.append([ct, g, len(txs), len(called), int(len(called) > 0), gcall, gdn,
                     f"{glf:.6f}", f"{gd:.6f}", Ag, pred, int(g in all4)])

f = os.path.join(OUT, "r12c_ctspec.csv")
with open(f, "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["ct", "gene", "n_iso", "n_called", "has_called", "gene_called",
                "gene_down", "gene_logfc", "gene_cpm_dmso", "A_g", "pred_logfc",
                "testable_all4"])
    w.writerows(rows)
print(f"\nwrote {f}  ({len(rows):,} gene x cell-type rows)")

# sanity: the >=1-vs-0 odds ratio must reproduce the already-reported 4.9-7.1
print("\nsanity check -- reproduce the answered >=1 vs 0 odds ratio (all testable genes):")
for ct in CT:
    r = [x for x in rows if x[0] == ct]
    n11 = sum(1 for x in r if x[4] == 1 and x[5] == 1)
    n10 = sum(1 for x in r if x[4] == 1 and x[5] == 0)
    n01 = sum(1 for x in r if x[4] == 0 and x[5] == 1)
    n00 = sum(1 for x in r if x[4] == 0 and x[5] == 0)
    orr = (n11 * n00) / (n10 * n01) if n10 and n01 else float("nan")
    print(f"  {ct:4s} OR {orr:5.1f}   (n11 {n11:,}  n10 {n10:,}  n01 {n01:,}  n00 {n00:,})")
