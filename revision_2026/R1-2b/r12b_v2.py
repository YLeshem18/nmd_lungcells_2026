# -*- coding: utf-8 -*-
"""R1-2b v2 data prep -- supersedes r12b_data.py.

Answers reviewer R1-2b: "What is the relative expression of cell-type specific
NMD-susceptible isoforms compared with shared NMD-susceptible isoforms? If cell-type
specific isoforms are driven primarily by lowly expressed genes, this would be worth
noting, as it could signify limitations in capture of RNA types rather than differential
isoform regulation across tissues."

WHAT CHANGED FROM v1, AND WHY (all from the pre-execution plan review)

 1. BOTH TREATMENTS everywhere. v1 had panel A on SMG1i only and panel B on DMSO only.
    v1's header justified dropping DMSO by claiming both groups sit near zero under DMSO.
    That is wrong twice over: the medians are 0.035-0.078 (not zero, and separated), and
    SMG1i is the MORE circular condition, because the specific/shared label is itself
    defined by the SMG1i-vs-DMSO test. DMSO is the independent view.

 2. RAW READS kept alongside CPM. A CPM of exactly 0 is a non-measurement, not a small
    measurement. Detection (0 / 1-2 / >2 reads) is reported separately from CPM so a
    point mass at zero never enters a box statistic, and zeros are never pseudo-counted
    onto a log axis.

 3. PER-CELL-TYPE gene CPM. v1 averaged gene DMSO CPM across all four cell types into one
    number per gene (`/4.0`), so it could not speak to any within-cell-type question.

 4. FOCAL ISOFORM EXCLUDED from its own parent-gene CPM. Otherwise the gene total is
    inflated by the very isoform under test, always upward and always in the cell type
    that called it. Median effect is <1%, but 486 isoforms exceed 10% of their gene and
    120 exceed 50%, so the tail is real.

 5. ALL FOUR cell-type-specific sets, not LAE alone. LAE holds 7,637 of the 9,154
    specific isoforms and is the only arm with no donor overlap with the others
    (LAE = 010R/017Q/047N/066Q; AT2, FB and MV all = 001V/027U/029T). It also answers
    R1-2b in the OPPOSITE direction from the other three. A LAE-only figure would report
    the most favourable arm without saying so.

 6. STRICT SET flagged. An isoform "called only in X" may simply be under-powered
    elsewhere. The project convention for clearly-not-NMD is lfsr > 0.30, so each
    specific isoform is additionally marked strict=1 when it is lfsr > 0.30 in all three
    other cell types. Reported as a sensitivity row, never as the primary definition.

 7. NOVEL FLAG kept. R3-3 separately attacks novel isoforms, and this reviewer's words
    are "limitations in capture of RNA types", so the novel fraction has to be visible.

 8. GENES WITH NO MEASURABLE ISOFORM are written as NA, not 0.0. v1 wrote a literal 0.0
    for 29 genes that have no non-composite tested isoform -- a missing value displayed
    as a measurement, dragging the lower whisker.

DEFINITIONS (unchanged from v1, verified against ST6)
  call        ST6 adj.P.Val < 0.05 & logFC > 0. ST6's adj.P.Val IS the mashr lfsr.
              Reproduces ST6's own nmd_responsive column 162,800/162,800 in all 4 sheets.
  cell types  AT2/LAE/FB/MV -> count-matrix arms AT/DD/FB/MV. LAE is NON-ALI DD only;
              DD_ALI and DO are excluded, leaving the 26 paper samples.
  CPM         per-sample count / that sample's library size over all 645,272 rows * 1e6,
              averaged within (arm, treatment).
  gene        ST6 gene_id split on '::', version stripped, unique. Composite isoforms are
              excluded from gene CPM sums (no double counting) but retained for group
              membership -- a gene can therefore join a group via an isoform whose
              expression is not counted. Figure legend must say so.

OUTPUTS
  r12b_iso.csv   txid, ct, group, treatment, cpm, reads, novel      (panel A)
  r12b_gene.csv  gene, ct, group3, treatment, cpm                   (panel B)
  r12b_spec.csv  txid, home (the cell type that called it), ct, treatment,
                 cpm, reads, gene_cpm (focal isoform excluded), strict, novel
                 -> the new figure, for all four specific sets
"""
import csv
import importlib.util
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("xlsx_read", os.path.join(HERE, "xlsx_read.py"))
xr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(xr)

import os as _os
B = _os.environ.get("NMD_PROJ",
    _os.path.join(_os.path.expanduser("~"), "Desktop", "claude NMD"))
ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")
CM = os.path.join(B, "nmd_fig_data", "nmd_lungcells_filtered.count_matrix.txt")

CTS = ["AT2", "LAE", "FB", "MV"]
ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}
TRT = ["DMSO", "SMG1i"]
NOT_NMD_LFSR = 0.30          # project convention for "clearly not NMD"

# ---------------------------------------------------------------- ST6 calls
tx2gid = {}
called_in = defaultdict(set)
lfsr = defaultdict(dict)     # txid -> ct -> lfsr, for the strict definition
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
            p, lg = float(r[pi]), float(r[li])
        except (TypeError, ValueError):
            continue
        lfsr[tx][sh] = p
        if p < 0.05 and lg > 0:
            called_in[tx].add(sh)
assert set(lfsr[next(iter(lfsr))]) == set(CTS), "ST6 sheet names are not the 4 cell types"
print(f"isoforms tested {len(tx2gid):,}   NMD-susceptible somewhere {len(called_in):,}")

# ---------------------------------------------------------------- counts -> CPM
with open(CM, encoding="utf8") as fh:
    hdr = fh.readline().rstrip("\n").split(",")
    meta = []
    for c in hdr[1:]:
        p = c.split("_")
        arm = p[1] + ("_ALI" if len(p) > 4 and p[2] == "ALI" else "")
        meta.append((arm, "SMG1i" if c.endswith("Smg1i") else "DMSO"))
    keep = [i for i, (a, _) in enumerate(meta) if a in ("AT", "DD", "FB", "MV")]
    km = [meta[i] for i in keep]
    assert len(keep) == 26, f"expected the 26 paper samples, kept {len(keep)}"
    cnt, lib = {}, [0.0] * len(keep)
    for line in fh:
        f = line.rstrip("\n").split(",")
        v = [float(f[i + 1]) for i in keep]
        if f[0] in tx2gid:
            cnt[f[0]] = v
        for i, x in enumerate(v):
            lib[i] += x
print(f"library sizes from all 645,272 rows; tested isoforms with counts {len(cnt):,}")

COLS = {(ct, t): [i for i, (a, tt) in enumerate(km) if a == ARM[ct] and tt == t]
        for ct in CTS for t in TRT}
for k, v in COLS.items():
    assert v, f"no samples for {k}"


def cpm(tx, ct, t):
    v = cnt[tx]
    idx = COLS[(ct, t)]
    return sum(1e6 * v[i] / lib[i] for i in idx) / len(idx)


def reads(tx, ct, t):
    """Total raw reads across that cell type's samples -- for detection, not expression."""
    v = cnt[tx]
    return sum(v[i] for i in COLS[(ct, t)])


sv = lambda x: x.split(".")[0]
novel = lambda tx: 0 if tx.startswith("ENST") else 1

# ---------------------------------------------------------------- gene CPM per cell type
# Sum of tested, non-composite isoforms. NOT total gene expression: untested rows carry a
# median ~1.6% of each library. Axis labels must say "summed CPM of tested isoforms".
gene_iso = defaultdict(list)
n_comp = 0
for tx, gid in tx2gid.items():
    if "::" in gid:
        n_comp += 1
        continue
    if tx in cnt:
        gene_iso[sv(gid)].append(tx)
print(f"composite isoforms excluded from gene sums: {n_comp:,}")

gcpm = {}
for g, txs in gene_iso.items():
    for ct in CTS:
        for t in TRT:
            gcpm[(g, ct, t)] = sum(cpm(tx, ct, t) for tx in txs)

# ---------------------------------------------------------------- panel A
with open(os.path.join(HERE, "r12b_iso.csv"), "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["txid", "ct", "group", "treatment", "cpm", "reads", "novel"])
    n = defaultdict(int)
    for ct in CTS:
        for tx, s in called_in.items():
            if ct not in s or tx not in cnt:
                continue
            g = "Cell type-specific" if len(s) == 1 else "Shared"
            for t in TRT:
                w.writerow([tx, ct, g, t, f"{cpm(tx, ct, t):.6f}",
                            f"{reads(tx, ct, t):.0f}", novel(tx)])
            n[(ct, g)] += 1
print("panel A isoforms per (ct, group):", dict(n))

# ---------------------------------------------------------------- panel B
g_spec, g_shar, g_all = defaultdict(int), defaultdict(int), set()
for tx, gid in tx2gid.items():
    gs = [sv(p) for p in gid.split("::")]
    g_all.update(gs)
    if tx in called_in:
        for g in gs:
            (g_spec if len(called_in[tx]) == 1 else g_shar)[g] += 1


def grp3(g):
    if g_spec[g] and g_shar[g]:
        return "Both"
    if g_spec[g]:
        return "Only cell type-specific"
    if g_shar[g]:
        return "Only shared"
    return None


with open(os.path.join(HERE, "r12b_gene.csv"), "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["gene", "ct", "group3", "treatment", "cpm"])
    n2, n_na = defaultdict(int), 0
    for g in sorted(g_all):
        k = grp3(g)
        if k is None:
            continue
        if g not in gene_iso:          # no non-composite tested isoform -> NA, never 0.0
            n_na += 1
            continue
        for ct in CTS:
            for t in TRT:
                w.writerow([g, ct, k, t, f"{gcpm[(g, ct, t)]:.6f}"])
        n2[k] += 1
print("panel B genes per group:", dict(n2), f"| dropped as NA (no measurable isoform): {n_na}")

# ---------------------------------------------------------------- the new figure
# For every cell-type-specific isoform, its own expression AND its parent gene's, in all
# four cell types and both treatments. `home` is the cell type that called it, so the
# figure can be faceted by home and LAE read beside the donor-matched trio.
with open(os.path.join(HERE, "r12b_spec.csv"), "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["txid", "home", "ct", "treatment", "cpm", "reads",
                "gene_cpm", "strict", "novel"])
    nspec, nstrict = defaultdict(int), defaultdict(int)
    for tx, s in called_in.items():
        if len(s) != 1 or tx not in cnt:
            continue
        home = next(iter(s))
        others = [c for c in CTS if c != home]
        st = int(all(lfsr[tx].get(c, 0.0) > NOT_NMD_LFSR for c in others))
        gid = tx2gid[tx]
        g = sv(gid) if "::" not in gid else None
        nspec[home] += 1
        nstrict[home] += st
        for ct in CTS:
            for t in TRT:
                # parent gene MINUS the focal isoform, so the gene total is not inflated
                # by the very isoform under test
                gv = ""
                if g is not None and g in gene_iso:
                    gv = f"{gcpm[(g, ct, t)] - cpm(tx, ct, t):.6f}"
                w.writerow([tx, home, ct, t, f"{cpm(tx, ct, t):.6f}",
                            f"{reads(tx, ct, t):.0f}", gv, st, novel(tx)])
print("specific isoforms per home cell type:", dict(nspec))
print("  of which strict (lfsr > %.2f in all 3 others):" % NOT_NMD_LFSR, dict(nstrict))
print("  novel fraction:", {c: round(100 * sum(
    novel(tx) for tx, s in called_in.items() if len(s) == 1 and next(iter(s)) == c
    and tx in cnt) / max(nspec[c], 1), 1) for c in CTS})
print("wrote r12b_iso.csv, r12b_gene.csv, r12b_spec.csv")
