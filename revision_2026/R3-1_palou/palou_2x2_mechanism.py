# -*- coding: utf-8 -*-
"""R3-1: the Palou-Marquez 2x2, the McNemar p, and the NMD-mechanism breakdown.

This script computes the Palou-Marquez target-vs-control comparison and the breakdown
by NMD trigger. palou_overlap2.py reports presence in the tested set, the count of genes
with both members testable, and per-cell-type called rates; it does not compute these.

IT DOES NOT NEED THE PALOU WORKBOOK. The transcript pairs, classes and NMD-event
annotations are in our own deposited supplemental_tables/ST_palou_consensus_overlap.csv,
so this runs from a clean checkout.

TWO POPULATIONS, AND THEY DIFFER -- this is the thing the audit surfaced:
  the 2x2             is over the 94 GENES where both the target and its matched control
                      are testable at ENST level
  the mechanism split is over the 98 TARGETS with any ENST-level match (FSM or ISM-only)
Both are reported below so the difference is visible rather than silent.

THE CALLED RULE, which the deposited table does not record. A Palou transcript counts
as called if ANY of our isoforms mapped to that ENST is called NMD susceptible in at
least one cell type (ST6: adj.P.Val < 0.05 and logFC > 0, where adj.P.Val IS the mashr
lfsr). The table stores one picked isoform per entry, so counting from its
n_cell_types_called column under-counts and gives 56/0/1/37 and uORF 4/32 instead.
"""
import csv, importlib.util, os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.environ.get("NMD_PROJ", os.path.join(HERE, "..", "..", "..", "..", ".."))
CT = ["AT2", "LAE", "FB", "MV"]
sv = lambda x: str(x).split(".")[0].strip()

# ---- Palou pairs, from our own deposited table ----
OV = os.path.join(B, "supplemental_tables", "ST_palou_consensus_overlap.csv")
rows = list(csv.DictReader(open(OV, encoding="utf-8-sig")))
tgt = {sv(r["ensembl_transcript_id"]): r for r in rows if r["palou_class"] == "NMD_target"}
ctl = {sv(r["ensembl_transcript_id"]): r for r in rows if r["palou_class"] == "control"}
gene_of = {sv(r["ensembl_transcript_id"]): sv(r["ensembl_gene_id"]) for r in rows}
ctl_by_gene = {gene_of[t]: t for t in ctl}
print(f"Palou: {len(tgt)} NMD target transcripts, {len(ctl)} controls, "
      f"{len(set(gene_of.values()))} genes")

# ---- our isoform -> ENST map, from SQANTI ----
iso2enst = {}
cf = os.path.join(B, "nmd_fig_data", "nmd_lungcells_classification.txt")
with open(cf, encoding="utf8", errors="replace") as fh:
    hh = fh.readline().rstrip("\n").split("\t")
    ii, ia = hh.index("isoform"), hh.index("associated_transcript")
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) > ia and f[ia] and f[ia] != "novel":
            iso2enst[f[ii]] = sv(f[ia])
print(f"our isoforms with an ENST assignment: {len(iso2enst):,}")

# ---- our isoform-level NMD calls, from ST6 ----
spec = importlib.util.spec_from_file_location(
    "xlsx_read", os.path.join(HERE, "..", "_lib", "xlsx_read.py"))
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)
ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")

called_enst = set()          # ENSTs with >=1 mapped isoform called in >=1 cell type
tested_enst = set()
for sh, _ in xr.sheets(ST6):
    rr = list(xr.rows(ST6, sh))
    ix = {k: n for n, k in enumerate(rr[0])}
    for r in rr[1:]:
        if len(r) <= max(ix.values()):
            continue
        e = iso2enst.get(str(r[ix["txid"]]))
        if not e:
            continue
        tested_enst.add(e)
        try:
            if float(r[ix["adj.P.Val"]]) < 0.05 and float(r[ix["logFC"]]) > 0:
                called_enst.add(e)
        except (TypeError, ValueError):
            pass
print(f"ENSTs represented in our tested set: {len(tested_enst):,}  "
      f"of which called in >=1 cell type: {len(called_enst):,}\n")

is_called = lambda e: e in called_enst

# ---- the 2x2, over genes where BOTH the target and its control are ENST-testable ----
both_testable = [t for t, r in tgt.items()
                 if r["match_status"] in ("FSM", "ISM only")
                 and ctl_by_gene.get(gene_of[t]) in tested_enst]
a = b = d = e_ = 0
for t in both_testable:
    c = ctl_by_gene.get(gene_of[t])
    tc, cc = is_called(t), (c is not None and is_called(c))
    if tc and not cc: a += 1
    elif cc and not tc: b += 1
    elif tc and cc: d += 1
    else: e_ += 1
n_disc = a + b
p = 2 * 0.5 ** n_disc if n_disc else float("nan")
print(f"2x2 over the {len(both_testable)} genes with BOTH members ENST-testable")
print(f"  target called, control not : {a}")
print(f"  control called, target not : {b}")
print(f"  both                       : {d}")
print(f"  neither                    : {e_}")
print(f"  McNemar exact p = 2 x 0.5^{n_disc} = {p:.3g}\n")

# ---- mechanism breakdown, over targets with ANY ENST-level match ----
enst_tested = [t for t, r in tgt.items() if r["match_status"] in ("FSM", "ISM only")]
def mech(r):
    ev = r["palou_NMD_event_type"]; u = "uORF" in ev; i = "Intronic" in ev
    return "both" if (u and i) else ("uORF" if u else ("intronic" if i else "none"))
print(f"mechanism, over the {len(enst_tested)} ENST-tested targets")
for k, lab in (("intronic", "intronic-spliced 3'UTR only"),
               ("uORF", ">=2 uORFs only"), ("both", "both triggers")):
    S = [t for t in enst_tested if mech(tgt[t]) == k]
    n = sum(1 for t in S if is_called(t))
    if S:
        print(f"  {lab:28} {n:3}/{len(S):<3} = {100*n/len(S):5.1f}%")
print(f"  {'(classes sum to)':28} {len(enst_tested)}")
