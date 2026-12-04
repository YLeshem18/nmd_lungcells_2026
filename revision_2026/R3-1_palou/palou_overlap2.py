# -*- coding: utf-8 -*-
"""R3-1 v2: overlap with the Palou-Marquez consensus set, at TRANSCRIPT level.

v1 was wrong. Palou's S4 pairs an NMD target transcript with a control transcript
OF THE SAME GENE -- 130 genes, 260 transcripts. So a gene-level comparison makes
targets and controls identical and cannot measure specificity at all.

The correct test is per transcript, and it is exactly the test our isoform-level
data is built for: of Palou's 130 paired transcripts, do we call the NMD target
isoform NMD susceptible while not calling its matched control isoform?

Mapping: our long-read isoforms carry a SQANTI `associated_transcript` (ENST) for
FSM/ISM categories. Palou's ENSTs are matched against that. Isoforms with no ENST
assignment (NIC/NNC/novel) cannot match by construction and are reported.
"""
import csv, importlib.util, os
from collections import defaultdict
from pyxlsb import open_workbook

B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
# Palou-Marquez et al. (2025) Supplementary Data 2, not redistributed here.
# Download 13059_2025_3727_MOESM2_ESM.xlsb from the paper and point
# NMD_PALOU_XLSB at it.
PALOU = os.environ.get("NMD_PALOU_XLSB",
                       os.path.join(B, "external",
                                    "13059_2025_3727_MOESM2_ESM.xlsb"))
CT = ["AT2", "LAE", "FB", "MV"]
sv = lambda x: str(x).split(".")[0].strip()

# ---- Palou paired transcripts ----
rows = []
with open_workbook(PALOU) as wb:
    with wb.get_sheet("S4") as sh:
        for r in sh.rows():
            rows.append([c.v for c in r])
h = rows[0]
it, ig, ic = (h.index("ensembl_transcript_id"), h.index("ensembl_gene_id"),
              h.index("final_consensus"))
pal_t, pal_c = {}, {}
for r in rows[1:]:
    if not r[it]:
        continue
    (pal_t if str(r[ic]) == "NMD_target" else pal_c)[sv(r[it])] = sv(r[ig])
print(f"Palou: {len(pal_t)} NMD target transcripts, {len(pal_c)} control transcripts, "
      f"{len(set(pal_t.values()) | set(pal_c.values()))} genes")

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
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib", "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)
ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")
called, tested = defaultdict(set), defaultdict(set)
for sh, _ in xr.sheets(ST6):
    rr = list(xr.rows(ST6, sh)); ix = {k: n for n, k in enumerate(rr[0])}
    for r in rr[1:]:
        if len(r) <= max(ix.values()):
            continue
        tx = str(r[ix["txid"]]); e = iso2enst.get(tx)
        if not e:
            continue
        tested[sh].add(e)
        try:
            if float(r[ix["adj.P.Val"]]) < 0.05 and float(r[ix["logFC"]]) > 0:
                called[sh].add(e)
        except (TypeError, ValueError):
            pass
uc = set().union(*called.values()); ut = set().union(*tested.values())

tt = set(pal_t) & ut
tc = set(pal_c) & ut
print(f"\nPalou NMD target transcripts present in our tested set : {len(tt)}/{len(pal_t)}")
print(f"Palou control transcripts present in our tested set    : {len(tc)}/{len(pal_c)}")
both = {g for g in set(pal_t.values()) & set(pal_c.values())
        if any(t in tt for t, gg in pal_t.items() if gg == g)
        and any(c in tc for c, gg in pal_c.items() if gg == g)}
print(f"genes with BOTH their target and control transcript testable: {len(both)}")

print(f"\n{'cell type':10}{'base rate':>11}{'NMD targets called':>22}{'controls called':>19}")
for ct in CT + ["UNION"]:
    cc = uc if ct == "UNION" else called[ct]
    te = ut if ct == "UNION" else tested[ct]
    base = 100 * len(cc) / len(te)
    a, b = tt & cc, tc & cc
    print(f"{ct:10}{base:10.1f}%{len(a):>10}/{len(tt):<3} {100*len(a)/len(tt):5.1f}%"
          f"{len(b):>9}/{len(tc):<3} {100*len(b)/len(tc):5.1f}%")

print("\nbase rate = our isoform-level NMD calls / our ENST-mapped tested isoforms")
