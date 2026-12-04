# -*- coding: utf-8 -*-
"""How do Palou's 260 consensus transcripts match our isoforms -- by full splice
match (the transcript itself) or only by incomplete splice match (a fragment)?

ISM means our isoform is a truncated version of the annotated transcript, so an
ISM-only match is weaker evidence that we observed Palou's transcript at all.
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
sv = lambda x: str(x).split(".")[0].strip()

rows = []
with open_workbook(PALOU) as wb:
    with wb.get_sheet("S4") as sh:
        for r in sh.rows():
            rows.append([c.v for c in r])
h = rows[0]
it, ic = h.index("ensembl_transcript_id"), h.index("final_consensus")
pal = {"NMD_target": set(), "control": set()}
for r in rows[1:]:
    if r[it]:
        pal[str(r[ic])].add(sv(r[it]))

# ENST -> list of (our isoform, SQANTI category)
enst_iso = defaultdict(list)
cf = os.path.join(B, "nmd_fig_data", "nmd_lungcells_classification.txt")
with open(cf, encoding="utf8", errors="replace") as fh:
    hh = fh.readline().rstrip("\n").split("\t")
    ii, ia, isc = hh.index("isoform"), hh.index("associated_transcript"), hh.index("structural_category")
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) > max(ia, isc) and f[ia] and f[ia] != "novel":
            enst_iso[sv(f[ia])].append((f[ii], f[isc]))

# which of our isoforms are in the tested catalogue (ST6)?
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib", "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)
ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")
in_cat, called = set(), defaultdict(set)
for sh, _ in xr.sheets(ST6):
    rr = list(xr.rows(ST6, sh)); ix = {k: n for n, k in enumerate(rr[0])}
    for r in rr[1:]:
        if len(r) <= max(ix.values()):
            continue
        tx = str(r[ix["txid"]]); in_cat.add(tx)
        try:
            if float(r[ix["adj.P.Val"]]) < 0.05 and float(r[ix["logFC"]]) > 0:
                called[sh].add(tx)
        except (TypeError, ValueError):
            pass
anycall = set().union(*called.values())

for lab in ("NMD_target", "control"):
    S = pal[lab]
    nf = ni = nn = 0
    fsm_called = ism_called = 0
    for e in S:
        isos = [(i, c) for i, c in enst_iso.get(e, []) if i in in_cat]
        cats = {c for _, c in isos}
        has_f = "full-splice_match" in cats
        has_i = "incomplete-splice_match" in cats
        if has_f:
            nf += 1
            if any(i in anycall for i, c in isos if c == "full-splice_match"):
                fsm_called += 1
        elif has_i:
            ni += 1
            if any(i in anycall for i, c in isos):
                ism_called += 1
        else:
            nn += 1
    print(f"\n=== Palou {lab} ({len(S)} transcripts) ===")
    print(f"  matched by >=1 FSM isoform in our catalogue : {nf}")
    print(f"  matched ONLY by ISM (fragment)              : {ni}")
    print(f"  no isoform in our catalogue                 : {nn}")
    print(f"  of the FSM-matched, called NMD susceptible  : {fsm_called}/{nf}"
          f"  ({100*fsm_called/nf:.1f}%)" if nf else "")
    if ni:
        print(f"  of the ISM-only, called NMD susceptible     : {ism_called}/{ni}")
