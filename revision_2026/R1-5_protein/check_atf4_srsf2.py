# -*- coding: utf-8 -*-
"""Verify the three unchecked R1-5b claims against the SQANTI3 classification:
  1. ATF4's NMD susceptible isoforms encode the canonical 351-aa protein
  2. none of them carries an exon junction downstream of its stop codon
  3. 5 of SRSF2's 10 NMD susceptible isoforms encode the canonical 221-aa protein
"""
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
GENES = {"ENSG00000128272": "ATF4", "ENSG00000161547": "SRSF2"}
sv = lambda x: x.split(".")[0]

tx2g, called = {}, defaultdict(set)      # called[gene] = txids called in >=1 ct
ST6 = B + r"\supplemental_tables\Supplemental_Table_S6.xlsx"
for sh, _ in xr.sheets(ST6):
    rows = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rows[0])}
    for r in rows[1:]:
        if len(r) <= max(ix.values()):
            continue
        g = sv(str(r[ix["gene_id"]]))
        if g not in GENES:
            continue
        tx = str(r[ix["txid"]]); tx2g[tx] = GENES[g]
        try:
            if float(r[ix["adj.P.Val"]]) < 0.05 and float(r[ix["logFC"]]) > 0:
                called[GENES[g]].add(tx)
        except (TypeError, ValueError):
            pass

cf = B + r"\nmd_fig_data\nmd_lungcells_classification.txt"
rowsout = {}
with open(cf, encoding="utf8", errors="replace") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    I = {h: i for i, h in enumerate(hdr)}
    want = ["isoform", "structural_category", "exons", "coding", "ORF_length",
            "CDS_length", "CDS_start", "CDS_end", "predicted_NMD", "length", "ORF_seq"]
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[I["isoform"]] in tx2g:
            rowsout[f[I["isoform"]]] = {k: (f[I[k]] if I[k] < len(f) else "") for k in want}

for gname, canon in (("ATF4", 351), ("SRSF2", 221)):
    txs = sorted(t for t, g in tx2g.items() if g == gname)
    print(f"\n{'='*86}\n{gname}: {len(txs)} catalogued isoforms, "
          f"{len(called[gname])} called NMD susceptible\n{'='*86}")
    print(f"{'isoform':34s}{'call':5s}{'cat':6s}{'ex':3s}{'coding':8s}"
          f"{'ORFaa':>6}{'pNMD':>6}")
    seqs = defaultdict(list)
    for t in txs:
        r = rowsout.get(t)
        if not r:
            print(f"{t:34s}  -- not in classification --"); continue
        aa = r["ORF_length"]
        mark = "YES" if t in called[gname] else "."
        print(f"{t[:33]:34s}{mark:5s}{r['structural_category'][:5]:6s}"
              f"{r['exons']:3s}{r['coding'][:7]:8s}{aa:>6}{r['predicted_NMD'][:5]:>6}")
        if t in called[gname] and r["ORF_seq"]:
            seqs[r["ORF_seq"]].append(t)

    print(f"\n  distinct ORF protein sequences among the CALLED isoforms: {len(seqs)}")
    for s, ts in sorted(seqs.items(), key=lambda kv: -len(kv[1])):
        print(f"    {len(ts)} isoform(s), {len(s)} aa"
              f"{'  <-- matches canonical ' + str(canon) if len(s) == canon else ''}")
        for t in ts:
            print(f"        {t}")
