# -*- coding: utf-8 -*-
"""Traceability script for the three R1-2b ranges quoted in the main text.

WHY THIS FILE EXISTS. The three ranges below were originally computed in throwaway
`python -c` one-liners and were never written to a script, so a Dec-2026 traceability
audit could not find their source. This reproduces them from r12b_spec.csv, which
r12b_v2.py writes. Nothing here is new analysis -- it is the one-liners, saved.

POPULATION: all-donor calls. r12b_v2.py keeps the 26 paper samples
(`assert len(keep) == 26`), i.e. AT2/FB/MV on donors 001V/027U/029T and LAE on ALL FOUR
of 010R/017Q/047N/066Q. There is no drop-one-LAE-donor variant anywhere in the R1-2b
chain. If a neighbouring paragraph uses drop-one calls, the two are on different bases
and must not be read as one analysis.

THE GRAIN MATTERS and both are printed. Pooling across the four cell type-specific sets
gives a narrower range than reporting each set separately, because LAE supplies most of
the observations. Neither grain is asserted here to be the right one.

DEFINITIONS (inherited from r12b_v2.py): NMD susceptible call = ST6 adj.P.Val < 0.05 &
logFC > 0, where adj.P.Val IS the mashr lfsr; "cell type-specific" = called in exactly one
cell type; detection = > 2 reads in that cell type and treatment; parent-gene CPM = summed
CPM of the gene's other tested isoforms, focal isoform excluded, composites not counted.
"""
import csv
import os
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
CTS = ["AT2", "LAE", "FB", "MV"]
DET = 2

rows = list(csv.DictReader(open(os.path.join(HERE, "r12b_spec.csv"), encoding="utf8")))
home = {}
reads = defaultdict(dict)
gene = defaultdict(list)
for r in rows:
    home[r["txid"]] = r["home"]
    reads[r["txid"]][(r["ct"], r["treatment"])] = float(r["reads"])
    if r["gene_cpm"] != "":
        gene[(r["home"], r["ct"], r["treatment"])].append(float(r["gene_cpm"]))

med = statistics.median

# ---- 1 & 2: parent genes in cell types where the isoform was NOT called ----
print("1-2. PARENT GENE, measured OUTSIDE the home cell type")
print("     %-16s %-10s %10s %10s" % ("home set", "measured in", "% nonzero", "median CPM"))
pcts, meds = [], []
for h in CTS:
    for c in CTS:
        if c == h:
            continue
        for t in ("DMSO", "SMG1i"):
            v = gene[(h, c, t)]
            p = 100 * sum(1 for x in v if x > 0) / len(v)
            pcts.append(p)
            meds.append(med(v))
            if t == "DMSO":
                print("     %-16s %-10s %9.1f%% %10.2f" % (h + "-specific", c, p, med(v)))
print("\n     RANGE over all 24 (home set x other cell type x treatment) cells:")
print("       %% with non-zero parent-gene CPM : %.1f - %.1f   (main text says 87-99)"
      % (min(pcts), max(pcts)))
print("       median parent-gene CPM          : %.2f - %.2f  (main text says ~10-100)"
      % (min(meds), max(meds)))

# ---- 3: does SMG1i reveal them elsewhere? ----
print("\n3. CELL TYPE-SPECIFIC ISOFORMS UNDETECTED IN ANY OTHER CELL TYPE UNDER DMSO,")
print("   THEN DETECTED IN >=1 OTHER CELL TYPE UNDER SMG1i")
rates = []
for h in CTS:
    txs = [t for t in home if home[t] == h]
    absent = [t for t in txs
              if not any(reads[t][(c, "DMSO")] > DET for c in CTS if c != h)]
    revealed = [t for t in absent
                if any(reads[t][(c, "SMG1i")] > DET for c in CTS if c != h)]
    pct = 100 * len(revealed) / len(absent) if absent else float("nan")
    rates.append(pct)
    print("     %-4s %5d absent elsewhere -> %5d revealed (%.1f%%)"
          % (h, len(absent), len(revealed), pct))
print("\n     RANGE: %.1f - %.1f%%   (main text says 42-53)" % (min(rates), max(rates)))
print("     NOTE: 42-53%% is AT2/LAE/MV only. FB is the floor at 23.5%%, on just 17")
print("     isoforms, so quote 24-53%% or state the FB n.")
