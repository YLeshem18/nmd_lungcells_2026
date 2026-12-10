# -*- coding: utf-8 -*-
"""Independently verify the ATF4 downstream-junction claim.

Peer's EJC checker reports all five called ATF4 isoforms are class last_exon
with zero junctions downstream of the stop. Check that here from the isocall
GTF + the SQANTI classification, using nmd_checks/nmd_ejc_geometry.py.

Project rule: the 50-nt rule uses the LAST junction, never the nearest, and the
last exon carries no EJC.
"""
import gzip, os, sys, importlib.util

import os as _os
B = _os.environ.get("NMD_PROJ",
    _os.path.join(_os.path.expanduser("~"), "Desktop", "claude NMD"))
sys.path.insert(0, os.path.join(B, "nmd_checks"))
import nmd_ejc_geometry as G

TX = ["ENSG00000128272.20.novel1", "ENST00000337304.2", "ENST00000674835.2",
      "ENST00000674920.3", "ENST00000676346.2"]

# ---- exons from the isocall GTF ----
exons, strand, chrom = {t: [] for t in TX}, {}, {}
gtf = os.path.join(B, "nmd_isocall_4ct.gtf.gz")
with gzip.open(gtf, "rt", encoding="utf8", errors="replace") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        attr = f[8]
        for t in TX:
            if f'transcript_id "{t}"' in attr:
                exons[t].append((int(f[3]), int(f[4])))
                strand[t] = f[6]; chrom[t] = f[0]
                break
for t in TX:
    print(f"{t:30s} {chrom.get(t,'?'):6s} {strand.get(t,'?')}  exons={len(exons[t])}")

# ---- stop codon (genomic) from the SQANTI classification ----
cls = os.path.join(B, "nmd_fig_data", "nmd_lungcells_classification.txt")
cds = {}
with open(cls, encoding="utf8", errors="replace") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    I = {h: i for i, h in enumerate(hdr)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[I["isoform"]] in TX:
            cds[f[I["isoform"]]] = (f[I["CDS_genomic_start"]], f[I["CDS_genomic_end"]],
                                    f[I["predicted_NMD"]], f[I["exons"]])

print(f"\n{'isoform':30s}{'strand':8s}{'junctions (tx coords)':34s}"
      f"{'stop_tx':>9}{'n_down':>8}  class")
for t in TX:
    ex = G.order_exons(exons[t], strand[t])
    L = G.exon_lengths(ex)
    J = G.junction_positions(L)
    g_start, g_end, pnmd, nex = cds[t]
    # stop codon first base = CDS genomic end on + strand
    stop_g = int(g_end) if strand[t] == "+" else int(g_start)
    stop_tx = G.genomic_to_tx(stop_g, ex, strand[t])
    geo = G.stop_geometry(stop_tx, J, L)
    jstr = ",".join(str(j) for j in J) if J else "(none)"
    ndown = geo["n_downstream"] if isinstance(geo, dict) and "n_downstream" in geo else geo
    print(f"{t:30s}{strand[t]:8s}{jstr[:33]:34s}{stop_tx:>9}{str(ndown):>8}  {geo}")
    print(f"{'':30s}CDS genomic {g_start}-{g_end}   SQANTI predicted_NMD={pnmd}  exons={nex}")
