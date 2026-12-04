# -*- coding: utf-8 -*-
"""Supplemental table for R3-1: our result for every transcript in the
Palou-Marquez consensus set.

One row per Palou transcript (130 NMD targets + 130 paired controls). For each,
the matched long-read isoform and our posterior log2 fold change and lfsr in all
four cell types.

Matching rule: a Palou ENST is matched to our data through SQANTI's
associated_transcript. Full splice matches are used in preference to incomplete
splice matches; where several of our isoforms are a full splice match to the same
ENST, the one with the highest mean expression is reported and the count given.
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
OUT = os.path.join(B, "supplemental_tables", "ST_palou_consensus_overlap.csv")
CT = ["AT2", "LAE", "FB", "MV"]
ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}
sv = lambda x: str(x).split(".")[0].strip()

# ---- Palou S4 ----
rows = []
with open_workbook(PALOU) as wb:
    with wb.get_sheet("S4") as sh:
        for r in sh.rows():
            rows.append([c.v for c in r])
h = rows[0]
IDX = {k: h.index(k) for k in ("ensembl_transcript_id", "ensembl_gene_id",
                               "final_consensus", "gene_symbol", "NMD_event_type")}
pal = []
for r in rows[1:]:
    if r[IDX["ensembl_transcript_id"]]:
        pal.append({k: r[v] for k, v in IDX.items()})
print(f"Palou consensus transcripts: {len(pal)}")

# ---- ENST -> our isoforms, with SQANTI category ----
enst_iso = defaultdict(list)
with open(os.path.join(B, "nmd_fig_data", "nmd_lungcells_classification.txt"),
          encoding="utf8", errors="replace") as fh:
    hh = fh.readline().rstrip("\n").split("\t")
    ii, ia, isc = hh.index("isoform"), hh.index("associated_transcript"), hh.index("structural_category")
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) > max(ia, isc) and f[ia] and f[ia] != "novel":
            enst_iso[sv(f[ia])].append((f[ii], f[isc]))

# ---- our per-cell-type logFC / lfsr, from ST6 ----
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib", "xlsx_read.py")
spec = importlib.util.spec_from_file_location("xlsx_read", SP)
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)
ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")
stat = defaultdict(dict)      # ct -> txid -> (logFC, lfsr)
for sh, _ in xr.sheets(ST6):
    rr = list(xr.rows(ST6, sh)); ix = {k: n for n, k in enumerate(rr[0])}
    for r in rr[1:]:
        if len(r) <= max(ix.values()):
            continue
        try:
            stat[sh][str(r[ix["txid"]])] = (float(r[ix["logFC"]]), float(r[ix["adj.P.Val"]]))
        except (TypeError, ValueError):
            pass
in_cat = set(stat["AT2"])

# ---- expression, to pick among multiple FSM matches ----
cmf = os.path.join(B, "nmd_fig_data", "nmd_lungcells_filtered.count_matrix.txt")
tot = {}
with open(cmf, encoding="utf8") as fh:
    fh.readline()
    for line in fh:
        f = line.rstrip("\n").split(",")
        if f[0] in in_cat:
            tot[f[0]] = sum(float(x) for x in f[1:])

out = []
for p in pal:
    e = sv(p["ensembl_transcript_id"])
    isos = [(i, c) for i, c in enst_iso.get(e, []) if i in in_cat]
    fsm = [(i, c) for i, c in isos if c == "full-splice_match"]
    ism = [(i, c) for i, c in isos if c == "incomplete-splice_match"]
    if fsm:
        pick = max(fsm, key=lambda x: tot.get(x[0], 0)); status = "FSM"; n = len(fsm)
    elif ism:
        pick = max(ism, key=lambda x: tot.get(x[0], 0)); status = "ISM only"; n = len(ism)
    else:
        pick = (None, None); status = "not detected"; n = 0
    row = {
        "ensembl_transcript_id": e,
        "ensembl_gene_id": sv(p["ensembl_gene_id"]),
        "gene_symbol": p["gene_symbol"],
        "palou_class": p["final_consensus"],
        "palou_NMD_event_type": p["NMD_event_type"],
        "match_status": status,
        "matched_isoform": pick[0] or "",
        "n_matching_isoforms": n,
    }
    hits = []
    for ct in CT:
        if pick[0] and pick[0] in stat[ct]:
            lf, ls = stat[ct][pick[0]]
            row[f"{ct}_log2FC"] = round(lf, 4); row[f"{ct}_lfsr"] = f"{ls:.3g}"
            if ls < 0.05 and lf > 0:
                hits.append(ct)
        else:
            row[f"{ct}_log2FC"] = ""; row[f"{ct}_lfsr"] = ""
    row["NMD_susceptible_in"] = ",".join(hits)
    row["n_cell_types_called"] = len(hits)
    out.append(row)

cols = (["ensembl_transcript_id", "ensembl_gene_id", "gene_symbol", "palou_class",
         "palou_NMD_event_type", "match_status", "matched_isoform", "n_matching_isoforms"]
        + [f"{ct}_{s}" for ct in CT for s in ("log2FC", "lfsr")]
        + ["NMD_susceptible_in", "n_cell_types_called"])
with open(OUT, "w", newline="", encoding="utf8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(out)
print(f"wrote {OUT}  ({len(out)} rows)")

for cls in ("NMD_target", "control"):
    s = [r for r in out if r["palou_class"] == cls]
    f = [r for r in s if r["match_status"] == "FSM"]
    c = [r for r in f if r["n_cell_types_called"] > 0]
    print(f"  {cls:11s} {len(s):3d} transcripts | FSM {len(f):3d} | "
          f"called in >=1 cell type {len(c):3d} ({100*len(c)/len(f):.1f}% of FSM)")
