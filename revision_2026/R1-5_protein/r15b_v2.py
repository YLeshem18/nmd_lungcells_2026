# -*- coding: utf-8 -*-
"""R1-5b v2 -- rebuilt after the plan gate. Reviewer findings addressed:

F1 denominator is the TESTED set (ST6), not the SQANTI catalogue; both reported.
F2 ST6's published `nmd_responsive` column is USED, and asserted to equal
   (adj.P.Val < 0.05 & logFC > 0) on every row.
F3 ORF_seq carries a trailing '*'; stripped before the UniProt length assertion.
F4 for ATF4 the ORF-identity test is near-vacuous (almost every tested isoform
   carries the same ORF). Reported as such, NOT as a 100% finding.
F6 exon structures come from nmd_isocall_4ct.gtf.gz, which covers BOTH genes.
F7 count matrix is COMMA-delimited with 38 samples over six groups; LAE = DD
   WITHOUT DD_ALI. Parsed accordingly and asserted to 26 paper samples.
F8 stop taken from CDS_end via sqanti_stop_first_base, never CDS_genomic_*.
C1 control: logFC of ALL tested isoforms, called or not, plus gene-level logFC.
C2 intron-retention subcategory flagged.
C3 5'-completeness flagged by 5'UTR length and structural category.
A2 co-headline: expression-weighted share of the SMG1i CPM rise carried by
   intact-ORF isoforms (immune to annotation granularity).
"""
import csv, gzip, os, sys, glob, importlib.util
from collections import defaultdict, Counter

import os as _os
B = _os.environ.get("NMD_PROJ",
    _os.path.join(_os.path.expanduser("~"), "Desktop", "claude NMD"))
OUT = _os.path.dirname(_os.path.abspath(__file__))
r"\c765c378-5b87-4ed3-b210-53f48b893a3a\scratchpad"
sys.path.insert(0, os.path.join(B, "nmd_checks"))
import nmd_ejc_geometry as G

SP = _os.path.dirname(_os.path.abspath(__file__))
r"\4e93fa46-2665-43d3-8faf-c1e22270c281\scratchpad\xlsx_read.py"
spec = importlib.util.spec_from_file_location("xlsx_read", _os.path.join(SP, "xlsx_read.py"))
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)

CLS = os.path.join(B, "nmd_fig_data", "nmd_lungcells_classification.txt")
ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")
GTF = os.path.join(B, "nmd_isocall_4ct.gtf.gz")
CM  = os.path.join(B, "nmd_fig_data", "nmd_lungcells_filtered.count_matrix.txt")

GENES = {"ATF4":  ("ENSG00000128272", 351, "ENST00000337304", "+"),
         "SRSF2": ("ENSG00000161547", 221, "ENST00000359995", "-")}
CT = ["AT2", "LAE", "FB", "MV"]; ARM = {"AT2": "AT", "LAE": "DD", "FB": "FB", "MV": "MV"}
SRC = {"AT2": "at2", "LAE": "dd", "FB": "fb", "MV": "mv"}

# ---------------- SQANTI ----------------
rows = defaultdict(list)
with open(CLS, newline="", encoding="utf8", errors="replace") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        g = r["associated_gene"].split(".")[0]
        for sym, (ensg, *_ ) in GENES.items():
            if g == ensg:
                rows[sym].append(r)

# ---------------- ST6: use the published call column, and verify it ----------------
call, logfc, mism = defaultdict(dict), defaultdict(dict), 0
for sh, _ in xr.sheets(ST6):
    rr = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rr[0])}
    assert "nmd_responsive" in ix, f"ST6 sheet {sh} has no nmd_responsive column"
    for r in rr[1:]:
        if len(r) <= max(ix.values()):
            continue
        tx = str(r[ix["txid"]])
        try:
            lf = float(r[ix["logFC"]]); p = float(r[ix["adj.P.Val"]])
        except (TypeError, ValueError):
            continue
        pub = str(r[ix["nmd_responsive"]]).strip().upper() in ("TRUE", "1", "YES")
        if pub != (p < 0.05 and lf > 0):
            mism += 1
        call[sh][tx] = pub; logfc[sh][tx] = lf
assert mism == 0, f"{mism} rows where nmd_responsive != (adj.P.Val<0.05 & logFC>0)"
print(f"F2 CHECK PASS: ST6 nmd_responsive == (adj.P.Val<0.05 & logFC>0) on all rows "
      f"({sum(len(v) for v in call.values()):,} isoform x cell-type entries)")

# ---------------- gene-level short-read logFC (C1 control) ----------------
srg = defaultdict(dict)
for ct, code in SRC.items():
    f = glob.glob(os.path.join(B, "nmd_fig_data", f"nmd_mashr_dge_{code}_2026*.csv"))[0]
    with open(f, newline="", encoding="utf8") as fh:
        for r in csv.DictReader(fh):
            k = [c for c in r if "gene" in c.lower()][0]
            try:
                srg[ct][r[k].split(".")[0]] = (float(r["logFC"]), float(r["adj.P.Val"]))
            except (TypeError, ValueError, KeyError):
                pass

# ---------------- exon structures ----------------
ex, strand = defaultdict(list), {}
keep_tx = {r["isoform"] for v in rows.values() for r in v}
with gzip.open(GTF, "rt", encoding="utf8", errors="replace") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon" or 'transcript_id "' not in f[8]:
            continue
        tid = f[8].split('transcript_id "')[1].split('"')[0]
        if tid in keep_tx:
            ex[tid].append((int(f[3]), int(f[4]))); strand[tid] = f[6]
print(f"F6 CHECK: exon structures loaded for {len(ex)} of {len(keep_tx)} catalogued isoforms")

# ---------------- CPM (F7: comma-delimited, 38 cols, LAE excludes DD_ALI) ----------------
with open(CM, encoding="utf8") as fh:
    cols = fh.readline().rstrip("\n").split(",")[1:]
    meta = []
    for c in cols:
        p = c.split("_")
        arm = p[1] + ("_ALI" if len(p) > 3 and p[2] == "ALI" else "")
        meta.append((arm, "SMG1i" if c.endswith("Smg1i") else "DMSO"))
    keep = [i for i, (a, t) in enumerate(meta) if a in ("AT", "DD", "FB", "MV")]
    km = [meta[i] for i in keep]
    cnt, lib = {}, [0.0] * len(keep)
    for line in fh:
        f = line.rstrip("\n").split(",")
        v = [float(f[i + 1]) for i in keep]
        if f[0] in keep_tx:
            cnt[f[0]] = v
        for i, x in enumerate(v):
            lib[i] += x
assert len(keep) == 26, f"F7 FAIL: {len(keep)} sample columns kept, expected 26"
print(f"F7 CHECK PASS: 26 of {len(cols)} sample columns kept "
      f"(DD_ALI and DO excluded; LAE = non-ALI DD)")
IDX = {(a, t): [i for i, (x, y) in enumerate(km) if x == a and y == t]
       for a in ("AT", "DD", "FB", "MV") for t in ("DMSO", "SMG1i")}
ALL = {a: [i for i, (x, y) in enumerate(km) if x == a] for a in ("AT", "DD", "FB", "MV")}
mcpm = lambda tx, a, t: (sum(1e6 * cnt[tx][i] / lib[i] for i in IDX[(a, t)])
                         / len(IDX[(a, t)])) if tx in cnt else 0.0
raw = lambda tx, a: sum(cnt[tx][i] for i in ALL[a]) if tx in cnt else 0.0

# ---------------- reference protein, ORF status, geometry ----------------
def status(r, ref):
    if r["coding"] != "coding" or r["ORF_seq"] in ("", "NA"):
        return "non-coding"
    return "intact" if r["ORF_seq"].rstrip("*") == ref else "altered"

detail = []
print("\n" + "=" * 100)
for sym, (ensg, aa_exp, mane, strd) in GENES.items():
    fsm = [r for r in rows[sym] if r["structural_category"] == "full-splice_match"
           and r["coding"] == "coding" and r["ORF_seq"] not in ("", "NA")]
    c = Counter(r["ORF_seq"].rstrip("*") for r in fsm)
    ref, nref = c.most_common(1)[0]
    mrow = [r for r in rows[sym] if r["isoform"].split(".")[0] == mane]
    assert len(ref) == aa_exp, f"{sym}: reference {len(ref)} aa, UniProt says {aa_exp}"
    assert mrow and mrow[0]["ORF_seq"].rstrip("*") == ref, f"{sym}: MANE ORF != reference"

    tested = [r for r in rows[sym] if any(r["isoform"] in call[c0] for c0 in CT)]
    orfs = Counter(status(r, ref) for r in tested)
    print(f"\n### {sym}  reference {len(ref)} aa (UniProt {aa_exp} PASS; MANE {mane} PASS)")
    print(f"    catalogued {len(rows[sym])}, TESTED in ST6 {len(tested)} "
          f"-> {len(rows[sym]) - len(tested)} discovered but never tested")
    print(f"    ORF status across ALL {len(tested)} tested isoforms (called or not): "
          f"intact {orfs['intact']}, altered {orfs['altered']}, "
          f"non-coding {orfs['non-coding']}")
    if orfs['intact'] / len(tested) > 0.8:
        print(f"    *** F4 CAVEAT: {orfs['intact']}/{len(tested)} of TESTED isoforms carry "
              f"the reference ORF regardless of call, so 'intact among called' is")
        print(f"        near-vacuous for this gene and must not be read as a finding.")

    union = {r["isoform"] for r in tested
             for c0 in CT if r["isoform"] in call[c0] and call[c0][r["isoform"]]}
    print(f"\n{'cell type':<9} {'tested':>6} {'called':>6} {'intact':>7} {'altered':>7} "
          f"{'non-cod':>7} | {'wtd share intact':>16} {'gene logFC':>11}")
    for ct in CT:
        arm = ARM[ct]
        t = [r for r in tested if r["isoform"] in call[ct]]
        nmd = [r for r in t if call[ct][r["isoform"]]]
        st = Counter(status(r, ref) for r in nmd)
        num = sum(max(mcpm(r["isoform"], arm, "SMG1i") - mcpm(r["isoform"], arm, "DMSO"), 0)
                  for r in nmd if status(r, ref) == "intact")
        den = sum(max(mcpm(r["isoform"], arm, "SMG1i") - mcpm(r["isoform"], arm, "DMSO"), 0)
                  for r in nmd)
        gl = srg[ct].get(ensg, (float("nan"), float("nan")))
        print(f"{ct:<9} {len(t):>6} {len(nmd):>6} {st['intact']:>7} {st['altered']:>7} "
              f"{st['non-coding']:>7} | {(100*num/den if den else 0):>15.0f}% "
              f"{gl[0]:>+11.2f}")
    su = Counter(status(r, ref) for r in tested if r["isoform"] in union)
    print(f"{'UNION':<9} {len(tested):>6} {len(union):>6} {su['intact']:>7} "
          f"{su['altered']:>7} {su['non-coding']:>7}")

    # per-isoform detail incl. uncalled (C1 control) and flags
    for r in sorted(tested, key=lambda r: r["isoform"]):
        tx = r["isoform"]
        cts = [c0 for c0 in CT if tx in call[c0] and call[c0][tx]]
        lfs = {c0: logfc[c0].get(tx) for c0 in CT if tx in logfc[c0]}
        u5 = "" if r["CDS_start"] in ("NA", "") else int(r["CDS_start"]) - 1
        cls = dlast = ndn = ""
        if tx in ex and r["CDS_end"] not in ("NA", ""):
            exo = G.order_exons(ex[tx], strand[tx]); L = G.exon_lengths(exo)
            J = G.junction_positions(L); sf = G.sqanti_stop_first_base(int(r["CDS_end"]))
            gg = G.stop_geometry(sf, J, L); cls = G.classify(gg)
            dlast = "" if gg["d_last"] is None else gg["d_last"]
            ndn = sum(1 for j in J if j > sf + 2)
        detail.append([sym, tx, r["structural_category"], r["subcategory"],
                       status(r, ref), r["ORF_length"], u5, r["exons"], r["length"],
                       cls, dlast, ndn, r["predicted_NMD"],
                       min(raw(tx, ARM[c0]) for c0 in CT),
                       ";".join(cts) if cts else "NOT CALLED",
                       ";".join(f"{c0}{lfs[c0]:+.2f}" for c0 in CT if c0 in lfs)])

f = os.path.join(OUT, "r15b_v2_detail.csv")
with open(f, "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh)
    w.writerow(["gene", "isoform", "structural_category", "subcategory", "orf_status",
                "ORF_len_codons", "utr5_len", "exons", "tx_len", "stop_class", "d_last",
                "n_downstream_junc", "sqanti_predicted_NMD", "min_raw_reads_any_ct",
                "called_in", "logFC_all_cts"])
    w.writerows(detail)
print(f"\nwrote {f}  ({len(detail)} tested isoforms, called and uncalled)")
