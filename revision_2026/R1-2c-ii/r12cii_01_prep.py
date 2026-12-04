# -*- coding: utf-8 -*-
"""R1-2c(ii) step 1: build the compact inputs the Explorer job needs.

The heavy long-read side (614,993-transcript GTF, Supplemental Table S6) lives
locally. The heavy short-read side (leafcutter) lives on Explorer. Rather than
ship a 42 MB GTF and a 128 MB intron->transcript map to the cluster, we collapse
the long-read side here into two small tables keyed on coordinates, and let the
job do only the leafcutter-side work.

Coordinate convention is candidate A, established by gate 0b:
  intron = (1-based end of left exon, 1-based start of right exon)
  Verified: 75-86% of leafcutter intron IDs match, other three candidates 0.0%.

Outputs
  intron_flags.tsv  chr start end gene_id n_tx n_tested  n_nmd_AT2 n_nmd_LAE n_nmd_FB n_nmd_MV
  gene_iso.tsv      gene_id ct n_iso_tested n_iso_nmd
  gene_spans.tsv    chr start end gene_id
"""
import csv, gzip, os, sys, importlib.util
from collections import defaultdict

B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib")
CT = ["AT2", "LAE", "FB", "MV"]
sv = lambda x: x.split(".")[0]

spec = importlib.util.spec_from_file_location("xlsx_read", os.path.join(SP, "xlsx_read.py"))
xr = importlib.util.module_from_spec(spec); spec.loader.exec_module(xr)

# ---------- S6: tested + NMD susceptible isoforms per cell type ----------
ST6 = os.path.join(B, "supplemental_tables", "Supplemental_Table_S6.xlsx")
tested = {c: set() for c in CT}
nmd = {c: set() for c in CT}
tx2gid = {}
for sh, _ in xr.sheets(ST6):
    if sh not in tested:
        continue
    rows = list(xr.rows(ST6, sh)); ix = {h: k for k, h in enumerate(rows[0])}
    nr_disagree = 0
    for r in rows[1:]:
        if len(r) <= max(ix.values()):
            continue
        tx = str(r[ix["txid"]])
        tx2gid[tx] = str(r[ix["gene_id"]])
        tested[sh].add(tx)
        try:
            lf = float(r[ix["logFC"]]); lfsr = float(r[ix["adj.P.Val"]])
        except (TypeError, ValueError):
            continue
        call = lfsr < 0.05 and lf > 0
        if call:
            nmd[sh].add(tx)
        # assert S6's own flag agrees with the rule, as the plan requires
        if "nmd_responsive" in ix:
            flag = str(r[ix["nmd_responsive"]]).strip().upper() in ("TRUE", "1")
            if flag != call:
                nr_disagree += 1
    print(f"{sh}: tested {len(tested[sh]):,} | NMD susceptible {len(nmd[sh]):,}"
          f" | nmd_responsive disagreements {nr_disagree}")
    assert nr_disagree == 0, f"{sh}: S6 nmd_responsive disagrees with lfsr<0.05 & logFC>0"

# ---------- GTF: transcript -> gene, and gene spans ----------
gene_span = {}
GTF = os.path.join(B, "nmd_isocall_4ct.gtf.gz")
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene":
            continue
        gid = None
        for kv in f[8].split(";"):
            kv = kv.strip()
            if kv.startswith("gene_id"):
                gid = kv.split('"')[1]; break
        if gid:
            gene_span[gid] = (f[0], int(f[3]), int(f[4]))
print(f"gene spans: {len(gene_span):,}")

with open(os.path.join(SP, "gene_spans.tsv"), "w", encoding="utf8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    for gid, (c, s, e) in sorted(gene_span.items()):
        w.writerow([c, s, e, gid])

# transcript -> gene straight from the GTF (S6 covers only the tested subset)
tx2gene_gtf = {}
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "transcript":
            continue
        tid = gid = None
        for kv in f[8].split(";"):
            kv = kv.strip()
            if kv.startswith("transcript_id"):
                tid = kv.split('"')[1]
            elif kv.startswith("gene_id"):
                gid = kv.split('"')[1]
        if tid and gid:
            tx2gene_gtf[tid] = gid
print(f"transcripts with a gene: {len(tx2gene_gtf):,}")

# ---------- collapse the intron -> transcript map into flags ----------
nrow = 0
with open(os.path.join(SP, "isocall_introns.tsv"), encoding="utf8") as fin, \
     open(os.path.join(SP, "intron_flags.tsv"), "w", encoding="utf8", newline="") as fout:
    w = csv.writer(fout, delimiter="\t")
    w.writerow(["chr", "start", "end", "gene_id", "n_tx", "n_tested"] +
               [f"n_nmd_{c}" for c in CT])
    for line in fin:
        chrom, s, e, ntx, txs = line.rstrip("\n").split("\t")
        tl = txs.split(",")
        genes = {tx2gene_gtf.get(t) for t in tl}
        genes.discard(None)
        gid = sorted(genes)[0] if len(genes) == 1 else ("|".join(sorted(genes)) if genes else "NA")
        w.writerow([chrom, s, e, gid, len(tl),
                    sum(1 for t in tl if t in tx2gid)] +
                   [sum(1 for t in tl if t in nmd[c]) for c in CT])
        nrow += 1
print(f"intron_flags.tsv: {nrow:,} introns")

# ---------- gene-level isoform counts per cell type ----------
with open(os.path.join(SP, "gene_iso.tsv"), "w", encoding="utf8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["gene_id", "ct", "n_iso_tested", "n_iso_nmd"])
    for c in CT:
        per = defaultdict(lambda: [0, 0])
        for tx in tested[c]:
            g = sv(tx2gid.get(tx, "NA"))
            per[g][0] += 1
            if tx in nmd[c]:
                per[g][1] += 1
        for g, (a, b) in sorted(per.items()):
            w.writerow([g, c, a, b])
        print(f"  {c}: {len(per):,} genes with a tested isoform, "
              f"{sum(1 for v in per.values() if v[1] > 0):,} with an NMD susceptible one")
print("\ndone")
