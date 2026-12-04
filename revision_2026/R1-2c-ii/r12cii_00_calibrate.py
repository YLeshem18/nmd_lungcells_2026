# -*- coding: utf-8 -*-
"""Gate 0b: establish the coordinate convention linking leafcutter intron IDs to
introns derived from the isocall GTF.

leafcutter_cluster_regtools.py does  A = blockStart + Aoff ; B = blockEnd - Boff + 1
on BED12, which should make the intron ID (1-based end of left exon, 1-based start
of right exon). Relative to a NAIVE intron [exon_end+1, next_start-1] that is one
base outward at each end. We do not assume it -- we test four candidates and let
the data pick, as the plan requires.

Candidates, expressed from GTF exon coordinates (1-based inclusive):
  A  (exon_end,     next_start)      <- predicted winner
  B  (exon_end + 1, next_start - 1)  <- naive intron
  C  (exon_end + 1, next_start)
  D  (exon_end,     next_start - 1)
"""
import gzip, os, sys
from collections import defaultdict

B = os.environ.get("NMD_PROJ", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib")
GTF = os.path.join(B, "nmd_isocall_4ct.gtf.gz")

# ---- exons per transcript, with strand and gene ----
tx_ex = defaultdict(list)
tx_meta = {}
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        attr = f[8]
        tid = gid = None
        for kv in attr.split(";"):
            kv = kv.strip()
            if kv.startswith("transcript_id"):
                tid = kv.split('"')[1]
            elif kv.startswith("gene_id"):
                gid = kv.split('"')[1]
        if tid is None:
            continue
        tx_ex[tid].append((int(f[3]), int(f[4])))
        if tid not in tx_meta:
            tx_meta[tid] = (f[0], f[6], gid)
print(f"transcripts with exons: {len(tx_ex):,}")

# ---- derive introns under each candidate; keep tx membership for candidate A ----
cand = {k: set() for k in "ABCD"}
introns_A = defaultdict(set)      # (chr,start,end) -> set of tx
multi = 0
for tid, exs in tx_ex.items():
    if len(exs) < 2:
        continue
    multi += 1
    chrom, strand, gid = tx_meta[tid]
    exs.sort()                                    # GENOMIC order, not transcript order
    for (s1, e1), (s2, e2) in zip(exs, exs[1:]):
        cand["A"].add((chrom, e1, s2))
        cand["B"].add((chrom, e1 + 1, s2 - 1))
        cand["C"].add((chrom, e1 + 1, s2))
        cand["D"].add((chrom, e1, s2 - 1))
        introns_A[(chrom, e1, s2)].add(tid)
print(f"multi-exon transcripts: {multi:,}")
for k in "ABCD":
    print(f"  candidate {k}: {len(cand[k]):,} unique introns")

# ---- leafcutter introns ----
lc = defaultdict(set)   # ct -> set of (chr,start,end)
lc_strand = defaultdict(int)
with open(os.path.join(SP, "lc_introns.tsv"), encoding="utf8") as fh:
    for line in fh:
        ct, chrom, s, e, clu = line.rstrip("\n").split("\t")
        lc[ct].add((chrom, int(s), int(e)))
        lc_strand[clu.rsplit("_", 1)[1]] += 1
print("\nleafcutter strand tokens:", dict(lc_strand))

print("\n=== match rate of leafcutter intron IDs against each candidate ===")
best = {}
for ct in ("AT2", "DD", "FB", "MV"):
    L = lc[ct]
    row = {k: len(L & cand[k]) for k in "ABCD"}
    win = max(row, key=row.get)
    runner = sorted(row.values())[-2]
    best[ct] = win
    print(f"  {ct:4s} n={len(L):>7,} | " +
          " ".join(f"{k} {100*row[k]/len(L):5.1f}%" for k in "ABCD") +
          f" | winner {win}, beats runner-up {row[win]/max(1,runner):.0f}x")

assert len(set(best.values())) == 1, f"candidates disagree across cell types: {best}"
W = best["AT2"]
print(f"\nCONVENTION = candidate {W}")

# ---- minus-strand check: a reversal bug would be invisible in a plus-strand majority ----
print("\n=== same test restricted to minus-strand transcripts ===")
minus = set()
for tid, exs in tx_ex.items():
    if len(exs) < 2 or tx_meta[tid][1] != "-":
        continue
    chrom = tx_meta[tid][0]
    exs.sort()
    for (s1, e1), (s2, e2) in zip(exs, exs[1:]):
        minus.add((chrom, e1, s2) if W == "A" else
                  (chrom, e1 + 1, s2 - 1) if W == "B" else
                  (chrom, e1 + 1, s2) if W == "C" else (chrom, e1, s2 - 1))
for ct in ("AT2", "DD", "FB", "MV"):
    lcm = {x for x in lc[ct]}
    hit = len(lcm & minus)
    print(f"  {ct:4s} leafcutter introns matching a minus-strand isocall intron: {hit:,}")

# ---- write the mapping Step 3 needs ----
out = os.path.join(SP, "isocall_introns.tsv")
with open(out, "w", encoding="utf8") as fh:
    for (chrom, s, e), txs in introns_A.items():
        fh.write(f"{chrom}\t{s}\t{e}\t{len(txs)}\t{','.join(sorted(txs))}\n")
print(f"\nwrote {out} ({len(introns_A):,} introns, convention {W})")
