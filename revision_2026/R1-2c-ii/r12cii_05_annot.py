# -*- coding: utf-8 -*-
"""Classify each isocall intron as ANNOTATED or NOVEL-ONLY.

Why this matters. The plan review warned that the within-cluster CMH may be
partly measuring inclusion-versus-skipping rather than NMD biology: in a cassette
cluster the gaining junction is typically the NOVEL inclusion junction (the poison
exon) while the losing junction is the ANNOTATED skipping junction, and annotated
reference isoforms are almost never NMD susceptible. If so, part of the 2.4-6.1x
CMH odds ratio is structural, not biological. Stratifying by annotation status
separates the two.

Definition used: an intron is ANNOTATED if it appears in at least one reference
transcript (an ENST... id) in the isocall catalogue, and NOVEL-ONLY if every
transcript carrying it is a novel model (ids like ENSG00000128272.20.novel1).
"""
import os

SP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib")

nref_tot = nnov_tot = 0
with open(os.path.join(SP, "isocall_introns.tsv"), encoding="utf8") as fin, \
     open(os.path.join(SP, "intron_annot.tsv"), "w", encoding="utf8", newline="") as fout:
    fout.write("chr\tstart\tend\tn_ref\tn_novel\n")
    for line in fin:
        chrom, s, e, ntx, txs = line.rstrip("\n").split("\t")
        ref = nov = 0
        for t in txs.split(","):
            if t.startswith("ENST"):
                ref += 1
            else:
                nov += 1
        fout.write(f"{chrom}\t{s}\t{e}\t{ref}\t{nov}\n")
        nref_tot += (ref > 0)
        nnov_tot += (ref == 0)
print(f"introns annotated (in >=1 ENST transcript): {nref_tot:,}")
print(f"introns novel-only:                        {nnov_tot:,}")
print(f"wrote {os.path.join(SP, 'intron_annot.tsv')}")
