"""Canonical stop / exon-junction geometry for the NMD 50-nt rule. The ONE place it is computed.

Every analysis that bins by stop-to-junction distance, calls a stop "last exon", "within 50 nt",
"long exon" or "premature", or counts downstream junctions must import from here, and must pass
`test_ejc_geometry.py` plus the real-data invariants in `check_real_data()`.

Conventions, matching v10 exactly (model_v10.py `junction_features`; v10_transcript_structure
README; docs/PLAN_INTERPRETABILITY_V10_2026-09-27.md "Stop classes"):

  * Transcript coordinates are ZERO-BASED and 5'->3'. On the minus strand, 5'->3' exon order is
    DESCENDING genomic start. Taken the wrong way round, tx_length stays right and every junction
    moves, so nothing looks broken.
  * A junction position J is the zero-based index of the LAST BASE OF THE UPSTREAM EXON:
    J_k = cumsum(exon_lengths_5to3)[k] - 1 for k = 0 .. n_exons-2.
  * A stop is given by its FIRST base s; its last base is s + 2.
  * A junction is downstream of the stop iff J > s + 2. A junction inside the stop codon is not
    downstream. (v9's loader tested against the FIRST base; v9 and v10 junction counts differ.)
  * d_last    = J_final - (s + 2), defined only when the final junction is downstream.
  * d_nearest = min(J > s + 2) - (s + 2).
  * THE 50-NT RULE USES d_last, NEVER d_nearest. A stop 1 nt before an internal junction with
    more exons downstream has d_nearest = 1 but can have d_last in the hundreds: it is a PTC.
  * A stop in the LAST exon has no downstream EJC under ANY metric. EJCs mark junctions (one per
    junction, ~20-24 nt upstream of it); the final junction's EJC sits on the penultimate exon,
    upstream of a last-exon stop, and is displaced by the ribosome. Such stops are their own
    class, never a distance of 0 or -1 inside a distance bin.

SQANTI's ORF coordinates (classification.txt):
  * Use CDS_end (1-based TRANSCRIPT coordinate, includes the stop codon): stop first base = CDS_end - 3.
  * NEVER take the stop from CDS_genomic_start/end by strand. They are strand-aware: on the minus
    strand CDS_genomic_start > CDS_genomic_end and CDS_genomic_start is the START codon. A pipeline that
    used it as the minus-strand stop (2026-09-29) was wrong for 97% of minus-strand isoforms.
  * SQANTI's shortest ORF is 270 nt, so start_proximal never fires on SQANTI ORFs; it can for model
    candidates (every AUG).

Stop classes (NMDetective rules, Lindeboom et al. 2019 Nat Genet 51:1645), first match wins:
  unterminated   the frame has no stop in the transcript (stop first base >= transcript length)
  last_exon      no junction downstream of the stop
  within_50      d_last <= 50                     (within_55 is reported beside it)
  start_proximal stop first base - AUG first base < 150
  long_exon      the exon holding the stop's LAST base is > 407 nt
  premature      otherwise: the EJC-dependent NMD-triggering class
"""
import numpy as np

STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
RULE_NT = 50
RULE_NT_ALT = 55
START_PROXIMAL_NT = 150
LONG_EXON_NT = 407
CLASSES = ("unterminated", "last_exon", "within_50", "start_proximal", "long_exon", "premature")


def sqanti_stop_first_base(cds_end_1based):
    """Zero-based first base of the stop codon from SQANTI's CDS_end (transcript coords, incl. stop)."""
    return int(cds_end_1based) - 3


def order_exons(exons, strand):
    """Genomic (start, end) 1-based inclusive exons -> 5'->3' transcript order."""
    ex = sorted(exons)
    return ex if strand == "+" else ex[::-1]


def exon_lengths(exons_5to3):
    return [e - s + 1 for s, e in exons_5to3]


def junction_positions(lengths):
    """Zero-based index of the last base of every upstream exon (v10 convention)."""
    if len(lengths) < 2:
        return []
    return (np.cumsum(lengths)[:-1] - 1).astype(int).tolist()


def lengths_from_junctions(junctions, tx_length):
    """Inverse of junction_positions, given the transcript length."""
    b = [-1] + list(junctions) + [tx_length - 1]
    return [b[i + 1] - b[i] for i in range(len(b) - 1)]


def genomic_to_tx(g, exons_5to3, strand):
    """Zero-based transcript index of 1-based genomic position g; None if g is intronic/outside."""
    off = 0
    for s, e in exons_5to3:
        if s <= g <= e:
            return off + ((g - s) if strand == "+" else (e - g))
        off += e - s + 1
    return None


def exon_index_of(pos, lengths):
    """Which exon (0-based, 5'->3') holds zero-based transcript position pos."""
    c = 0
    for i, L in enumerate(lengths):
        if pos < c + L:
            return i
        c += L
    return None


def stop_geometry(stop_first, junctions, lengths, aug_first=None):
    """All 50-nt-rule quantities for one stop. stop_first / aug_first are zero-based first bases.

    If aug_first is None the start-proximal rule cannot be applied; the class is then assigned as if
    it did not fire, and `start_proximal_applied` is False so a report can say so. A stop at or past
    the transcript end (the frame never terminates) is class `unterminated` with no distances.
    """
    if stop_first >= sum(lengths):
        return dict(stop_first=int(stop_first), stop_last=None, n_down=0, d_last=None, d_nearest=None,
                    stop_exon_len=None, stop_exon_index=None, n_exons=len(lengths),
                    start_proximal_applied=aug_first is not None, cls="unterminated", within_55=False)
    s_last = stop_first + 2
    J = np.asarray(junctions, dtype=np.int64)
    down = J[J > s_last]
    n_down = int(down.size)
    if n_down:
        assert down.max() == J[-1], "final junction must be the farthest downstream junction"
        d_last = int(J[-1] - s_last)
        d_nearest = int(down.min() - s_last)
    else:
        d_last = d_nearest = None
    ei = exon_index_of(s_last, lengths)
    stop_exon_len = lengths[ei] if ei is not None else None
    g = dict(stop_first=int(stop_first), stop_last=int(s_last), n_down=n_down,
             d_last=d_last, d_nearest=d_nearest, stop_exon_len=stop_exon_len,
             stop_exon_index=ei, n_exons=len(lengths),
             start_proximal_applied=aug_first is not None)
    g["cls"] = classify(g, aug_first)
    g["within_55"] = bool(n_down and d_last <= RULE_NT_ALT)
    return g


def classify(g, aug_first=None):
    if g["n_down"] == 0:
        return "last_exon"
    if g["d_last"] <= RULE_NT:
        return "within_50"
    if aug_first is not None and g["stop_first"] - aug_first < START_PROXIMAL_NT:
        return "start_proximal"
    if g["stop_exon_len"] is not None and g["stop_exon_len"] > LONG_EXON_NT:
        return "long_exon"
    return "premature"


def stop_codon_at(seq, stop_first):
    """The three bases the geometry calls the stop codon (for the identity check)."""
    return seq[stop_first:stop_first + 3].upper().replace("U", "T")
