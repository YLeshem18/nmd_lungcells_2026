"""Hand-computed cases for nmd_ejc_geometry. Run: python test_ejc_geometry.py  (or pytest).

Each case is a trap that has bitten, or would silently bite, a 50-nt-rule analysis.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nmd_ejc_geometry import (order_exons, exon_lengths, junction_positions, lengths_from_junctions,
                              genomic_to_tx, stop_geometry, stop_codon_at)

# + strand, exons 100 / 50 / 200 nt: junctions at 99 and 149 (last base of each upstream exon)
L3 = [100, 50, 200]
J3 = junction_positions(L3)


def test_junction_convention():
    assert J3 == [99, 149]
    # Pete's documented minus-strand example (v10_transcript_structure README)
    assert junction_positions([1017, 100, 34, 77, 96, 69, 115, 2494]) == [1016, 1116, 1150, 1227, 1323, 1392, 1507]
    assert junction_positions([500]) == []
    for L in ([100, 50, 200], [1017, 100, 34, 77, 96, 69, 115, 2494], [7]):
        assert lengths_from_junctions(junction_positions(L), sum(L)) == L


def test_nearest_vs_last_trap():
    """THE mistake: stop 1 nt before an internal junction, another exon downstream."""
    g = stop_geometry(96, J3, L3)
    assert (g["d_nearest"], g["d_last"], g["n_down"]) == (1, 51, 2)
    assert g["cls"] == "premature"                 # by the LAST junction: a PTC
    assert g["d_nearest"] <= 50                     # a nearest-based rule would wrongly call it immune


def test_junction_at_stop_last_base_is_not_downstream():
    g = stop_geometry(97, J3, L3)                  # stop 97-99; J=99 is the stop's own last base
    assert g["n_down"] == 1 and g["d_last"] == 50 and g["d_nearest"] == 50
    assert g["cls"] == "within_50"


def test_stop_codon_spanning_a_junction():
    g = stop_geometry(98, J3, L3)                  # bases 98, 99 | 100: last base in exon 2
    assert g["n_down"] == 1 and g["d_last"] == 49
    assert g["stop_exon_index"] == 1 and g["stop_exon_len"] == 50
    assert g["cls"] == "within_50"
    # v9's loader compared against the FIRST base (98): J=99 would count as downstream there.


def test_last_exon_has_no_downstream_junction():
    g = stop_geometry(200, J3, L3)
    assert g["n_down"] == 0 and g["d_last"] is None and g["d_nearest"] is None
    assert g["cls"] == "last_exon"
    g1 = stop_geometry(100, [], [500])             # single-exon transcript
    assert g1["cls"] == "last_exon"


def test_50_vs_51_boundary_single_downstream_junction():
    L = [300, 200]; J = junction_positions(L)      # J = [299]
    assert stop_geometry(247, J, L)["d_last"] == 50 and stop_geometry(247, J, L)["cls"] == "within_50"
    assert stop_geometry(246, J, L)["d_last"] == 51 and stop_geometry(246, J, L)["cls"] == "premature"
    assert stop_geometry(242, J, L)["within_55"] and not stop_geometry(241, J, L)["within_55"]


def test_long_exon_and_start_proximal_and_precedence():
    L = [600, 100]; J = junction_positions(L)
    assert stop_geometry(100, J, L)["cls"] == "long_exon"                    # stop exon 600 > 407
    assert stop_geometry(10, J3, L3, aug_first=0)["cls"] == "start_proximal"  # 10 < 150 nt from AUG
    assert stop_geometry(10, J3, L3)["cls"] == "premature"                   # AUG unknown: rule not applied
    assert not stop_geometry(10, J3, L3)["start_proximal_applied"]
    assert stop_geometry(97, J3, L3, aug_first=0)["cls"] == "within_50"      # within_50 outranks start_proximal


def test_minus_strand_ordering_and_coordinates():
    genomic = [(1000, 1009), (2000, 2019), (3000, 3029)]                    # 10, 20, 30 nt
    o = order_exons(genomic, "-")
    L = exon_lengths(o)
    assert L == [30, 20, 10]                                                 # 5'->3' = descending start
    assert junction_positions(L) == [29, 49]                                 # NOT [9, 29] (the silent bug)
    assert [genomic_to_tx(g, o, "-") for g in (3029, 3000, 2019, 2000, 1009, 1000)] == [0, 29, 30, 49, 50, 59]
    assert genomic_to_tx(2500, o, "-") is None                               # intronic
    s = genomic_to_tx(2012, o, "-")                                          # stop codon 2012..2010
    assert (s, genomic_to_tx(2010, o, "-")) == (37, 39)
    g = stop_geometry(s, junction_positions(L), L)
    assert g["d_last"] == 10 and g["cls"] == "within_50"


def test_stop_codon_readout():
    assert stop_codon_at("NNNtagNN", 3) == "TAG"


def test_unterminated_frame():
    g = stop_geometry(350, J3, L3)                 # stop at the transcript end (350 nt): no stop
    assert g["cls"] == "unterminated" and g["d_last"] is None and g["n_down"] == 0


def test_sqanti_stop_is_cds_end_minus_3_on_both_strands():
    """SQANTI CDS_end is a 1-based TRANSCRIPT coordinate including the stop; strand never enters.
    (Taking CDS_genomic_start as the minus-strand stop picks the START codon: the 2026-09-29 bug.)"""
    from nmd_ejc_geometry import sqanti_stop_first_base
    seq = "CC" + "ATG" + "AAA" * 3 + "TGA" + "GG"  # CDS_start=3, CDS_end=17 (1-based)
    s = sqanti_stop_first_base(17)
    assert s == 14 and stop_codon_at(seq, s) == "TGA"


if __name__ == "__main__":
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn(); print("PASS", name)
            except AssertionError as e:
                fails += 1; print("FAIL", name, e)
    print(f"\n{'ALL PASS' if not fails else f'{fails} FAILED'}")
    sys.exit(1 if fails else 0)
