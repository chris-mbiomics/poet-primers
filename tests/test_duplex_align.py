"""Tests for aligning an oligo to an edited binding strand (Duplex Tm tab)."""

from __future__ import annotations

import pytest

from poet_primers.duplex import Hybrid, RnaDnaParams, analyse_duplex, complement_strand
from poet_primers.duplex_align import MAX_BINDING_STRAND, align_binding_strand
from poet_primers.thermo import Conditions

SEQ = "ATGCGTACGTTAGCATGC"
REVCOMP = "GCATGCTAACGTACGCAT"
PERFECT = "-" + complement_strand(SEQ, Hybrid.DNA_DNA) + "-"


def align(strand: str, oligo: str = SEQ, hybrid: Hybrid = Hybrid.DNA_DNA, **kw: object) -> str:
    return align_binding_strand(oligo, strand, hybrid, Conditions(), **kw)  # type: ignore[arg-type]


def test_reverse_complement_is_the_perfect_site() -> None:
    assert align(REVCOMP) == PERFECT
    assert align(REVCOMP.lower()) == PERFECT


@pytest.mark.parametrize(
    ("strand", "site"),
    [
        # One base missing from the strand: the facing oligo base bulges.
        (REVCOMP[:8] + REVCOMP[9:], "-TACGCATGCA-TCGTACG-"),
        # Two adjacent bases missing: one two-base bulge, not two single ones.
        (REVCOMP[:8] + REVCOMP[10:], "-TACGCATG--ATCGTACG-"),
        # Extra bases in the strand: a bulge in the target (lower case).
        (REVCOMP[:9] + "A" + REVCOMP[9:], "-TACGCATGCAaATCGTACG-"),
        (REVCOMP[:9] + "GAT" + REVCOMP[9:], "-TACGCATGCtagAATCGTACG-"),
        # A substitution: a mismatch.
        (REVCOMP[:9] + "G" + REVCOMP[10:], "-TACGCATGGAATCGTACG-"),
        # Flanking target sequence: a dangling base at each end.
        ("GGGAAATTT" + REVCOMP + "CCCTTTAAA", "CTACGCATGCAATCGTACGT"),
        # A shorter strand leaves the oligo's ends unpaired.
        (REVCOMP[3:-3], "----GCATGCAATCGT----"),
        # A mismatch opposite the oligo's 3' end stays a terminal mismatch.
        ("A" + REVCOMP[1:], "-TACGCATGCAATCGTACA-"),
    ],
)
def test_alignments(strand: str, site: str) -> None:
    assert align(strand) == site
    analyse_duplex(SEQ, target=site)  # computable


def test_rna_and_hybrids() -> None:
    rna = "GGUCGCAAGUCC"
    revcomp = "GGACUUGCGACC"
    assert align(revcomp, rna, Hybrid.RNA_RNA) == "-CCAGCGUUCAGG-"
    # G·U wobble instead of G·C at oligo position 5.
    assert align(revcomp[:7] + "U" + revcomp[8:], rna, Hybrid.RNA_RNA) == "-CCAGUGUUCAGG-"
    assert (
        align("GGACTTGCGACC", rna, Hybrid.RNA_DNA, params=RnaDnaParams.SUGIMOTO_1995)
        == "-CCAGCGTTCAGG-"
    )


def test_invalid_strands() -> None:
    with pytest.raises(ValueError, match="Not a binding-strand base"):
        align("ACGTN")
    with pytest.raises(ValueError, match="too long"):
        align("A" * (MAX_BINDING_STRAND + 1))
    with pytest.raises(ValueError, match="no stretch"):
        align("AAAAAAAA", "CCCCCCCC")
