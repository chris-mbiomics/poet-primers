"""Tests for DNA/RNA hybrid and inosine duplex thermodynamics."""

from __future__ import annotations

import random

import pytest

from poet_primers.duplex import (
    INOSINE_NN,
    RNA_DNA,
    RNA_RNA,
    Hybrid,
    analyse_duplex,
    duplex_thermo,
    is_self_complementary,
    nearest_neighbour_sum,
    normalise,
)
from poet_primers.thermo import Conditions, thermodynamics

from .helpers import random_dna

ONE_MOLAR = Conditions(oligo_nm=100_000, monovalent_mm=1000, mg_mm=0, dntp_mm=0)


def test_dna_dna_matches_thermo() -> None:
    rng = random.Random(3)
    for _ in range(50):
        seq = random_dna(rng, rng.randint(12, 40))
        if is_self_complementary(seq, Hybrid.DNA_DNA):
            continue
        cond = Conditions(oligo_nm=rng.uniform(50, 1000), mg_mm=rng.uniform(0, 5))
        ours = duplex_thermo(seq, Hybrid.DNA_DNA, cond)
        ref = thermodynamics(seq, cond)
        assert ours.tm == pytest.approx(ref.tm)
        assert ours.dh == pytest.approx(ref.dh)
        assert ours.ds == pytest.approx(ref.ds)


def test_rna_rna_table_is_strand_symmetric() -> None:
    # A step and its reverse complement describe the same duplex.
    comp = str.maketrans("ACGU", "UGCA")
    for step, values in RNA_RNA.items():
        assert RNA_RNA[step.translate(comp)[::-1]] == values
    assert len(RNA_DNA) == 16


# Watkins & SantaLucia (2005) Table 1: predicted dH and dS at 1 M NaCl.
@pytest.mark.parametrize(
    ("seq", "partner", "dh", "ds"),
    [
        ("CGCIGAACIGGC", "C", -89.9, -243.7),
        ("CGAITCCAITCC", "C", -94.9, -264.3),
        ("CAAAIAAAG", "C", -61.5, -177.9),
        ("CGCIGAACIGGC", "A", -71.3, -190.6),
        ("GCAGIGTCG", "A", -67.9, -186.9),
    ],
)
def test_inosine_matches_published(seq: str, partner: str, dh: float, ds: float) -> None:
    got_dh, got_ds = nearest_neighbour_sum(seq, Hybrid.DNA_DNA, [partner] * seq.count("I"))
    assert got_dh == pytest.approx(dh, abs=0.05)
    assert got_ds == pytest.approx(ds, abs=1.0)  # published dS values are rounded


def test_inosine_table_covers_every_context() -> None:
    for a in "ACGT":
        for x in "ACGT":
            comp = a.translate(str.maketrans("ACGT", "TGCA"))
            assert f"{a}I/{comp}{x}" in INOSINE_NN
            assert f"{a}{x}/{comp}I" in INOSINE_NN


def test_inosine_stability_order() -> None:
    # I.C > I.A > I.T > I.G on average (Watkins & SantaLucia 2005).
    data = analyse_duplex("ATGCGTACGITAGCATGC", conditions=ONE_MOLAR)
    tms = {p.base: p.thermo.dg37 for p in data.partners}
    assert tms["C"] < tms["G"]
    assert data.thermo == data.partners[0].thermo
    assert data.target[9] == "C"


def test_inosine_combinations() -> None:
    data = analyse_duplex("ACGTIACGTIACGT", opposite="A")
    assert data.inosines == 2
    assert data.combinations == 16
    assert data.combination_tm is not None
    tms = [p.thermo.tm for p in data.partners]
    assert data.combination_tm.min <= min(tms) and data.combination_tm.max >= max(tms)


@pytest.mark.parametrize(
    ("seq", "hybrid", "message"),
    [
        ("", Hybrid.DNA_DNA, "Enter"),
        ("ACGTN", Hybrid.DNA_DNA, "Not a base"),
        ("ACGIAC", Hybrid.RNA_DNA, "only available for DNA/DNA"),
        ("IACGT", Hybrid.DNA_DNA, "internal"),
        ("ACIIGT", Hybrid.DNA_DNA, "Adjacent"),
    ],
)
def test_invalid(seq: str, hybrid: Hybrid, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        normalise(seq, hybrid)


def test_chemistry_and_target_strand() -> None:
    assert normalise("acgt u", Hybrid.RNA_DNA) == "ACGUU"
    assert normalise("ACGU", Hybrid.DNA_RNA) == "ACGT"
    data = analyse_duplex("AACG", Hybrid.DNA_RNA)
    assert data.target == "UUGC"


def test_hybrid_orientation() -> None:
    # rUU/dAA (-11.5) is not rAA/dTT (-7.8): a DNA oligo AA pairs with RNA UU.
    dna_oligo, _ = nearest_neighbour_sum("AA", Hybrid.DNA_RNA, ())
    rna_oligo, _ = nearest_neighbour_sum("AA", Hybrid.RNA_DNA, ())
    assert dna_oligo == pytest.approx(1.9 - 11.5)
    assert rna_oligo == pytest.approx(1.9 - 7.8)


def test_rna_rna_terminal_au() -> None:
    dh, ds = nearest_neighbour_sum("ACGU", Hybrid.RNA_RNA, ())
    # Self-complementary: init + 2 terminal AU + AC + CG + GU + symmetry.
    assert dh == pytest.approx(3.61 + 2 * 3.72 - 11.40 - 10.64 - 11.40)
    assert ds == pytest.approx(-1.5 + 2 * 10.5 - 29.5 - 26.7 - 29.5 - 1.4)


def test_self_complementary_uses_full_concentration() -> None:
    data = analyse_duplex("GCGCATGCGC", conditions=ONE_MOLAR)
    assert data.self_complementary
    point = min(data.curve, key=lambda p: abs(p.t - data.thermo.tm))
    assert point.fraction == pytest.approx(0.5, abs=0.05)


def test_dmso_and_curve() -> None:
    plain = analyse_duplex("ATGCGTACGTTAGCATGC")
    dmso = analyse_duplex("ATGCGTACGTTAGCATGC", dmso_percent=5)
    assert dmso.thermo.tm == pytest.approx(plain.thermo.tm - 3)
    for data in (plain, dmso):
        fractions = [p.fraction for p in data.curve]
        assert fractions == sorted(fractions, reverse=True)
        point = min(data.curve, key=lambda p: abs(p.t - data.thermo.tm))
        assert point.fraction == pytest.approx(0.5, abs=0.05)
