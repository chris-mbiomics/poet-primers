"""Tests for DNA/RNA hybrid and inosine duplex thermodynamics."""

from __future__ import annotations

import random

import pytest

from poet_primers import duplex
from poet_primers.duplex import (
    INOSINE_NN,
    RNA_DNA,
    RNA_DNA_100MM,
    RNA_INOSINE_NN,
    RNA_RNA,
    Hybrid,
    RnaDnaParams,
    analyse_duplex,
    duplex_thermo,
    is_self_complementary,
    nearest_neighbour_sum,
    normalise,
)
from poet_primers.thermo import Conditions, SaltCorrection, thermodynamics

from .helpers import random_dna

ONE_MOLAR = Conditions(oligo_nm=100_000, monovalent_mm=1000, mg_mm=0, dntp_mm=0)
BANERJEE = RnaDnaParams.BANERJEE_2020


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
    assert len(RNA_DNA) == len(RNA_DNA_100MM) == 16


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
        ("ACGIAC", Hybrid.RNA_DNA, "RNA/DNA hybrids"),
        ("ACGIAC", Hybrid.DNA_RNA, "RNA/DNA hybrids"),
        ("IACGT", Hybrid.DNA_DNA, "internal"),
        ("ACIIGT", Hybrid.DNA_DNA, "Adjacent"),
        ("ACIIGU", Hybrid.RNA_RNA, "Adjacent"),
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


def test_rna_rna_end_terms() -> None:
    # Zuber et al. (2022): self-complementary ACGU has A·U ends on C·G/G·C
    # penultimate pairs: init + AC + CG + GU + 2 x (AU end on CG) + symmetry.
    dh, ds = nearest_neighbour_sum("ACGU", Hybrid.RNA_RNA, ())
    assert dh == pytest.approx(4.66 - 11.98 - 9.61 - 11.98 + 2 * 3.17)
    assert ds == pytest.approx(1.78 - 31.37 - 23.46 - 31.37 + 2 * 8.79 - 1.38)
    # AAGC: A·U end on A·U at the 5' end, G·C at the 3' end (no end term).
    dh, ds = nearest_neighbour_sum("AAGC", Hybrid.RNA_RNA, ())
    assert dh == pytest.approx(4.66 - 7.44 - 9.34 - 16.52 + 4.36)
    assert ds == pytest.approx(1.78 - 20.98 - 23.66 - 42.13 + 13.35)


# Banerjee et al. (2020/2021 correction) Table 1: RNA strand, predicted
# dG37 and Tm in 100 mM NaCl at 8 uM total strand concentration.
@pytest.mark.parametrize(
    ("rna", "dg", "tm"),
    [
        ("GGUCGC", -6.5, 27.3),
        ("GCCGUGAG", -8.9, 41.1),
        ("AGGAUGACCG", -11.2, 49.2),
        ("GGGGAACAAGG", -14.1, 55.5),
        ("UAUCUUCCGAAU", -7.0, 32.9),
        ("UCACGUAGUCGUAU", -12.6, 50.6),
    ],
)
def test_banerjee_matches_published(rna: str, dg: float, tm: float) -> None:
    cond = Conditions(oligo_nm=8000, monovalent_mm=100, mg_mm=0, dntp_mm=0)
    data = analyse_duplex(rna, Hybrid.RNA_DNA, cond, rna_dna=BANERJEE)
    assert data.thermo.dg37 == pytest.approx(dg, abs=0.06)
    assert data.thermo.tm == pytest.approx(tm, abs=0.1)
    assert data.notes == ()
    # The same duplex from the DNA strand's side.
    dna = rna.replace("U", "T").translate(str.maketrans("ACGT", "TGCA"))[::-1]
    other = analyse_duplex(dna, Hybrid.DNA_RNA, cond, rna_dna=BANERJEE)
    assert other.thermo.tm == pytest.approx(data.thermo.tm)


def test_owczarzy_relative_to_reference_salt() -> None:
    # Owczarzy at 100 mM Na+ only is the identity for the 100 mM table, and
    # matches thermo for DNA/DNA.
    kw = {"oligo_nm": 8000, "monovalent_mm": 100, "mg_mm": 0, "dntp_mm": 0}
    owc = Conditions(salt_correction=SaltCorrection.OWCZARZY, **kw)
    plain = duplex_thermo("GGUCGC", Hybrid.RNA_DNA, Conditions(**kw), rna_dna=BANERJEE)
    assert duplex_thermo("GGUCGC", Hybrid.RNA_DNA, owc, rna_dna=BANERJEE).tm == pytest.approx(
        plain.tm
    )
    seq = "ATGCGTACGTTAGCATGC"
    pcr = Conditions(salt_correction=SaltCorrection.OWCZARZY)
    assert duplex_thermo(seq, Hybrid.DNA_DNA, pcr).tm == pytest.approx(thermodynamics(seq, pcr).tm)
    assert analyse_duplex(seq, conditions=pcr).salt_correction is SaltCorrection.OWCZARZY


def test_banerjee_salt_note() -> None:
    data = analyse_duplex("GGUCGCAAGU", Hybrid.RNA_DNA, ONE_MOLAR, rna_dna=BANERJEE)
    assert data.rna_dna_params is BANERJEE
    assert "100 mM" in data.notes[0]
    assert analyse_duplex("GGUCGCAAGU", Hybrid.RNA_DNA).rna_dna_params is not BANERJEE
    assert analyse_duplex("GGTCGCAAGT").rna_dna_params is None


# Wright et al. (2018) Table 1: predicted dH, dS and Tm (1 M NaCl, 0.1 mM)
# of RNA duplexes with an I·C pair, computed with the Xia et al. (1998)
# Watson-Crick parameters and a single terminal A·U penalty.
XIA_1998 = duplex._pairs("""
    AA -6.82 -19.0   UU -6.82 -19.0   AU -9.38 -26.7   UA -7.69 -20.5
    CA -10.44 -26.9  UG -10.44 -26.9  GU -11.40 -29.5  AC -11.40 -29.5
    CU -10.48 -27.1  AG -10.48 -27.1  GA -12.44 -32.5  UC -12.44 -32.5
    CG -10.64 -26.7  GC -14.88 -36.9  GG -13.39 -32.7  CC -13.39 -32.7
""")


@pytest.mark.parametrize(
    ("seq", "dh", "ds", "tm"),
    [
        ("GCAICGC", -72.1, -197.9, 56.0),
        ("GCUIAGC", -74.2, -210.2, 47.9),
        ("GCGCAI", -59.5, -163.1, 49.7),
        ("GCGCUI", -57.1, -157.6, 46.6),
        ("IAGCGC", -60.7, -168.3, 47.2),
    ],
)
def test_rna_inosine_matches_published(
    monkeypatch: pytest.MonkeyPatch, seq: str, dh: float, ds: float, tm: float
) -> None:
    monkeypatch.setattr(duplex, "RNA_RNA", XIA_1998)
    monkeypatch.setattr(duplex, "RNA_RNA_INIT", (3.61, -1.5))
    monkeypatch.setattr(duplex, "RNA_RNA_AU_END_ON_AU", (3.72, 10.5))
    monkeypatch.setattr(duplex, "RNA_RNA_AU_END_ON_CG", (3.72, 10.5))
    got = duplex_thermo(seq, Hybrid.RNA_RNA, ONE_MOLAR, ["C"])
    assert got.dh == pytest.approx(dh, abs=0.15)
    assert got.ds == pytest.approx(ds, abs=0.15)
    assert got.tm == pytest.approx(tm, abs=0.6)  # published values are rounded


def test_rna_inosine_partners() -> None:
    assert len(RNA_INOSINE_NN) == 8
    data = analyse_duplex("GCAICGC", Hybrid.RNA_RNA)
    assert [p.base for p in data.partners] == ["C"]
    assert data.target == "CGUCGCG"
    assert analyse_duplex("ICGCGC", Hybrid.RNA_RNA).inosines == 1  # terminal I·C is allowed
    with pytest.raises(ValueError, match="only exist for I·C"):
        analyse_duplex("GCAICGC", Hybrid.RNA_RNA, opposite="A")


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
