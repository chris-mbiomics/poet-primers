"""Tests for duplex Tm (Biopython nearest-neighbour), binding sites and inosine."""

from __future__ import annotations

import random

import pytest
from Bio.SeqUtils import MeltingTemp

from poet_primers.duplex import (
    RNA_DNA_100MM,
    RNA_DNA_XIANG_MISMATCH,
    RNA_DNA_XIANG_NN,
    RNA_INOSINE_NN,
    TANAKA_BULGE,
    XIANG_NOTE,
    BindingSiteError,
    DnaParams,
    Hybrid,
    PairKind,
    RnaDnaParams,
    RnaParams,
    analyse_duplex,
    bulge_dg37,
    complement_strand,
    duplex_thermo,
    internal_loop_dg37,
    is_self_complementary,
    normalise,
    parse_target,
)
from poet_primers.thermo import Conditions, SaltCorrection, thermodynamics

from .helpers import random_dna

ONE_MOLAR = Conditions(oligo_nm=100_000, monovalent_mm=1000, mg_mm=0, dntp_mm=0)
BANERJEE = RnaDnaParams.BANERJEE_2020
XIANG = RnaDnaParams.XIANG_2022
SEQ = "ATGCGTACGTTAGCATGC"


def site(oligo: str, hybrid: Hybrid = Hybrid.DNA_DNA, **changes: str) -> str:
    """Perfect binding site (len + 2) with ``changes`` as {"p<column>": base}."""
    target = list("-" + complement_strand(oligo, hybrid) + "-")
    for key, base in changes.items():
        target[int(key[1:])] = base
    return "".join(target)


@pytest.mark.parametrize("salt", list(SaltCorrection))
def test_dna_dna_matches_thermo(salt: SaltCorrection) -> None:
    # Biopython's DNA_NN3 is SantaLucia (1998), the table thermo uses.
    rng = random.Random(3)
    for _ in range(40):
        seq = random_dna(rng, rng.randint(12, 40))
        if is_self_complementary(seq, Hybrid.DNA_DNA):
            continue
        cond = Conditions(
            oligo_nm=rng.uniform(50, 1000), mg_mm=rng.uniform(0, 5), salt_correction=salt
        )
        ours = duplex_thermo(seq, Hybrid.DNA_DNA, cond)
        ref = thermodynamics(seq, cond)
        assert ours.tm == pytest.approx(ref.tm)
        assert ours.dh == pytest.approx(ref.dh)
        assert ours.ds == pytest.approx(ref.ds)


@pytest.mark.parametrize(
    ("target", "hybrid", "params", "saltcorr"),
    [
        ("", Hybrid.DNA_DNA, DnaParams.SANTALUCIA_2004, 5),
        ("-TACGCATGCTATCGTACG-", Hybrid.DNA_DNA, DnaParams.SANTALUCIA_1998, 7),  # internal mismatch
        ("ATACGCATGCAATCGTACGC", Hybrid.DNA_DNA, DnaParams.SANTALUCIA_1998, 5),  # dangling ends
        ("-AACGCATGCAATCGTACG-", Hybrid.DNA_DNA, DnaParams.SANTALUCIA_1998, 5),  # terminal mismatch
        ("-TGTGCATGCAATCGTACG-", Hybrid.DNA_DNA, DnaParams.SANTALUCIA_1998, 7),  # T·G/G·T tandem
        ("", Hybrid.RNA_RNA, RnaParams.XIA_1998, 5),
        ("-UACGCAUGCAAUCGUACG-", Hybrid.RNA_RNA, RnaParams.CHEN_2012, 7),
    ],
)
def test_matches_biopython(target: str, hybrid: Hybrid, params: object, saltcorr: int) -> None:
    salt = SaltCorrection.VON_AHSEN if saltcorr == 5 else SaltCorrection.OWCZARZY
    cond = Conditions(oligo_nm=400, mg_mm=2, dntp_mm=0.8, salt_correction=salt)
    oligo = normalise(SEQ, hybrid)
    data = analyse_duplex(SEQ, hybrid, cond, params=params, target=target)  # type: ignore[arg-type]
    c_seq = data.target.strip("-").replace("U", "T")
    tables = {
        DnaParams.SANTALUCIA_1998: MeltingTemp.DNA_NN3,
        DnaParams.SANTALUCIA_2004: MeltingTemp.DNA_NN4,
        RnaParams.XIA_1998: MeltingTemp.RNA_NN2,
        RnaParams.CHEN_2012: MeltingTemp.RNA_NN3,
    }
    extra = {"de_table": MeltingTemp.RNA_DE1} if hybrid is Hybrid.RNA_RNA else {}
    expected = MeltingTemp.Tm_NN(
        oligo,
        c_seq=c_seq,
        shift=1 if data.target[0] != "-" else 0,
        nn_table=tables[params],  # type: ignore[index]
        dnac1=200,
        dnac2=200,
        Na=50,
        Mg=2,
        dNTPs=0.8,
        saltcorr=saltcorr,
        **extra,
    )
    assert data.thermo.tm == pytest.approx(expected)


def test_mismatch_lowers_tm_and_reports_pairs() -> None:
    data = analyse_duplex(SEQ, target=site(SEQ, p9="T"))  # G·T at oligo position 9
    assert data.pairs[8] is PairKind.MISMATCH and data.mismatches == 1
    assert data.perfect is not None and data.thermo.tm < data.perfect.tm - 3
    assert len(data.perfect_curve) == len(data.curve)
    assert data.curve[0].t == data.perfect_curve[0].t
    assert "single-pair" in data.notes[0]
    assert analyse_duplex(SEQ).perfect is None and analyse_duplex(SEQ).perfect_curve == ()


def test_dangling_and_unpaired_ends() -> None:
    perfect = analyse_duplex(SEQ).thermo.tm
    dangling = analyse_duplex(SEQ, target=site(SEQ, p0="G", p19="C"))
    assert dangling.thermo.tm > perfect  # dangling bases stack on the duplex
    assert dangling.pairs == (PairKind.MATCH,) * len(SEQ)
    tail = analyse_duplex(SEQ, target=site(SEQ, p1="-", p2="-"))
    assert tail.pairs[:3] == (PairKind.UNPAIRED, PairKind.UNPAIRED, PairKind.MATCH)
    assert tail.thermo.tm < perfect


def test_short_target_is_padded() -> None:
    target = complement_strand(SEQ, Hybrid.DNA_DNA)
    assert parse_target(target, SEQ, Hybrid.DNA_DNA) == f"-{target}-"
    assert parse_target(target.replace("T", "U"), SEQ, Hybrid.DNA_RNA) == f"-{target}-".replace(
        "T", "U"
    )


@pytest.mark.parametrize(
    ("target", "message"),
    [
        ("ACGT", "needs 18 bases"),
        ("-aTACGCATGCAATCGTACG-", "inside the duplex"),  # before the 5' end
        ("-TACGCATGCAATCGTACGa-", "inside the duplex"),  # past the 3' end
        ("-" * 17 + "G", "At least 2"),
        ("G--CGCATGCAATCGTACG-", "dangling target base needs"),
        ("-TACGCATGCNATCGTACG-", "Not a target base"),
        ("-CCCGCATGCAATCGTACG-", "only between two Watson-Crick pairs"),  # tandem at an end
    ],
)
def test_bad_binding_site(target: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        analyse_duplex(SEQ, target=target)


def test_binding_site_error_names_columns() -> None:
    # Adjacent A·C and T·C mismatches at the oligo's 5' end (columns 1, 2).
    with pytest.raises(BindingSiteError) as info:
        analyse_duplex(SEQ, target=site(SEQ, p1="C", p2="C"))
    assert info.value.columns == (1, 2)
    rna = "GGUCGCAAGUCC"
    with pytest.raises(BindingSiteError) as info:
        analyse_duplex(rna, Hybrid.RNA_DNA, target=site(rna, Hybrid.RNA_DNA, p0="A", p3="C"))
    assert info.value.columns == (0, 3)


def _step(top: str, bottom: str) -> tuple[float, float]:
    """Nearest-neighbour step as Tm_NN looks it up (mismatch table first)."""
    key = f"{top}/{bottom}"
    for table in (MeltingTemp.DNA_IMM1, MeltingTemp.DNA_NN3):
        for k in (key, key[::-1]):
            if k in table:
                return table[k]
    raise KeyError(key)


@pytest.mark.parametrize(
    ("oligo", "changes", "loop"),
    [
        (SEQ, {"p10": "T", "p11": "T"}, (9, 10)),  # T·T, T·T: no tandem parameters
        (SEQ, {"p9": "T", "p10": "T", "p11": "T"}, (8, 10)),  # three mismatches
        ("ACGATGGGACTGCA", {"p6": "T", "p7": "T", "p8": "T"}, (5, 7)),  # G·T run, steps measured
    ],
)
def test_internal_loop(oligo: str, changes: dict[str, str], loop: tuple[int, int]) -> None:
    # At 1 M Na+ the salt term vanishes, so the change from the perfect duplex is
    # the closing single-mismatch steps and loop initiation minus the replaced steps.
    first, last = loop
    target = site(oligo, **changes)
    perfect = site(oligo)
    data = analyse_duplex(oligo, conditions=ONE_MOLAR, target=target)
    assert data.perfect is not None
    loop_steps = (first - 1, last)  # closing pair -> first mismatch, last mismatch -> closing pair
    dh = sum(_step(oligo[i : i + 2], target[i + 1 : i + 3])[0] for i in loop_steps)
    ds = sum(_step(oligo[i : i + 2], target[i + 1 : i + 3])[1] for i in loop_steps)
    ds -= 1000 * internal_loop_dg37(2 * (last - first + 1)) / 310.15
    for i in range(first - 1, last + 1):
        dh -= _step(oligo[i : i + 2], perfect[i + 1 : i + 3])[0]
        ds -= _step(oligo[i : i + 2], perfect[i + 1 : i + 3])[1]
    assert data.thermo.dh - data.perfect.dh == pytest.approx(dh)
    assert data.thermo.ds - data.perfect.ds == pytest.approx(ds)
    assert f"Positions {first + 1}–{last + 1}: adjacent mismatches" in data.notes[1]  # noqa: RUF001
    assert "rough estimate" in data.notes[1]


def test_measured_tandem_is_not_a_loop() -> None:
    data = analyse_duplex(SEQ, target=site(SEQ, p2="G", p3="T"))  # T·G then G·T
    assert data.mismatches == 2
    assert not any("internal loop" in note for note in data.notes)


def test_internal_loop_initiation() -> None:
    assert internal_loop_dg37(4) == 3.6
    assert internal_loop_dg37(6) == 4.4
    assert 5.9 < internal_loop_dg37(22) < 6.3  # extrapolated from 20
    assert internal_loop_dg37(40) > 6.6  # past the table


def test_rna_wobble_and_mismatches() -> None:
    rna = "GGUCGCAAGUCC"
    data = analyse_duplex(rna, Hybrid.RNA_RNA, target=site(rna, Hybrid.RNA_RNA, p2="U"))
    assert data.pairs[1] is PairKind.WOBBLE and data.mismatches == 0
    assert data.perfect is not None and data.thermo.tm < data.perfect.tm
    with pytest.raises(ValueError, match="No Xia 1998 parameters"):
        analyse_duplex(
            rna, Hybrid.RNA_RNA, params=RnaParams.XIA_1998, target=site(rna, Hybrid.RNA_RNA, p2="U")
        )
    with pytest.raises(ValueError, match="G·U wobble"):
        analyse_duplex(rna, Hybrid.RNA_RNA, target=site(rna, Hybrid.RNA_RNA, p4="A"))


def test_hybrids_only_take_perfect_sites() -> None:
    rna = "GGUCGCAAGUCC"
    with pytest.raises(ValueError, match="Watson-Crick pairs"):
        analyse_duplex(rna, Hybrid.RNA_DNA, target=site(rna, Hybrid.RNA_DNA, p3="C"))
    with pytest.raises(ValueError, match="Watson-Crick pairs"):
        analyse_duplex(rna, Hybrid.RNA_DNA, target=site(rna, Hybrid.RNA_DNA, p0="A"))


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
    got = analyse_duplex(seq, conditions=ONE_MOLAR, opposite=partner).thermo
    assert got.dh == pytest.approx(dh, abs=0.05)
    # Published dS are rounded; the salt term is zero at 1 M.
    assert got.ds == pytest.approx(ds, abs=1.0)


def test_inosine_stability_order() -> None:
    # I.C > I.A > I.T > I.G on average (Watkins & SantaLucia 2005).
    data = analyse_duplex("ATGCGTACGITAGCATGC", conditions=ONE_MOLAR)
    dgs = {p.base: p.thermo.dg37 for p in data.partners}
    assert dgs["C"] < dgs["G"]
    assert data.thermo == data.partners[0].thermo
    assert data.target[10] == "C" and data.pairs[9] is PairKind.INOSINE
    assert data.perfect is None  # an inosine pair is not a mismatch


def test_inosine_partners_follow_the_binding_site() -> None:
    oligo = "ACGTIACGTIACGT"
    data = analyse_duplex(oligo, opposite="A")
    assert data.inosines == 2 and data.combinations == 16
    assert data.combination_tm is not None
    tms = [p.thermo.tm for p in data.partners]
    assert data.combination_tm.min <= min(tms) and data.combination_tm.max >= max(tms)
    # One inosine facing T, the other G: the partner rows keep a mismatch elsewhere.
    mixed = analyse_duplex(oligo, target=site(oligo, p5="T", p10="G", p3="T"))
    assert mixed.mismatches == 1
    plain = analyse_duplex(oligo, target=site(oligo, p3="T"))
    assert mixed.partners[0].thermo == plain.thermo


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


def test_params_must_match_hybrid() -> None:
    with pytest.raises(ValueError, match="do not apply"):
        analyse_duplex("ACGTACGT", Hybrid.RNA_RNA, params=DnaParams.SANTALUCIA_1998)


def test_chemistry_and_target_strand() -> None:
    assert normalise("acgt u", Hybrid.RNA_DNA) == "ACGUU"
    assert normalise("ACGU", Hybrid.DNA_RNA) == "ACGT"
    data = analyse_duplex("AACG", Hybrid.DNA_RNA)
    assert data.target == "-UUGC-"


def test_hybrid_orientation() -> None:
    # rUU/dAA (-11.5) is not rAA/dTT (-7.8): a DNA oligo AA pairs with RNA UU.
    dna_oligo = duplex_thermo("AA", Hybrid.DNA_RNA, ONE_MOLAR)
    rna_oligo = duplex_thermo("AA", Hybrid.RNA_DNA, ONE_MOLAR)
    assert dna_oligo.dh == pytest.approx(1.9 - 11.5)
    assert rna_oligo.dh == pytest.approx(1.9 - 7.8)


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
    assert len(RNA_DNA_100MM) == 16
    cond = Conditions(oligo_nm=8000, monovalent_mm=100, mg_mm=0, dntp_mm=0)
    data = analyse_duplex(rna, Hybrid.RNA_DNA, cond, params=BANERJEE)
    assert data.thermo.dg37 == pytest.approx(dg, abs=0.06)
    assert data.thermo.tm == pytest.approx(tm, abs=0.1)
    assert data.notes == ()
    # The same duplex from the DNA strand's side.
    dna = rna.replace("U", "T").translate(str.maketrans("ACGT", "TGCA"))[::-1]
    other = analyse_duplex(dna, Hybrid.DNA_RNA, cond, params=BANERJEE)
    assert other.thermo.tm == pytest.approx(data.thermo.tm)


def test_owczarzy_relative_to_reference_salt() -> None:
    # Owczarzy at 100 mM Na+ only is the identity for the 100 mM table.
    kw = {"oligo_nm": 8000, "monovalent_mm": 100, "mg_mm": 0, "dntp_mm": 0}
    owc = Conditions(salt_correction=SaltCorrection.OWCZARZY, **kw)
    plain = duplex_thermo("GGUCGC", Hybrid.RNA_DNA, Conditions(**kw), params=BANERJEE)
    assert duplex_thermo("GGUCGC", Hybrid.RNA_DNA, owc, params=BANERJEE).tm == pytest.approx(
        plain.tm
    )


def test_banerjee_salt_note() -> None:
    data = analyse_duplex("GGUCGCAAGU", Hybrid.RNA_DNA, ONE_MOLAR, params=BANERJEE)
    assert data.params is BANERJEE
    assert "100 mM" in data.notes[0]
    assert analyse_duplex("GGUCGCAAGU", Hybrid.RNA_DNA).params is RnaDnaParams.SUGIMOTO_1995
    assert analyse_duplex("GGTCGCAAGT").params is DnaParams.SANTALUCIA_1998


def test_xiang_tables_complete() -> None:
    comp = str.maketrans("ACGU", "TGCA")
    assert len(RNA_DNA_XIANG_NN) == 16 and len(RNA_DNA_XIANG_MISMATCH) == 96
    assert all(k[:2].translate(comp) == k[3:] for k in RNA_DNA_XIANG_NN)
    kinds: dict[str, int] = {}
    for key in RNA_DNA_XIANG_MISMATCH:
        bad = [(r, d) for r, d in zip(key[:2], key[3:], strict=True) if r.translate(comp) != d]
        assert len(bad) == 1, key
        kinds[f"r{bad[0][0]}·d{bad[0][1]}"] = kinds.get(f"r{bad[0][0]}·d{bad[0][1]}", 0) + 1
    assert len(kinds) == 12 and set(kinds.values()) == {8}


def test_xiang_matches_hand_sum() -> None:
    # Xiang et al. (2022) eq. 14: rGAGCAAACGUC/dGACGTCTGCTC (an rA·dC mismatch),
    # decomposed into initiation plus ten neighbour pairs.
    rna, dna = "GAGCAAACGUC", "GACGTCTGCTC"
    steps = ["GA/CT", "AG/TC", "GC/CG", "CA/GT", "AA/TC", "AA/CT", "AC/TG", "CG/GC", "GU/CA"]
    steps.append("UC/AG")
    table = RNA_DNA_XIANG_NN | RNA_DNA_XIANG_MISMATCH
    dh = -3.11 + sum(table[s][0] for s in steps)
    ds = -18.8 + sum(table[s][1] for s in steps)
    data = analyse_duplex(rna, Hybrid.RNA_DNA, ONE_MOLAR, params=XIANG, target=dna[::-1])
    assert data.mismatches == 1 and data.pairs[5] is PairKind.MISMATCH
    assert (data.thermo.dh, data.thermo.ds) == (pytest.approx(dh), pytest.approx(ds))
    other = duplex_thermo(dna, Hybrid.DNA_RNA, ONE_MOLAR, rna[::-1], params=XIANG)
    assert other.tm == pytest.approx(data.thermo.tm)
    assert data.notes[0] == XIANG_NOTE and "peer-reviewed" in XIANG_NOTE


# Xiang et al. (2022) Table 2: dG37 of mismatch trimers (RNA 5'->3' / DNA 3'->5').
@pytest.mark.parametrize(
    ("trimer", "dg"),
    [
        ("GGC/CTG", -3.06),  # rG·dT
        ("GUC/CGG", -2.44),  # rU·dG
        ("GAC/CCG", -1.22),  # rA·dC
        ("ACA/TCT", 3.28),  # rC·dC
        ("AGG/TAC", -1.48),  # rG·dA
        ("UCU/AAA", 2.89),  # rC·dA
    ],
)
def test_xiang_trimers(trimer: str, dg: float) -> None:
    rna, dna = trimer.split("/")
    oligo = "GCAUG" + rna + "CAUCG"
    target = site(oligo, Hybrid.RNA_DNA, p7=dna[1])
    mismatched = duplex_thermo(oligo, Hybrid.RNA_DNA, ONE_MOLAR, target, params=XIANG)
    perfect = duplex_thermo(oligo, Hybrid.RNA_DNA, ONE_MOLAR, params=XIANG)
    # The trimer replaces two Watson-Crick neighbour pairs.
    comp = rna.translate(str.maketrans("ACGU", "TGCA"))
    wc = sum(
        RNA_DNA_XIANG_NN[f"{rna[i : i + 2]}/{comp[i : i + 2]}"][0]
        - 310.15 * RNA_DNA_XIANG_NN[f"{rna[i : i + 2]}/{comp[i : i + 2]}"][1] / 1000
        for i in (0, 1)
    )
    assert mismatched.dg37 - perfect.dg37 == pytest.approx(dg - wc, abs=0.15)


# Xiang et al. (2022) Supplementary Table S4: the paper's own predicted dH and
# Tm (1 M NaCl, 100 uM total strands), one duplex per mismatch kind and two
# Watson-Crick ones. RNA 5'->3', DNA 3'->5'.
@pytest.mark.parametrize(
    ("rna", "dna", "dh", "tm"),
    [
        ("CCACAACAGAG", "GGTGTAGTCTC", -68.305, 46),  # rA·dA
        ("GUUGAACCUAC", "CAACTCGGATG", -108.779, 39.86),  # rA·dC
        ("GAGCAAACGUC", "CTCGTGTGCAG", -96.757, 45.714),  # rA·dG
        ("CUAACAUGAGG", "GATTATACTCC", -97.134, 35.965),  # rC·dA
        ("GGACCGACG", "CCTGCCTGC", -52.823, 38.648),  # rC·dC
        ("CUAACAUGAGG", "GATTTTACTCC", -102.101, 35.159),  # rC·dT
        ("CCUAGAGCAUG", "GGATATCGTAC", -92.91, 43.822),  # rG·dA
        ("CCACAGCAGAG", "GGTGTGGTCTC", -71.199, 52.715),  # rG·dG
        ("CCUAGAGCAUG", "GGATTTCGTAC", -95.351, 47.617),  # rG·dT
        ("GCACUAUACCG", "CGTGATCTGGC", -125.535, 40.91),  # rU·dC
        ("GAUCAAUCCAC", "CTAGTTGGGTG", -108.147, 48.366),  # rU·dG
        ("GGACUGACG", "CCTGTCTGC", -65.721, 42.105),  # rU·dT
        ("ACGUAUUAUGC", "TGCATAATACG", -87.939, 47.595),  # Watson-Crick
        ("GCAUAAUACGU", "CGTATTATGCA", -91.053, 49.154),  # Watson-Crick
    ],
)
def test_xiang_matches_published_predictions(rna: str, dna: str, dh: float, tm: float) -> None:
    cond = Conditions(oligo_nm=100_000, monovalent_mm=1000, mg_mm=0, dntp_mm=0)
    data = duplex_thermo(rna, Hybrid.RNA_DNA, cond, dna, params=XIANG)
    # The published parameters are rounded (dS to 0.1 cal/(K mol)).
    assert data.dh == pytest.approx(dh, abs=0.05)
    assert data.tm == pytest.approx(tm, abs=0.3)


def test_xiang_rejects_uncovered_sites() -> None:
    rna = "GGUCGCAAGUCC"
    hybrid = Hybrid.RNA_DNA
    for changes, message, columns in [
        ({"p1": "A"}, "terminal mismatch", (1,)),
        ({"p12": "A"}, "terminal mismatch", (12,)),
        ({"p5": "A", "p6": "A"}, "adjacent", (5, 6)),
        ({"p0": "A"}, "dangling", (0,)),
        ({"p1": "-"}, "unpaired", (1,)),
    ]:
        with pytest.raises(BindingSiteError, match=message) as err:
            analyse_duplex(rna, hybrid, params=XIANG, target=site(rna, hybrid, **changes))
        assert err.value.columns == columns
    # Two separated mismatches are fine.
    data = analyse_duplex(rna, hybrid, params=XIANG, target=site(rna, hybrid, p4="A", p8="G"))
    assert data.mismatches == 2
    with pytest.raises(BindingSiteError, match="Banerjee 2020 only covers Watson-Crick"):
        analyse_duplex(rna, hybrid, params=BANERJEE, target=site(rna, hybrid, p4="A"))


# Wright et al. (2018) Table 1: predicted dH, dS and Tm (1 M NaCl, 0.1 mM)
# of RNA duplexes with an I·C pair, computed with the Xia et al. (1998)
# Watson-Crick parameters (Biopython's RNA_NN2).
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
def test_rna_inosine_matches_published(seq: str, dh: float, ds: float, tm: float) -> None:
    got = duplex_thermo(seq, Hybrid.RNA_RNA, ONE_MOLAR, params=RnaParams.XIA_1998)
    assert got.dh == pytest.approx(dh, abs=0.15)
    assert got.ds == pytest.approx(ds, abs=0.15)
    assert got.tm == pytest.approx(tm, abs=0.6)  # published values are rounded


def test_rna_inosine_partners() -> None:
    assert len(RNA_INOSINE_NN) == 8
    data = analyse_duplex("GCAICGC", Hybrid.RNA_RNA)
    assert [p.base for p in data.partners] == ["C"]
    assert data.target == "-CGUCGCG-"
    assert analyse_duplex("ICGCGC", Hybrid.RNA_RNA).inosines == 1  # terminal I·C is allowed
    with pytest.raises(ValueError, match="only exist for I·C"):
        analyse_duplex("GCAICGC", Hybrid.RNA_RNA, opposite="A")
    with pytest.raises(ValueError, match="No Chen 2012 parameters"):
        analyse_duplex("GCAICGC", Hybrid.RNA_RNA, target="CGUAGCG")


def test_self_complementary_uses_full_concentration() -> None:
    data = analyse_duplex("GCGCATGCGC", conditions=ONE_MOLAR)
    assert data.self_complementary
    point = min(data.curve, key=lambda p: abs(p.t - data.thermo.tm))
    assert point.fraction == pytest.approx(0.5, abs=0.05)
    # With a mismatch the strands are no longer identical.
    assert not analyse_duplex("GCGCATGCGC", target=site("GCGCATGCGC", p5="G")).self_complementary


def test_dmso_and_curve() -> None:
    plain = analyse_duplex(SEQ)
    dmso = analyse_duplex(SEQ, dmso_percent=5)
    assert dmso.thermo.tm == pytest.approx(plain.thermo.tm - 3)
    for data in (plain, dmso):
        fractions = [p.fraction for p in data.curve]
        assert fractions == sorted(fractions, reverse=True)
        point = min(data.curve, key=lambda p: abs(p.t - data.thermo.tm))
        assert point.fraction == pytest.approx(0.5, abs=0.05)


def _bulge_change(oligo: str, target: str) -> tuple[float, float]:
    """ΔH and ΔS of a binding site minus those of the perfect duplex (1 M Na+)."""
    data = analyse_duplex(oligo, conditions=ONE_MOLAR, target=target)
    assert data.perfect is not None
    return data.thermo.dh - data.perfect.dh, data.thermo.ds - data.perfect.ds


def _perfect_steps(oligo: str, first: int, last: int) -> tuple[float, float]:
    """Sum of the perfect duplex's stacks from oligo position ``first`` to ``last``."""
    perfect = site(oligo)
    steps = [_step(oligo[i : i + 2], perfect[i + 1 : i + 3]) for i in range(first, last)]
    return sum(h for h, _ in steps), sum(s for _, s in steps)


def test_single_oligo_bulge_is_tanaka() -> None:
    # G9 bulged: the C8·G and T10·A stacks become Tanaka's CGT bulge.
    target = site(SEQ, p9="-")
    data = analyse_duplex(SEQ, conditions=ONE_MOLAR, target=target)
    assert data.pairs[8] is PairKind.BULGE and data.mismatches == 0
    assert [(b.strand, b.bases, b.left, b.right) for b in data.bulges] == [("oligo", "G", 7, 9)]
    dh, ds = _bulge_change(SEQ, target)
    h, s = _perfect_steps(SEQ, 7, 9)
    assert dh == pytest.approx(TANAKA_BULGE["CGT"][0] - h)
    assert ds == pytest.approx(TANAKA_BULGE["CGT"][1] - s)
    assert "Tanaka" in data.notes[0]


def test_long_oligo_bulge() -> None:
    # G9 and T10 bulged between C8·G and T11·A: initiation plus one A·T penalty.
    target = site(SEQ, p9="-", p10="-")
    dh, ds = _bulge_change(SEQ, target)
    h, s = _perfect_steps(SEQ, 7, 10)
    at_h, at_s = MeltingTemp.DNA_NN3["init_A/T"]
    assert dh == pytest.approx(at_h - h)
    assert ds == pytest.approx(at_s - 1000 * bulge_dg37(2) / 310.15 - s)
    data = analyse_duplex(SEQ, target=target)
    assert "rough estimate" in data.notes[-1]


def test_target_bulges() -> None:
    perfect = site(SEQ)
    # An extra A between C8 (facing G) and G9 (facing C): 5'-C A G-3' on the target strand.
    one = perfect[:9] + "a" + perfect[9:]
    data = analyse_duplex(SEQ, conditions=ONE_MOLAR, target=one)
    assert data.site == one and data.target == perfect
    assert [(x.after, x.bases) for x in data.insertions] == [(7, "A")]
    assert [(b.strand, b.bases) for b in data.bulges] == [("target", "A")]
    dh, ds = _bulge_change(SEQ, one)
    h, s = _perfect_steps(SEQ, 7, 8)
    assert dh == pytest.approx(TANAKA_BULGE["CAG"][0] - h)
    assert ds == pytest.approx(TANAKA_BULGE["CAG"][1] - s)
    three = perfect[:9] + "act" + perfect[9:]  # C8·G and G9·C close it: no A·T penalty
    dh, ds = _bulge_change(SEQ, three)
    assert dh == pytest.approx(-h)
    assert ds == pytest.approx(-1000 * bulge_dg37(3) / 310.15 - s)


def test_bulge_needs_watson_crick_neighbours() -> None:
    with pytest.raises(BindingSiteError, match="Watson-Crick pair on each side") as info:
        analyse_duplex(SEQ, target=site(SEQ, p8="T", p9="-"))  # mismatch next to the bulge
    assert info.value.columns == (8, 9, 10)
    perfect = site(SEQ)
    with pytest.raises(BindingSiteError, match="internal loop") as info:
        analyse_duplex(SEQ, target=perfect[:9] + "-a" + perfect[10:])  # both strands unpaired
    assert info.value.insertions == (8,)
    rna = "GGUCGCAAGUCC"
    with pytest.raises(BindingSiteError, match="only covered for DNA/DNA"):
        analyse_duplex(rna, Hybrid.RNA_RNA, target=site(rna, Hybrid.RNA_RNA, p5="-"))


def test_lower_case_site_is_upper_case() -> None:
    target = site(SEQ, p9="T")
    assert parse_target(target.lower(), SEQ, Hybrid.DNA_DNA) == target


def test_bulge_initiation() -> None:
    assert bulge_dg37(1) == 4.0 and bulge_dg37(3) == 3.1
    assert 5.3 < bulge_dg37(22) < 5.6  # extrapolated from 20
