"""Unit tests for sequence utilities, thermodynamics and primer-dimers."""

from __future__ import annotations

import math

import pytest

from poet_primers.dimer import primer_dimer
from poet_primers.sequence import (
    bisulphite_convert,
    c_percent,
    clean_sequence,
    complement,
    gc_percent,
    is_degenerate,
    parse_sequence,
    reverse_complement,
    translate,
)
from poet_primers.thermo import (
    GAS_CONSTANT,
    KELVIN,
    Conditions,
    SaltCorrection,
    free_energy_table,
    melting_temperature,
    owczarzy_correction,
    thermodynamics,
)

OWCZARZY = SaltCorrection.OWCZARZY


class TestSequence:
    def test_parse_fasta_uses_first_record(self) -> None:
        name, seq = parse_sequence(">gene one\nACGT acgt\n12 AC-GT\n>second\nTTTT\n")
        assert name == "gene one"
        assert seq == "ACGTacgtACGT"

    def test_parse_raw(self) -> None:
        assert parse_sequence("  ac gt\n") == (None, "acgt")
        assert clean_sequence("1 acgt 5\n") == "acgt"

    def test_complements(self) -> None:
        assert complement("AACGTn") == "TTGCAn"
        assert reverse_complement("AACGt") == "aCGTT"

    def test_bisulphite_converts_upper_case_c(self) -> None:
        assert bisulphite_convert("ACGCc") == "ATGTc"

    def test_composition(self) -> None:
        assert gc_percent("GCat") == 50
        assert c_percent("CCcA") == 50
        assert is_degenerate("ACGN")
        assert not is_degenerate("acgt")

    def test_translate(self) -> None:
        assert translate("ATGTAAxyz", 0, 9) == "M*X"


class TestThermodynamics:
    def test_matches_perlprimer(self) -> None:
        # Reference values from PerlPrimer 1.1.21 with its default conditions.
        t = thermodynamics("ACGTACGTAGCTAGCTAGGA")
        assert t.tm == pytest.approx(59.7261177115384, abs=1e-9)
        assert t.dh == pytest.approx(-153.8)
        assert t.ds == pytest.approx(-428.629807634741, abs=1e-9)

    def test_case_insensitive(self) -> None:
        assert melting_temperature("acgtacgtagct") == melting_temperature("ACGTACGTAGCT")

    def test_more_primer_raises_tm(self) -> None:
        low = melting_temperature("ACGTACGTAGCTAGCTAGGA", Conditions(oligo_nm=50))
        high = melting_temperature("ACGTACGTAGCTAGCTAGGA", Conditions(oligo_nm=1000))
        assert high > low

    def test_magnesium_raises_tm(self) -> None:
        low = melting_temperature("ACGTACGTAGCTAGCTAGGA", Conditions(mg_mm=0))
        high = melting_temperature("ACGTACGTAGCTAGCTAGGA", Conditions(mg_mm=3))
        assert high > low

    def test_excess_dntps_give_no_free_magnesium(self) -> None:
        assert Conditions(mg_mm=0.5, dntp_mm=1).sodium_equivalent == pytest.approx(0.05)

    @pytest.mark.parametrize("bad", ["", "ACGN", "AC GT"])
    def test_rejects_invalid_primers(self, bad: str) -> None:
        with pytest.raises(ValueError):
            thermodynamics(bad)

    def test_rejects_impossible_conditions(self) -> None:
        with pytest.raises(ValueError):
            Conditions(oligo_nm=0)
        with pytest.raises(ValueError):
            Conditions(monovalent_mm=0, mg_mm=0)

    def test_von_ahsen_is_the_default(self) -> None:
        assert Conditions().salt_correction is SaltCorrection.VON_AHSEN


class TestOwczarzy:
    PRIMER = "ACGTACGTAGCTAGCTAGGA"  # 50 % GC, 20 nt

    def test_no_change_at_one_molar_sodium(self) -> None:
        kw = {"monovalent_mm": 1000, "mg_mm": 0, "dntp_mm": 0}
        ref = thermodynamics(self.PRIMER, Conditions(**kw))
        got = thermodynamics(self.PRIMER, Conditions(salt_correction=OWCZARZY, **kw))
        assert got.tm == pytest.approx(ref.tm)

    def test_monovalent_formula(self) -> None:
        # Owczarzy et al. (2004): 1/Tm = 1/Tm(1 M) + (4.29 fGC - 3.95)e-5 ln[Na+] + 9.4e-6 ln^2.
        one_molar = thermodynamics(self.PRIMER, Conditions(monovalent_mm=1000, mg_mm=0))
        got = thermodynamics(
            self.PRIMER, Conditions(monovalent_mm=50, mg_mm=0, salt_correction=OWCZARZY)
        )
        ln = math.log(0.05)
        inverse = 1 / (one_molar.tm + KELVIN) + (4.29 * 0.5 - 3.95) * 1e-5 * ln + 9.4e-6 * ln**2
        assert got.tm == pytest.approx(1 / inverse - KELVIN)

    def test_magnesium_formula_without_monovalent_ions(self) -> None:
        # Owczarzy et al. (2008) with the unmodified constants a..g.
        cond = Conditions(monovalent_mm=0, mg_mm=2, dntp_mm=0, salt_correction=OWCZARZY)
        ln = math.log(0.002)
        expected = (
            3.92 - 0.911 * ln + 0.5 * (6.26 + 1.42 * ln) + (-48.2 + 52.5 * ln + 8.31 * ln**2) / 38
        ) * 1e-5
        assert owczarzy_correction(0.5, 20, cond) == pytest.approx(expected)

    def test_monovalent_regime_ignores_magnesium(self) -> None:
        # sqrt([Mg2+]) / [Mon+] < 0.22: only monovalent ions count.
        a = Conditions(monovalent_mm=500, mg_mm=0, salt_correction=OWCZARZY)
        b = Conditions(monovalent_mm=500, mg_mm=1, dntp_mm=0, salt_correction=OWCZARZY)
        assert owczarzy_correction(0.5, 20, a) == owczarzy_correction(0.5, 20, b)

    def test_free_magnesium_binding_equilibrium(self) -> None:
        cond = Conditions(mg_mm=1.5, dntp_mm=0.8)
        free = cond.free_mg
        bound = 0.0015 - free
        assert bound / (free * (0.0008 - bound)) == pytest.approx(3e4)
        assert Conditions(mg_mm=1.5, dntp_mm=0).free_mg == pytest.approx(0.0015)

    def test_entropy_matches_tm(self) -> None:
        cond = Conditions(salt_correction=OWCZARZY)
        t = thermodynamics(self.PRIMER, cond)
        strands = GAS_CONSTANT * math.log(cond.oligo_nm / 1e9 / 4)
        assert t.tm == pytest.approx(t.dh * 1000 / (t.ds + strands) - KELVIN)
        assert t.dg == pytest.approx(t.dh - (KELVIN + 37) * t.ds / 1000)

    def test_magnesium_raises_tm(self) -> None:
        tms = [
            melting_temperature(self.PRIMER, Conditions(mg_mm=mg, salt_correction=OWCZARZY))
            for mg in (0, 1, 3, 10)
        ]
        assert tms == sorted(tms)

    def test_free_energy_table_is_read_only(self) -> None:
        table = free_energy_table()
        assert table["initA"] == 1.03
        with pytest.raises(TypeError):
            table["AATT"] = 0  # type: ignore[index]


class TestPrimerDimer:
    def test_matches_perlprimer(self) -> None:
        # Reference output from PerlPrimer 1.1.21.
        dimer = primer_dimer("GAGAATGTGGGCTCTCAAGC", "GGCGTTAGTTTAAGTCACGG", full=True)
        assert dimer.dg == -0.57
        assert dimer.diagram() == (
            "5' GAGAATGTGGGCTCTCAAGC 3'\n       ..|||...........\n    3' GGCACTGAATTTGATTGCGG 5'\n"
        )

    def test_palindromic_3_prime_end_forms_extensible_dimer(self) -> None:
        dimer = primer_dimer("TTTTTTTTTTTTGAATTC", "TTTTTTTTTTTTGAATTC")
        assert dimer.found
        assert dimer.binding == "111111"  # the six-base GAATTC palindrome pairs
        assert dimer.dg < -2

    def test_no_dimer(self) -> None:
        dimer = primer_dimer("AAAAAAAAAAAAAAAAAA", "CCCCCCCCCCCCCCCCCC")
        assert dimer.dg == 0
        assert not dimer.found
        assert dimer.diagram() == ""

    def test_full_is_at_least_as_stable_as_extensible(self) -> None:
        a, b = "ACGTAGCTAGCATGCAAGTC", "GGATCCATGCTAGCTTTAGC"
        assert primer_dimer(a, b, full=True).dg <= primer_dimer(a, b).dg

    def test_rejects_degenerate(self) -> None:
        with pytest.raises(ValueError):
            primer_dimer("ACGTN", "ACGT")
