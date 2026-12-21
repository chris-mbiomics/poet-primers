"""Melting temperature of DNA/DNA, RNA/RNA and RNA/DNA hybrid duplexes.

The nearest-neighbour calculation is Biopython's ``Bio.SeqUtils.MeltingTemp``
(``Tm_NN``, ``salt_correction`` and ``chem_correction``). An oligo (5'→3')
is paired with a target strand (3'→5'), which is its perfect complement
unless a binding site is given: the target may then carry mismatches, leave
the oligo's ends unpaired, continue one base past either oligo end
(dangling ends) or, in DNA/DNA, leave bases of either strand unpaired inside
the duplex (bulges, see ``find_bulges``). Parameter tables, all from
Biopython unless noted:

* DNA/DNA: SantaLucia (1998) unified parameters (``DNA_NN3``, the default),
  SantaLucia & Hicks (2004), Sugimoto et al. (1996) or Breslauer et al.
  (1986); internal mismatches and inosine pairs from Allawi & SantaLucia
  (1997-98), Peyret et al. (1999) and Watkins & SantaLucia (2005)
  (``DNA_IMM1``); terminal mismatches from SantaLucia & Peyret (2001)
  (``DNA_TMM1``); dangling ends from Bommarito et al. (2000) (``DNA_DE1``).
  Runs of adjacent internal mismatches without measured parameters are
  internal loops (see ``internal_loops``). Single-base bulges from Tanaka et
  al. (2004), longer ones from SantaLucia & Hicks (2004).
* RNA/RNA: Chen et al. (2012) (``RNA_NN3``, the default; includes G·U
  wobble pairs), Xia et al. (1998) or Freier et al. (1986); dangling ends
  from Turner & Mathews (2010) (``RNA_DE1``). I·C pairs come from Wright et
  al. (2018) Nucleic Acids Res. 46:12099, Table 3, passed to Biopython as
  an internal-mismatch table, plus Wright's terminal I·C term.
* RNA/DNA: Sugimoto et al. (1995) (``R_DNA_NN1``, 1 M NaCl), Banerjee et
  al. (2020) Nucleic Acids Res. 48:12042 with the 2021 ΔS correction
  (49:10708), 100 mM NaCl, or Xiang et al. (2022) bioRxiv
  10.1101/2022.11.25.517909 (1 M NaCl; a preprint, not peer-reviewed), the
  last two given to Biopython as custom tables. Banerjee's end-dependent
  initiation does not fit Biopython's table format and is added afterwards.
  Xiang et al. fitted Watson-Crick pairs, single internal mismatches of all
  twelve kinds and one initiation term together, so its mismatches are only
  used with its own Watson-Crick pairs. The tables are asymmetric, so the RNA
  strand is always passed as Biopython's ``seq``. Hybrids have no
  terminal-mismatch, dangling-end or inosine parameters.

``Tm_NN`` only returns Tm, so ΔH and ΔS are recovered from two
salt-free evaluations at different strand concentrations (Tm⁻¹ is linear
in ln C). Salt is then corrected with Biopython's ``salt_correction``:
method 5 (SantaLucia 1998 entropy term with the von Ahsen 2001 Na⁺
equivalent) or method 7 (Owczarzy et al. 2008, falling back to 2004), as
``Conditions.salt_correction`` says, relative to the table's reference salt
(1 M, or 100 mM for Banerjee et al.). Both corrections were derived for DNA
and are used for RNA-containing duplexes as an approximation. DMSO lowers Tm
by 0.6 °C per % (v/v), Primer3's default, via ``chem_correction``.
"""

from __future__ import annotations

import enum
import itertools
import math
import re
import statistics
from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from Bio.SeqUtils import MeltingTemp

from .thermo import GAS_CONSTANT, KELVIN, Conditions, SaltCorrection

# Biopython's functions are untyped.
_bio_tm_nn: Callable[..., float] = MeltingTemp.Tm_NN
_bio_salt_correction: Callable[..., float] = MeltingTemp.salt_correction
_bio_chem_correction: Callable[..., float] = MeltingTemp.chem_correction

INOSINE = "I"

#: Bases inosine may face, in decreasing order of pair stability.
INOSINE_PARTNERS = ("C", "A", "T", "G")

#: Marks a target position with no base (unpaired oligo end, or no dangling base).
GAP = "-"

#: Sodium-equivalent range (M) around 100 mM in which Banerjee et al. is not
#: noticeably extrapolated.
BANERJEE_RANGE = (0.05, 0.2)

#: Longest oligo accepted (nearest-neighbour models are meant for oligos).
MAX_LENGTH = 200

#: Most inosines for which every combination of opposing bases is evaluated.
MAX_INOSINE_COMBINATIONS = 6

#: Tm decrease per % (v/v) DMSO (°C); Primer3's default ``dmso_fact``.
DMSO_FACTOR = 0.6

#: Strand concentration terms (M) at which ``Tm_NN`` is evaluated to recover ΔH and ΔS.
_PROBE_MOLAR = (1e-4, 1e-8)


class Hybrid(enum.Enum):
    """Duplex type, written oligo/target."""

    DNA_DNA = "dna/dna"
    RNA_RNA = "rna/rna"
    DNA_RNA = "dna/rna"  # DNA oligo on an RNA target
    RNA_DNA = "rna/dna"  # RNA oligo on a DNA target

    @property
    def oligo_is_rna(self) -> bool:
        return self in (Hybrid.RNA_RNA, Hybrid.RNA_DNA)

    @property
    def target_is_rna(self) -> bool:
        return self in (Hybrid.RNA_RNA, Hybrid.DNA_RNA)

    @property
    def is_hybrid(self) -> bool:
        return self in (Hybrid.DNA_RNA, Hybrid.RNA_DNA)

    @property
    def inosine_partners(self) -> tuple[str, ...]:
        """Bases with inosine parameters opposite an inosine in the oligo."""
        if self is Hybrid.DNA_DNA:
            return INOSINE_PARTNERS
        return ("C",) if self is Hybrid.RNA_RNA else ()


class DnaParams(enum.Enum):
    """Biopython nearest-neighbour table for DNA/DNA."""

    SANTALUCIA_1998 = "santalucia1998"  # DNA_NN3 (Allawi & SantaLucia 1997)
    SANTALUCIA_2004 = "santalucia2004"  # DNA_NN4
    SUGIMOTO_1996 = "sugimoto1996"  # DNA_NN2
    BRESLAUER_1986 = "breslauer1986"  # DNA_NN1


class RnaParams(enum.Enum):
    """Biopython nearest-neighbour table for RNA/RNA."""

    CHEN_2012 = "chen2012"  # RNA_NN3, with G·U wobble pairs
    XIA_1998 = "xia1998"  # RNA_NN2
    FREIER_1986 = "freier1986"  # RNA_NN1


class RnaDnaParams(enum.Enum):
    """Parameter set for RNA/DNA hybrids."""

    SUGIMOTO_1995 = "sugimoto1995"  # R_DNA_NN1, 1 M NaCl
    BANERJEE_2020 = "banerjee2020"  # custom table, 100 mM NaCl
    XIANG_2022 = "xiang2022"  # custom table with internal mismatches, 1 M NaCl (preprint)


Params = DnaParams | RnaParams | RnaDnaParams

PARAM_LABELS: Mapping[Params, str] = {
    DnaParams.SANTALUCIA_1998: "SantaLucia 1998",
    DnaParams.SANTALUCIA_2004: "SantaLucia & Hicks 2004",
    DnaParams.SUGIMOTO_1996: "Sugimoto 1996",
    DnaParams.BRESLAUER_1986: "Breslauer 1986",
    RnaParams.CHEN_2012: "Chen 2012",
    RnaParams.XIA_1998: "Xia 1998",
    RnaParams.FREIER_1986: "Freier 1986",
    RnaDnaParams.SUGIMOTO_1995: "Sugimoto 1995",
    RnaDnaParams.BANERJEE_2020: "Banerjee 2020",
    RnaDnaParams.XIANG_2022: "Xiang 2022",
}

Table = dict[str, tuple[float, float]]

_DNA_TABLES: Mapping[DnaParams, Table] = {
    DnaParams.SANTALUCIA_1998: MeltingTemp.DNA_NN3,
    DnaParams.SANTALUCIA_2004: MeltingTemp.DNA_NN4,
    DnaParams.SUGIMOTO_1996: MeltingTemp.DNA_NN2,
    DnaParams.BRESLAUER_1986: MeltingTemp.DNA_NN1,
}
_RNA_TABLES: Mapping[RnaParams, Table] = {
    RnaParams.CHEN_2012: MeltingTemp.RNA_NN3,
    RnaParams.XIA_1998: MeltingTemp.RNA_NN2,
    RnaParams.FREIER_1986: MeltingTemp.RNA_NN1,
}

#: Stand-in for "no table": Biopython replaces an empty table with its DNA default.
_NO_TABLE: Table = {"-/-": (0.0, 0.0)}

_DNA_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_RNA_COMPLEMENT = str.maketrans("ACGU", "UGCA")


def _pairs(spec: str) -> Table:
    """Parse ``step dH dS`` triples."""
    t = spec.split()
    return {t[i]: (float(t[i + 1]), float(t[i + 2])) for i in range(0, len(t), 3)}


def _biopython_keys(table: Table) -> Table:
    """RNA-strand steps (``AC``) as Biopython keys (``AC/TG``, T for U)."""
    out = {}
    for step, values in table.items():
        top = step.replace("U", "T")
        out[f"{top}/{top.translate(_DNA_COMPLEMENT)}"] = values
    return out


# Banerjee et al. (2020) Table 2 with the corrected ΔS (2021), 100 mM NaCl,
# keyed by the 5'→3' step of the RNA strand.
RNA_DNA_100MM = _pairs("""
    AA -7.8 -22.9   AC -10.1 -27.7  AG -9.4 -26.1   AU -5.8 -17.4
    CA -9.8 -27.7   CC -9.5 -25.1   CG -9.0 -24.5   CU -6.1 -18.4
    GA -8.6 -22.9   GC -10.6 -27.7  GG -13.3 -35.5  GU -9.3 -25.5
    UA -6.6 -19.7   UC -6.5 -16.4   UG -8.9 -23.5   UU -7.4 -24.5
""")
# Initiation when either end is a G·C pair, and when both ends are A·U.
RNA_DNA_100MM_INIT_GC = (0.0, -6.4)
RNA_DNA_100MM_INIT_AU = (0.0, -8.4)

_BANERJEE_TABLE: Table = {
    **dict.fromkeys(
        ("init", "init_A/T", "init_G/C", "init_oneG/C", "init_allA/T", "init_5T/A", "sym"),
        (0.0, 0.0),
    ),
    **_biopython_keys(RNA_DNA_100MM),
}

# Xiang et al. (2022) Table 1, 1 M NaCl. Keys are 5'-RNA-3'/3'-DNA-5' (the
# paper's rXY/dX'Y'); ΔH in kcal/mol, ΔS in cal/(K mol). The Watson-Crick
# pairs, the mismatches and the initiation were fitted together and belong
# together.
RNA_DNA_XIANG_NN = _pairs("""
    AA/TT -6.62 -18.5      AU/TA -6.37 -17.7      AG/TC -8.3 -21.8       AC/TG -9.79 -25.8
    UA/AT -9.89 -30        UU/AA -5.33 -16.1      UG/AC -5.33 -12.7      UC/AG -9.29 -26.1
    GA/CT -10.78 -29.3     GU/CA -9.26 -25        GG/CC -9.03 -20.9      GC/CG -14.06 -37.2
    CA/GT -7.15 -18.7      CU/GA -4.79 -12.2      CG/GC -8.53 -22.1      CC/GG -5.28 -11
""")
RNA_DNA_XIANG_INIT = (-3.11, -18.8)
# Single internal mismatches, eight neighbour pairs for each of the twelve kinds.
RNA_DNA_XIANG_MISMATCH = _pairs("""
    AA/TA -1.61 -7.9       UA/AA -1.12 -8.1       GA/CA -4.63 -16        CA/GA 5.28 15
    AA/AT -4.55 -19.9      AU/AA 7.81 21.4        AG/AC -5.65 -18.2      AC/AG 0.32 -0.4
    AU/TT -4.88 -17.3      UU/AT -2.14 -10.8      GU/CT -18.92 -59.9     CU/GT 3.82 10
    UA/TT -6.07 -23        UU/TA -8.55 -29        UG/TC -7.73 -25.3      UC/TG 0.22 -0.6
    AC/TC -3.82 -17.3      UC/AC 0.38 -3.2        GC/CC -7.12 -24.7      CC/GC 12.97 38.2
    CA/CT 0.93 -2.6        CU/CA -0.48 -6.7       CG/CC -3.98 -14.5      CC/CG 5.93 16.7
    AG/TG 2.09 5.6         UG/AG -0.24 -3.9       GG/CG -14.8 -44        CG/GG -7.05 -23.4
    GA/GT -2.53 -9.9       GU/GA -4.53 -17.3      GG/GC -6.65 -19.9      GC/GG -6.28 -18.5
    AA/TC -20.65 -68       UA/AC -14.76 -51       GA/CC -22.53 -70.2     CA/GC 7.35 21.8
    AA/CT -15.15 -51.9     AU/CA -3.26 -13.3      AG/CC -7.61 -24.7      AC/CG -24.56 -77.5
    AU/TC -16.24 -55.1     UU/AC -14.47 -50.9     GU/CC -9.38 -30.4      CU/GC -10.98 -37
    UA/CT -36.89 -121.8    UU/CA -3.02 -13.6      UG/CC 2.71 7.2         UC/CG -13.87 -45.1
    AC/TA -43.71 -143.8    UC/AA -1.59 -9.1       GC/CA -11.61 -35.8     CC/GA 14.68 44.4
    CA/AT 10.81 32.5       CU/AA -8.74 -33.4      CG/AC -23.23 -74.4     CC/AG -21.06 -69.1
    AG/TA -18.41 -57.2     UG/AA -21.91 -75       GG/CA -19.81 -61.3     CG/GA 13.57 42
    GA/AT -10.21 -34.8     GU/AA -15.42 -52.8     GG/AC -18.45 -56.8     GC/AG -2.47 -7.2
    AA/TG -4.98 -17.2      UA/AG -5.62 -21.5      GA/CG -11.9 -35.9      CA/GG -2.41 -9
    AA/GT -11.51 -40.4     AU/GA -10.09 -34.7     AG/GC 5.96 19.1        AC/GG -9.27 -27.5
    AU/TG -23.12 -72.5     UU/AG -16.95 -57.5     GU/CG -8.48 -23.9      CU/GG -10.81 -34.7
    UA/GT -37.68 -121.9    UU/GA -3.4 -13.6       UG/GC 1.2 5.1          UC/GG -19.49 -58.2
    AC/TT -35.97 -119.1    UC/AT 2.57 5           GC/CT -22.86 -73.8     CC/GT -6.62 -24.2
    CA/TT -1.9 -9.2        CU/TA -20.17 -71.1     CG/TC -31.77 -102.6    CC/TG -9.05 -29.1
    AG/TT -12.56 -38.1     UG/AT -8.74 -27.6      GG/CT -11.2 -30.9      CG/GT -10.72 -31.2
    GA/TT -18.5 -58        GU/TA -10.27 -31.7     GG/TC -6.91 -18.7      GC/TG -7.53 -19.5
""")

#: Shown whenever Xiang et al. (2022) is used.
XIANG_NOTE = (
    "Xiang et al. 2022 is a preprint (bioRxiv 10.1101/2022.11.25.517909) that has not been "
    "peer-reviewed; treat its RNA/DNA parameters, and its mismatch values in particular, "
    "with caution"
)

_XIANG_TABLE: Table = {
    **dict.fromkeys(
        ("init_A/T", "init_G/C", "init_oneG/C", "init_allA/T", "init_5T/A", "sym"), (0.0, 0.0)
    ),
    "init": RNA_DNA_XIANG_INIT,
    **{k.replace("U", "T"): v for k, v in RNA_DNA_XIANG_NN.items()},
}
# Biopython also tries a step read from the other strand; with the RNA strand
# always on top, a single internal mismatch is found as written.
_XIANG_MISMATCH_TABLE: Table = {k.replace("U", "T"): v for k, v in RNA_DNA_XIANG_MISMATCH.items()}

#: Watson-Crick and internal-mismatch tables for each RNA/DNA parameter set.
_HYBRID_TABLES: Mapping[RnaDnaParams, tuple[Table, Table]] = {
    RnaDnaParams.SUGIMOTO_1995: (MeltingTemp.R_DNA_NN1, _NO_TABLE),
    RnaDnaParams.BANERJEE_2020: (_BANERJEE_TABLE, _NO_TABLE),
    RnaDnaParams.XIANG_2022: (_XIANG_TABLE, _XIANG_MISMATCH_TABLE),
}

# Wright et al. (2018) Table 3: inosine (top strand) facing C in RNA. "IG/CC"
# is 5'-IG-3'/3'-CC-5', which is also Biopython's key notation (T for U).
RNA_INOSINE_NN = _pairs("""
    IG/CC -14.5 -39.6   IC/CG -10.6 -28.2   IA/CU -15.3 -45.7   IU/CA -7.7 -21.5
    GI/CC -16.8 -45.9   CI/GC -12.7 -35.0   AI/UC -14.2 -40.7   UI/AC -11.8 -35.0
""")
# Added per terminal I·C pair.
RNA_INOSINE_TERMINAL = (2.0, 6.5)
_RNA_INOSINE_TABLE: Table = {k.replace("U", "T"): v for k, v in RNA_INOSINE_NN.items()}

# SantaLucia & Hicks (2004) Annu. Rev. Biophys. Biomol. Struct. 33:415, DNA
# internal-loop initiation ΔG°37 (kcal/mol, ΔH = 0) by loop size (unpaired
# bases on both strands); the same values as MELTING 5's Santalucia2004longmm.xml.
INTERNAL_LOOP_DG37: Mapping[int, float] = {
    3: 3.2, 4: 3.6, 5: 4.0, 6: 4.4, 7: 4.6, 8: 4.8, 9: 4.9, 10: 4.9,
    12: 5.2, 14: 5.4, 16: 5.6, 18: 5.8, 20: 5.9, 25: 6.3, 30: 6.6,
}  # fmt: skip

# SantaLucia & Hicks (2004) DNA bulge initiation ΔG°37 (kcal/mol, ΔH = 0) by
# the number of unpaired bases; the same values as MELTING 5's
# Santalucia2004longbulge.xml. Only used for bulges of two or more bases.
BULGE_DG37: Mapping[int, float] = {
    1: 4.0, 2: 2.9, 3: 3.1, 4: 3.2, 5: 3.3, 6: 3.5, 7: 3.7, 8: 3.9, 9: 4.1, 10: 4.3,
    12: 4.5, 14: 4.8, 16: 5.0, 18: 5.2, 20: 5.3, 25: 5.6, 30: 5.9,
}  # fmt: skip

# Tanaka et al. (2004) Biochemistry 43:7143, single-base DNA bulges (1 M NaCl),
# as in MELTING 5's Tanaka2004bulge.xml: ΔH (kcal/mol) and ΔS (cal/K mol) of
# the whole bulge, 5'-XBY-3' / 3'-X'Y'-5' keyed "XBY" (B is the bulged base,
# X·X' and Y·Y' the Watson-Crick closing pairs). They replace the X·X'/Y·Y'
# stack the bulge interrupts.
TANAKA_BULGE: Mapping[str, tuple[float, float]] = _pairs("""
    AAA -4 -17.5    AAT -13.5 -44.6  AAC 10.2 25.8    AAG -0.2 -4.6
    ATA 9.8 24.7    ATT -19.5 -61.8  ATC -4.8 -20     ATG 5.6 12.9
    ACA 6.1 14      ACT -3.4 -15.3   ACC -29.1 -91.3  ACG -1.2 -7.4
    AGA 15.5 43.1   AGT 5.3 10.6     AGC -7.2 -28.4   AGG 5.7 14.4
    TAA 15.3 38.5   TAT 19.8 56.7    TAC -2.3 -12.7   TAG 15 40.4
    TTA -2.7 -16    TTT -8.2 -30.1   TTC 8.8 23.2     TTG 7 17.5
    TCA 1.6 -3.9    TCT 9.9 30.5     TCC -15.2 -48.7  TCG -0.7 -7
    TGA -12.3 -47   TGT 20.9 59.8    TGC 2.6 1.6      TGG -9.2 -31.4
    CAA -14.4 -46.6 CAT -7 -25.8     CAC 4.3 8.8      CAG -2.9 -13
    CTA -18.7 -61.7 CTT -4.6 -17     CTC -14.5 -48.1  CTG -4.7 -18.8
    CCA 5.8 13.4    CCT -5.3 -24.8   CCC -2.6 -9.4    CCG 9.1 24.4
    CGA -14.7 -49.6 CGT 2.1 6.5      CGC -4.4 -17.8   CGG -16.4 -51.6
    GAA -6.8 -25.2  GAT -9.8 -35.6   GAC -4.8 -18.3   GAG -6.5 -21
    GTA -7.4 -27    GTT 1.8 -0.6     GTC -12.3 -40    GTG -2.3 -10
    GCA -2.1 -12.5  GCT -3.5 -16.1   GCC 0.4 -1       GCG 13.8 42.9
    GGA 2.7 3.6     GGT -1.2 -9.3    GGC -1.7 -7.2    GGG 3.5 8.5
""")

#: Temperature (K) at which the loop initiation ΔG is all entropy.
_T37 = KELVIN + 37


def _initiation_dg37(table: Mapping[int, float], size: int) -> float:
    """Tabulated loop initiation; other sizes are extrapolated from the next
    smaller one with the Jacobson-Stockmayer term, 2.44 RT ln(n / m)."""
    if size in table:
        return table[size]
    base = max(k for k in table if k < size)
    return table[base] + 2.44 * GAS_CONSTANT * _T37 / 1000 * math.log(size / base)


def internal_loop_dg37(size: int) -> float:
    """Initiation ΔG°37 (kcal/mol) of a DNA internal loop of ``size`` unpaired bases."""
    return _initiation_dg37(INTERNAL_LOOP_DG37, size)


def bulge_dg37(size: int) -> float:
    """Initiation ΔG°37 (kcal/mol) of a DNA bulge of ``size`` unpaired bases."""
    return _initiation_dg37(BULGE_DG37, size)


class BindingSiteError(ValueError):
    """The binding site has pairs the parameters do not cover.

    ``columns`` are the offending positions in the ``len(oligo) + 2`` target
    layout (see ``parse_target``); ``insertions`` the oligo positions after
    which offending extra target bases sit.
    """

    def __init__(
        self, message: str, columns: Sequence[int] = (), insertions: Sequence[int] = ()
    ) -> None:
        super().__init__(message)
        self.columns = tuple(sorted(set(columns)))
        self.insertions = tuple(sorted(set(insertions)))


class PairKind(enum.Enum):
    MATCH = "match"  # Watson-Crick
    WOBBLE = "wobble"  # G·U in RNA/RNA
    INOSINE = "inosine"
    MISMATCH = "mismatch"
    UNPAIRED = "unpaired"  # no target base opposite, at an end of the duplex
    BULGE = "bulge"  # no target base opposite, inside the duplex


@dataclass(frozen=True)
class Insertion:
    """Extra target bases (a bulge in the target) between two oligo bases."""

    after: int  # 0-based oligo position; the bases face the gap to ``after + 1``
    bases: str  # 3'→5', in the target's chemistry


@dataclass(frozen=True)
class Bulge:
    """Unpaired bases inside a DNA/DNA duplex, between two Watson-Crick pairs."""

    left: int  # oligo position of the closing pair on the oligo's 5' side
    right: int  # oligo position of the closing pair on its 3' side
    strand: str  # "oligo" or "target": the strand with the unpaired bases
    bases: str  # oligo 5'→3' or target 3'→5'


@dataclass(frozen=True)
class DuplexThermo:
    """Thermodynamics of one duplex (ΔS salt-corrected, ΔG at 37 °C)."""

    tm: float  # °C, including the DMSO correction
    dh: float  # kcal/mol
    ds: float  # cal/(K mol)
    dg37: float  # kcal/mol


@dataclass(frozen=True)
class InosinePartner:
    """Thermodynamics with every inosine facing the same base."""

    base: str
    thermo: DuplexThermo


@dataclass(frozen=True)
class Spread:
    min: float
    avg: float
    max: float


@dataclass(frozen=True)
class CurvePoint:
    t: float  # °C
    fraction: float  # fraction of strands in the duplex


@dataclass(frozen=True)
class DuplexAnalysis:
    """Tm of an oligo hybridised to a target strand."""

    oligo: str  # normalised, 5'→3'
    # 3'→5' in the target's chemistry, len(oligo) + 2: target[i + 1] faces
    # oligo[i]; target[0] and target[-1] are dangling bases past the oligo's
    # 5' and 3' ends. GAP where there is no base.
    target: str
    insertions: tuple[Insertion, ...]  # target bases between oligo bases (bulges)
    site: str  # ``target`` with the insertions in lower case (``parse_target``'s form)
    complement: str  # the perfectly matched target, same layout
    pairs: tuple[PairKind, ...]  # one per oligo base
    mismatches: int  # mismatched pairs (wobbles and inosines not counted)
    bulges: tuple[Bulge, ...]
    hybrid: Hybrid
    params: Params
    length: int
    gc: float  # %GC of the oligo (inosine not counted as G/C)
    self_complementary: bool
    opposite: str  # default base facing inosines when no target is given
    thermo: DuplexThermo
    perfect: DuplexThermo | None  # perfectly matched duplex, if the target is not
    perfect_curve: tuple[CurvePoint, ...]  # on the same temperatures as ``curve``
    inosines: int
    partners: tuple[InosinePartner, ...]  # one row per opposing base
    combinations: int  # 4**inosines, or 0 if not enumerated
    combination_tm: Spread | None  # Tm over every combination of opposing bases
    curve: tuple[CurvePoint, ...]
    sodium_equivalent: float  # M
    oligo_nm: float
    dmso_percent: float
    salt_correction: SaltCorrection
    notes: tuple[str, ...]


def normalise(seq: str, hybrid: Hybrid) -> str:
    """Upper-case an oligo, drop whitespace and use U or T for its chemistry.

    Raises:
        ValueError: on an empty or too-long oligo, invalid bases, or inosine
            where the nearest-neighbour parameters do not cover it.
    """
    seq = "".join(seq.split()).upper()
    if not seq:
        raise ValueError("Enter an oligo sequence")
    if len(seq) < 2:
        raise ValueError("The oligo must be at least 2 bases long")
    if len(seq) > MAX_LENGTH:
        raise ValueError(f"The oligo is too long ({len(seq)} bases; the limit is {MAX_LENGTH})")
    bad = sorted(set(seq) - set("ACGTUI"))
    if bad:
        raise ValueError(f"Not a base: {', '.join(bad)} (use A, C, G, T, U or I)")
    seq = seq.replace("T", "U") if hybrid.oligo_is_rna else seq.replace("U", "T")
    if INOSINE in seq:
        if hybrid.is_hybrid:
            raise ValueError("There are no inosine parameters for RNA/DNA hybrids")
        if hybrid is Hybrid.DNA_DNA and (seq[0] == INOSINE or seq[-1] == INOSINE):
            raise ValueError("DNA inosine parameters only cover internal positions, not the ends")
        if INOSINE * 2 in seq:
            raise ValueError("Adjacent inosines are not covered by the parameters")
    return seq


def _chemistry(seq: str, rna: bool) -> str:
    return seq.replace("T", "U") if rna else seq.replace("U", "T")


def complement_strand(oligo: str, hybrid: Hybrid, opposite: Sequence[str] = ()) -> str:
    """Perfect target strand 3'→5' under the oligo (no dangling bases).

    ``opposite`` gives each inosine's partner (C if it runs out).
    """
    table = _RNA_COMPLEMENT if hybrid.oligo_is_rna else _DNA_COMPLEMENT
    partners = iter(opposite)
    out = "".join(next(partners, "C") if b == INOSINE else b.translate(table) for b in oligo)
    return _chemistry(out, hybrid.target_is_rna)


def split_site(site: str) -> tuple[str, dict[int, str]]:
    """Split a binding site in ``parse_target``'s form into its ``len(oligo) + 2``
    layout and the extra target bases, keyed by the oligo position they follow."""
    layout: list[str] = []
    insertions: dict[int, str] = {}
    for ch in site:
        if ch.islower():
            after = len(layout) - 2  # layout column c faces oligo position c - 1
            insertions[after] = insertions.get(after, "") + ch.upper()
        else:
            layout.append(ch)
    return "".join(layout), insertions


def join_site(layout: str, insertions: Mapping[int, str]) -> str:
    """Inverse of ``split_site``."""
    out = []
    for c, ch in enumerate(layout):
        out.append(ch)
        out.append(insertions.get(c - 1, "").lower())
    return "".join(out)


def parse_target(target: str, oligo: str, hybrid: Hybrid, opposite: str = "C") -> str:
    """Validate a binding site and return it in normal form.

    ``target`` is read 3'→5' and has either one base per oligo base or one
    more at each end (dangling bases past the oligo's 5' and 3' ends).
    ``-`` or ``.`` mark positions without a base: at the ends they leave the
    oligo unpaired, inside the duplex they are bulged oligo bases. Lower-case
    bases are extra target bases between two oligo bases inside the duplex
    (a bulge in the target); a site written entirely in lower case is read as upper case. An
    empty target is the perfect complement, with every inosine facing
    ``opposite``. The normal form has the dangling positions, upper-case
    target bases in the target's chemistry and lower-case extra bases (see
    ``split_site``).

    Raises:
        ValueError: on a malformed binding site.
    """
    n = len(oligo)
    target = "".join(target.split()).replace(".", GAP)
    if not target:
        return GAP + complement_strand(oligo, hybrid, [opposite] * n) + GAP
    if not any(ch.isupper() for ch in target):
        target = target.upper()
    bad = sorted(set(target.upper()) - set("ACGTU" + GAP))
    if bad:
        raise ValueError(f"Not a target base: {', '.join(bad)} (use A, C, G, T, U or -)")
    layout_length = sum(not ch.islower() for ch in target)
    if layout_length == n:
        target = GAP + target + GAP
    elif layout_length != n + 2:
        raise ValueError(
            f"The binding site needs {n} bases (one per oligo base), or {n + 2} with "
            f"a dangling base at each end; got {layout_length}"
        )
    layout, insertions = split_site(target)
    layout = _chemistry(layout, hybrid.target_is_rna)
    insertions = {k: _chemistry(v, hybrid.target_is_rna) for k, v in insertions.items()}
    core = layout[1:-1]
    if len(core.replace(GAP, "")) < 2:
        raise ValueError("At least 2 oligo bases must be paired with the target")
    if (core[0] == GAP and layout[0] != GAP) or (core[-1] == GAP and layout[-1] != GAP):
        raise ValueError("A dangling target base needs the oligo's end base to be paired")
    first = len(core) - len(core.lstrip(GAP))
    last = len(core.rstrip(GAP)) - 1
    for after in insertions:
        if not first <= after < last:
            raise ValueError("Extra target bases (lower case) must sit inside the duplex")
    return join_site(layout, insertions)


def classify_pairs(oligo: str, target: str, hybrid: Hybrid) -> tuple[PairKind, ...]:
    """Kind of base pair at every oligo position (``target`` as ``parse_target``)."""
    layout, _ = split_site(target)
    comp = complement_strand(oligo.replace(INOSINE, "A"), hybrid)
    core = layout[1:-1]
    first = len(core) - len(core.lstrip(GAP))
    last = len(core.rstrip(GAP)) - 1
    out = []
    for i, (o, t, c) in enumerate(zip(oligo, core, comp, strict=True)):
        if t == GAP:
            out.append(PairKind.BULGE if first < i < last else PairKind.UNPAIRED)
        elif o == INOSINE:
            out.append(PairKind.INOSINE)
        elif t == c:
            out.append(PairKind.MATCH)
        elif hybrid is Hybrid.RNA_RNA and {o, t} == {"G", "U"}:
            out.append(PairKind.WOBBLE)
        else:
            out.append(PairKind.MISMATCH)
    return tuple(out)


def find_bulges(
    oligo: str, target: str, pairs: Sequence[PairKind], hybrid: Hybrid
) -> tuple[Bulge, ...]:
    """Bulges in a binding site (``target`` as ``parse_target``), oligo 5'→3'.

    Raises:
        BindingSiteError: on a bulge outside DNA/DNA, without a Watson-Crick
            pair on each side, or facing extra target bases (an asymmetric
            internal loop).
    """
    _, insertions = split_site(target)
    out = []
    i = 0
    while i < len(pairs):
        if pairs[i] is not PairKind.BULGE:
            i += 1
            continue
        j = i
        while pairs[j + 1] is PairKind.BULGE:
            j += 1
        out.append(Bulge(i - 1, j + 1, "oligo", oligo[i : j + 1]))
        i = j + 1
    out += [Bulge(k, k + 1, "target", bases) for k, bases in insertions.items()]
    out.sort(key=lambda b: (b.left, b.strand))
    for b in out:
        columns = range(b.left + 1, b.right + 2)
        extra = [k for k in insertions if b.left <= k < b.right]
        if hybrid is not Hybrid.DNA_DNA:
            raise BindingSiteError(
                "Bulges (unpaired bases inside the duplex) are only covered for DNA/DNA",
                columns,
                extra,
            )
        if b.strand == "oligo" and extra:
            raise BindingSiteError(
                "Unpaired bases facing each other form an internal loop, which is only "
                "covered for mismatched pairs",
                columns,
                extra,
            )
        if pairs[b.left] is not PairKind.MATCH or pairs[b.right] is not PairKind.MATCH:
            raise BindingSiteError("A bulge needs a Watson-Crick pair on each side", columns, extra)
    return tuple(out)


def _mismatch_step(oligo: str, target: str, i: int) -> tuple[str, tuple[float, float] | None]:
    """Biopython key of the step from oligo base ``i`` to ``i + 1`` (DNA/DNA)
    and its ``DNA_IMM1`` value, looked up as ``Tm_NN`` does."""
    key = f"{oligo[i : i + 2]}/{target[i + 1 : i + 3]}"
    table = MeltingTemp.DNA_IMM1
    return key, table.get(key, table.get(key[::-1]))


def internal_loops(
    oligo: str, target: str, pairs: Sequence[PairKind], hybrid: Hybrid
) -> tuple[tuple[int, int], ...]:
    """Runs of adjacent DNA/DNA mismatches treated as internal loops.

    Each run is ``(first, last)`` oligo index. A run is a loop when it lies
    between two Watson-Crick pairs and is not a tandem whose middle step has
    measured parameters (G·T/G·T in ``DNA_IMM1``). Following SantaLucia &
    Hicks (2004) as MELTING 5 implements it ("san04"), its ΔG is the loop
    initiation plus the single-mismatch steps of the two closing pairs; the
    steps between the mismatches are left out.

    Raises:
        BindingSiteError: on adjacent mismatches at an end of the duplex, or
            next to an inosine, that lack parameters.
    """
    if hybrid is not Hybrid.DNA_DNA:
        return ()
    loops = []
    i = 0
    while i < len(pairs):
        if pairs[i] is not PairKind.MISMATCH:
            i += 1
            continue
        j = i
        while j + 1 < len(pairs) and pairs[j + 1] is PairKind.MISMATCH:
            j += 1
        if j > i:
            measured = all(_mismatch_step(oligo, target, k)[1] for k in range(i, j))
            closed = (
                i > 0
                and j + 1 < len(pairs)
                and pairs[i - 1] is PairKind.MATCH
                and pairs[j + 1] is PairKind.MATCH
            )
            if closed and not (measured and j == i + 1):
                loops.append((i, j))
            elif not closed and not measured:
                raise BindingSiteError(
                    "Adjacent mismatches are modelled as an internal loop only between two "
                    "Watson-Crick pairs; mark mismatches at the duplex ends as unpaired (-)",
                    range(i + 1, j + 2),
                )
        i = j + 1
    return tuple(loops)


def is_self_complementary(oligo: str, hybrid: Hybrid) -> bool:
    if hybrid.is_hybrid or INOSINE in oligo:
        return False
    table = _RNA_COMPLEMENT if hybrid.oligo_is_rna else _DNA_COMPLEMENT
    return oligo == oligo.translate(table)[::-1]


def reference_sodium(hybrid: Hybrid, params: Params) -> float:
    """Na+ concentration (M) the parameters were measured at."""
    return 0.1 if hybrid.is_hybrid and params is RnaDnaParams.BANERJEE_2020 else 1.0


def default_params(hybrid: Hybrid) -> Params:
    if hybrid is Hybrid.DNA_DNA:
        return DnaParams.SANTALUCIA_1998
    return RnaParams.CHEN_2012 if hybrid is Hybrid.RNA_RNA else RnaDnaParams.SUGIMOTO_1995


def _check_params(hybrid: Hybrid, params: Params) -> None:
    expected = {Hybrid.DNA_DNA: DnaParams, Hybrid.RNA_RNA: RnaParams}.get(hybrid, RnaDnaParams)
    if not isinstance(params, expected):
        raise ValueError(f"{PARAM_LABELS[params]} parameters do not apply to {hybrid.value}")


@dataclass(frozen=True)
class _Biopython:
    """Arguments for ``Tm_NN``: strands, shift and tables."""

    seq: str
    c_seq: str
    shift: int
    paired: str  # top strand of the paired region (for salt corrections)
    tables: dict[str, Table]
    # Aligned strands (``.`` for no base) and each column's position in the target layout.
    top: str
    bottom: str
    columns: tuple[int, ...]

    def locate(self, key: str) -> tuple[int, ...]:
        """Target-layout columns of the neighbour pair Biopython named in ``key``."""
        upper, lower = key.split("/")
        for i in range(len(self.top) - 1):
            a, b = self.top[i : i + 2], self.bottom[i : i + 2]
            if key in (f"{a}/{b}", f"{b[::-1]}/{a[::-1]}") or (upper, lower) == (b[::-1], a[::-1]):
                return self.columns[i], self.columns[i + 1]
        return ()


def biopython_tables(hybrid: Hybrid, params: Params) -> dict[str, Table]:
    """``Tm_NN``'s tables for a duplex type and parameter set (keys with T for U)."""
    if hybrid is Hybrid.DNA_DNA:
        assert isinstance(params, DnaParams)
        return {
            "nn_table": _DNA_TABLES[params],
            "tmm_table": MeltingTemp.DNA_TMM1,
            "imm_table": MeltingTemp.DNA_IMM1,
            "de_table": MeltingTemp.DNA_DE1,
        }
    if hybrid is Hybrid.RNA_RNA:
        assert isinstance(params, RnaParams)
        return {
            "nn_table": _RNA_TABLES[params],
            "tmm_table": _NO_TABLE,
            "imm_table": _RNA_INOSINE_TABLE,
            "de_table": MeltingTemp.RNA_DE1,
        }
    assert isinstance(params, RnaDnaParams)
    nn, imm = _HYBRID_TABLES[params]
    # Terminal mismatches and dangling ends are rejected earlier.
    return {"nn_table": nn, "tmm_table": _NO_TABLE, "imm_table": imm, "de_table": _NO_TABLE}


def _biopython_args(
    oligo: str,
    target: str,
    hybrid: Hybrid,
    params: Params,
    loops: Sequence[tuple[int, int]] = (),
    bulged: Collection[int] = (),
) -> _Biopython:
    """``target`` is a ``len(oligo) + 2`` layout; ``bulged`` oligo positions
    are left out, so the pairs around a bulge stack on each other."""
    top = "." + oligo.replace("U", "T") + "."
    bottom = target.replace("U", "T").replace(GAP, ".")
    kept = [
        (a, b, c)
        for c, (a, b) in enumerate(zip(top, bottom, strict=True))
        if (a != "." or b != ".") and c - 1 not in bulged
    ]
    if hybrid is Hybrid.DNA_RNA:  # Biopython's hybrid tables want the RNA strand on top.
        kept = [(b, a, c) for a, b, c in reversed(kept)]
    cols = [(a, b) for a, b, _ in kept]
    seq = "".join(a for a, _ in cols)
    c_seq = "".join(b for _, b in cols)
    lead = len(seq) - len(seq.lstrip(".")) - (len(c_seq) - len(c_seq.lstrip(".")))
    paired = "".join(a for a, b in cols if "." not in (a, b))
    tables = biopython_tables(hybrid, params)
    if loops:
        # Steps inside internal loops count zero (measured ones are subtracted later).
        steps = (_mismatch_step(oligo, target, k) for i, j in loops for k in range(i, j))
        unmeasured = {key: (0.0, 0.0) for key, value in steps if value is None}
        tables["imm_table"] = {**tables["imm_table"], **unmeasured}
    return _Biopython(
        seq.strip("."),
        c_seq.strip("."),
        lead,
        paired,
        tables,
        seq,
        c_seq,
        tuple(c for _, _, c in kept),
    )


def table_step(tables: Mapping[str, Table], key: str) -> tuple[float, float]:
    """ΔH and ΔS of a neighbour pair, looked up as ``Tm_NN`` does."""
    for table in (tables["imm_table"], tables["nn_table"]):
        for k in (key, key[::-1]):
            if k in table:
                return table[k]
    raise KeyError(key)


def bulge_value(
    closing: tuple[str, str, str, str], strand: str, bases: str, nn_table: Table
) -> tuple[float, float]:
    """ΔH and ΔS of a DNA/DNA bulge, closing pairs and stacking included.

    ``closing`` is (oligo left, oligo right, target left, target right): the
    bases of the closing pairs, oligo 5'→3'. A single-base bulge is Tanaka et
    al.'s (2004) measured value for the whole region. A longer one is
    SantaLucia & Hicks' (2004) initiation plus the terminal A·T penalty for
    each A·T closing pair, without stacking across the bulge.
    """
    o_left, o_right, t_left, t_right = closing
    if len(bases) == 1:  # read 5'→3' along the bulged strand
        return TANAKA_BULGE[
            o_left + bases + o_right if strand == "oligo" else t_right + bases + t_left
        ]
    dh, ds = 0.0, -1000 * bulge_dg37(len(bases)) / _T37
    at_h, at_s = nn_table["init_A/T"]
    for base in (o_left, o_right):
        if base in "AT":
            dh, ds = dh + at_h, ds + at_s
    return dh, ds


def bulge_terms(
    oligo: str, layout: str, bulge: Bulge, tables: Mapping[str, Table]
) -> tuple[float, float]:
    """ΔH and ΔS a DNA/DNA bulge adds to the duplex without it, in which
    Biopython stacks the two closing pairs on each other."""
    closing = (
        oligo[bulge.left],
        oligo[bulge.right],
        layout[bulge.left + 1],
        layout[bulge.right + 1],
    )
    h, s = bulge_value(closing, bulge.strand, bulge.bases, tables["nn_table"])
    stack_h, stack_s = table_step(tables, f"{closing[0]}{closing[1]}/{closing[2]}{closing[3]}")
    return h - stack_h, s - stack_s


_NEIGHBOURS = re.compile(r"neighbors '([^']*)'")


def _tm_nn(args: _Biopython, hybrid: Hybrid, params: Params, molar: float, sym: bool) -> float:
    """Salt-free ``Tm_NN`` (°C) at strand concentration term ``molar``."""
    try:
        return float(
            _bio_tm_nn(
                args.seq,
                c_seq=args.c_seq,
                shift=args.shift,
                dnac1=molar * 1e9,
                dnac2=0,
                selfcomp=sym,
                saltcorr=0,
                **args.tables,
            )
        )
    except ValueError as exc:
        match = _NEIGHBOURS.search(str(exc))
        if not match:
            raise
        key = match.group(1)
        raise BindingSiteError(_missing_parameters(key, hybrid, params), args.locate(key)) from None
    except ZeroDivisionError:
        raise ValueError("This duplex has no defined melting temperature") from None


def _missing_parameters(key: str, hybrid: Hybrid, params: Params) -> str:
    rna = hybrid is Hybrid.RNA_RNA
    top, bottom = (_chemistry(x, rna).replace(".", "·") for x in key.split("/"))
    pair = f"5′-{top}-3′ / 3′-{bottom}-5′"  # noqa: RUF001
    hint = {
        Hybrid.DNA_DNA: "DNA mismatch parameters cover internal mismatches (adjacent ones "
        "between Watson-Crick pairs as an internal loop), single terminal mismatches and "
        "one dangling base per end",
        Hybrid.RNA_RNA: "RNA/RNA parameters cover Watson-Crick pairs, I·C pairs, dangling "
        "ends and, with Chen 2012, G·U wobble pairs",
    }.get(hybrid, _hybrid_hint(params))
    return f"No {PARAM_LABELS[params]} parameters for {pair}: {hint}"


def _hybrid_hint(params: Params) -> str:
    if params is RnaDnaParams.XIANG_2022:
        return (
            "Xiang 2022 covers Watson-Crick pairs and single internal mismatches, not "
            "adjacent or terminal mismatches, unpaired ends or dangling bases"
        )
    return f"{PARAM_LABELS[params]} only covers Watson-Crick pairs"


def _check_hybrid_site(target: str, pairs: Sequence[PairKind], params: Params) -> None:
    """Reject binding-site features the RNA/DNA parameters do not cover."""
    ends = [c for c in (0, len(target) - 1) if target[c] != GAP]
    unpaired = [
        i + 1 for i, kind in enumerate(pairs) if kind in (PairKind.UNPAIRED, PairKind.BULGE)
    ]
    mismatched = [i for i, kind in enumerate(pairs) if kind is PairKind.MISMATCH]
    if params is not RnaDnaParams.XIANG_2022:
        if ends or unpaired or mismatched:
            raise BindingSiteError(
                f"{_hybrid_hint(params)}: no mismatches, unpaired ends or dangling bases",
                ends + unpaired + [i + 1 for i in mismatched],
            )
        return
    if ends or unpaired:
        raise BindingSiteError(f"{_hybrid_hint(params)}", ends + unpaired)
    terminal = [i + 1 for i in mismatched if i in (0, len(pairs) - 1)]
    if terminal:
        raise BindingSiteError(
            "Xiang 2022 has no terminal mismatch parameters: only internal mismatches", terminal
        )
    adjacent = {c for i in mismatched if i + 1 in mismatched for c in (i + 1, i + 2)}
    if adjacent:
        raise BindingSiteError(
            "Xiang 2022 only covers single mismatches, not adjacent ones", sorted(adjacent)
        )


def duplex_thermo(
    oligo: str,
    hybrid: Hybrid,
    conditions: Conditions,
    target: str = "",
    dmso_percent: float = 0.0,
    params: Params | None = None,
) -> DuplexThermo:
    """Tm and thermodynamics of a normalised oligo (see ``normalise``) on a target.

    ``target`` is a binding site as accepted by ``parse_target``.
    """
    params = params or default_params(hybrid)
    _check_params(hybrid, params)
    site = parse_target(target, oligo, hybrid)
    target = split_site(site)[0]
    pairs = classify_pairs(oligo, site, hybrid)
    if hybrid.is_hybrid:
        _check_hybrid_site(target, pairs, params)
    bulges = find_bulges(oligo, site, pairs, hybrid)
    sym = site == GAP + complement_strand(oligo, hybrid) + GAP and is_self_complementary(
        oligo, hybrid
    )
    loops = internal_loops(oligo, target, pairs, hybrid)
    bulged = {i for b in bulges if b.strand == "oligo" for i in range(b.left + 1, b.right)}
    args = _biopython_args(oligo, target, hybrid, params, loops, bulged)

    # 1/Tm = (ΔS + R ln k) / ΔH: two concentrations give ΔH and ΔS at the reference salt.
    (k1, k2) = _PROBE_MOLAR
    t1, t2 = (_tm_nn(args, hybrid, params, k, sym) + KELVIN for k in (k1, k2))
    dh = GAS_CONSTANT * math.log(k1 / k2) / (1000 * (1 / t1 - 1 / t2))
    ds = 1000 * dh / t1 - GAS_CONSTANT * math.log(k1)
    for first, last in loops:  # SantaLucia & Hicks (2004) internal loops
        for k in range(first, last):
            value = _mismatch_step(oligo, target, k)[1]
            if value:  # measured step inside the loop: Biopython counted it
                dh, ds = dh - value[0], ds - value[1]
        ds -= 1000 * internal_loop_dg37(2 * (last - first + 1)) / _T37
    for bulge in bulges:
        h, s = bulge_terms(oligo, target, bulge, args.tables)
        dh, ds = dh + h, ds + s

    rna_strand = args.paired
    if params is RnaDnaParams.BANERJEE_2020:
        gc_end = rna_strand[0] in "GC" or rna_strand[-1] in "GC"
        ds += (RNA_DNA_100MM_INIT_GC if gc_end else RNA_DNA_100MM_INIT_AU)[1]
    if hybrid is Hybrid.RNA_RNA:  # terminal I·C pairs (Wright et al. 2018)
        for base, partner in ((oligo[0], target[1]), (oligo[-1], target[-2])):
            if base == INOSINE and partner != GAP:
                dh, ds = dh + RNA_INOSINE_TERMINAL[0], ds + RNA_INOSINE_TERMINAL[1]

    strand_molar = conditions.oligo_nm / 1e9 / (1 if sym else 4)
    strands = GAS_CONSTANT * math.log(strand_molar)
    salt: dict[str, Any] = {
        "Na": conditions.monovalent_mm,
        "Mg": conditions.mg_mm,
        "dNTPs": conditions.dntp_mm,
        "seq": rna_strand,
    }
    reference = reference_sodium(hybrid, params) * 1000
    if conditions.salt_correction is SaltCorrection.VON_AHSEN:
        ds += _bio_salt_correction(method=5, **salt)
        if reference != 1000:
            ds -= _bio_salt_correction(Na=reference, method=5, seq=rna_strand)
    else:
        inverse_tm = (ds + strands) / (dh * 1000) + _bio_salt_correction(method=7, **salt)
        if reference != 1000:
            inverse_tm -= _bio_salt_correction(Na=reference, method=6, seq=rna_strand)
        ds = dh * 1000 * inverse_tm - strands
    tm = dh * 1000 / (ds + strands) - KELVIN
    return DuplexThermo(
        tm=float(_bio_chem_correction(tm, DMSO=dmso_percent, DMSOfactor=DMSO_FACTOR)),
        dh=dh,
        ds=ds,
        dg37=dh - (KELVIN + 37) * ds / 1000,
    )


def melting_curve(
    thermo: DuplexThermo,
    self_complementary: bool,
    conditions: Conditions,
    dmso_percent: float = 0.0,
    step: float = 0.5,
    span: tuple[float, float] | None = None,
) -> tuple[CurvePoint, ...]:
    """Fraction of strands in the duplex (two-state model) around Tm.

    Strands are taken as equimolar, totalling the oligo concentration, which
    is the assumption behind the C_T/4 term of the Tm equation. ``span`` is
    the temperature range (°C); by default 50 °C starting 25 °C below Tm.
    """
    ct = conditions.oligo_nm / 1e9
    shift = DMSO_FACTOR * dmso_percent
    low, high = span or curve_span(thermo.tm)
    points = []
    for i in range(round((high - low) / step) + 1):
        t = low + i * step
        kelvin = t + shift + KELVIN
        dg = thermo.dh * 1000 - kelvin * thermo.ds
        k = math.exp(max(-700.0, min(700.0, -dg / (GAS_CONSTANT * kelvin))))
        # Self-complementary: K = f / (2 C_T (1-f)^2); otherwise K = f / (C_T/2 (1-f)^2).
        a = k * (2 * ct if self_complementary else ct / 2)
        if a > 1e12:
            fraction = 1.0
        elif a < 1e-12:
            fraction = 0.0
        else:
            fraction = (2 * a + 1 - math.sqrt(4 * a + 1)) / (2 * a)
        points.append(CurvePoint(t=t, fraction=round(fraction, 5)))
    return tuple(points)


def curve_span(*tms: float) -> tuple[float, float]:
    """Temperature range (°C) for melting curves around the given Tms."""
    low = max(0.0, 5 * math.floor((min(tms) - 25) / 5))
    high = min(110.0, max(low + 50, 5 * math.ceil((max(tms) + 25) / 5)))
    return low, high


def _with_partners(target: str, oligo: str, partners: Sequence[str], rna: bool) -> str:
    """``target`` with the bases facing the oligo's inosines replaced in order."""
    out = list(target)
    it = iter(partners)
    for i, b in enumerate(oligo):
        if b == INOSINE and out[i + 1] != GAP:
            out[i + 1] = _chemistry(next(it), rna)
    return "".join(out)


def analyse_duplex(
    seq: str,
    hybrid: Hybrid = Hybrid.DNA_DNA,
    conditions: Conditions | None = None,
    opposite: str = "C",
    dmso_percent: float = 0.0,
    params: Params | None = None,
    target: str = "",
) -> DuplexAnalysis:
    """Tm, thermodynamics and melting curve of an oligo on its target.

    ``target`` is the binding site (see ``parse_target``); empty means the
    perfect complement with every inosine facing ``opposite``. ``partners``
    lists the result with every inosine facing each base that has
    parameters, keeping the rest of the binding site. ``params`` picks the
    parameter table (``default_params`` if unset).

    Raises:
        ValueError: see ``normalise`` and ``parse_target``; also on an unknown
            ``opposite`` base, a negative DMSO concentration, parameters for
            another duplex type, or pairs the parameters do not cover.
    """
    conditions = conditions or Conditions()
    params = params or default_params(hybrid)
    _check_params(hybrid, params)
    oligo = normalise(seq, hybrid)
    opposite = opposite.upper().replace("U", "T")
    if opposite not in INOSINE_PARTNERS:
        raise ValueError(f"Inosine can face {', '.join(INOSINE_PARTNERS)}, not {opposite!r}")
    if not 0 <= dmso_percent <= 50:
        raise ValueError("DMSO must be between 0 and 50 %")
    n = oligo.count(INOSINE)
    allowed = hybrid.inosine_partners
    if n and not target and opposite not in allowed:
        raise ValueError(f"RNA inosine parameters only exist for I·C pairs, not I·{_rna(opposite)}")
    site = parse_target(target, oligo, hybrid, opposite)
    layout, insertions = split_site(site)
    pairs = classify_pairs(oligo, site, hybrid)
    rna = hybrid.target_is_rna
    facing = [layout[i + 1] for i, b in enumerate(oligo) if b == INOSINE and layout[i + 1] != GAP]
    complement = GAP + complement_strand(
        oligo, hybrid, [f if f.replace("U", "T") in allowed else "C" for f in facing]
    )
    complement += GAP

    def calc(binding: str) -> DuplexThermo:
        return duplex_thermo(oligo, hybrid, conditions, binding, dmso_percent, params)

    thermo = calc(site)
    perfect = None if site == complement else calc(complement)
    partners: tuple[InosinePartner, ...] = ()
    combination_tm = None
    combinations = 0
    if facing:
        m = len(facing)
        partners = tuple(
            InosinePartner(
                b, calc(join_site(_with_partners(layout, oligo, [b] * m, rna), insertions))
            )
            for b in allowed
        )
        if 1 < m <= MAX_INOSINE_COMBINATIONS and len(allowed) > 1:
            tms = [
                calc(join_site(_with_partners(layout, oligo, c, rna), insertions)).tm
                for c in itertools.product(allowed, repeat=m)
            ]
            combinations = len(tms)
            combination_tm = Spread(min(tms), statistics.fmean(tms), max(tms))
    selfcomp = site == complement and is_self_complementary(oligo, hybrid)
    notes = []
    low, high = BANERJEE_RANGE
    if params is RnaDnaParams.BANERJEE_2020 and not low <= conditions.sodium_equivalent <= high:
        notes.append(
            "Banerjee et al. measured their parameters in 100 mM NaCl; at "
            f"{conditions.sodium_equivalent * 1000:.0f} mM Na+ equivalent the salt "
            "correction extrapolates them"
        )
    if params is RnaDnaParams.XIANG_2022:
        notes.append(XIANG_NOTE)
    if PairKind.MISMATCH in pairs:
        notes.append("Mismatch parameters are single-pair corrections: Tm is less accurate")
    loops = internal_loops(oligo, layout, pairs, hybrid)
    if loops:
        where = ", ".join(f"{i + 1}–{j + 1}" for i, j in loops)  # noqa: RUF001
        notes.append(
            f"Positions {where}: adjacent mismatches as an internal loop "
            "(SantaLucia & Hicks 2004), an untested model: Tm is a rough estimate"
        )
    bulges = find_bulges(oligo, site, pairs, hybrid)
    if any(len(b.bases) == 1 for b in bulges):
        notes.append("Single-base bulges (Tanaka et al. 2004): Tm is less accurate")
    if any(len(b.bases) > 1 for b in bulges):
        notes.append(
            "Bulges of 2+ bases (SantaLucia & Hicks 2004), an untested model: "
            "Tm is a rough estimate"
        )
    span = curve_span(thermo.tm, *([perfect.tm] if perfect else []))
    perfect_curve: tuple[CurvePoint, ...] = ()
    if perfect:
        perfect_self = is_self_complementary(oligo, hybrid)
        perfect_curve = melting_curve(perfect, perfect_self, conditions, dmso_percent, span=span)
    return DuplexAnalysis(
        oligo=oligo,
        target=layout,
        insertions=tuple(Insertion(k, v) for k, v in sorted(insertions.items())),
        site=site,
        complement=complement,
        pairs=pairs,
        mismatches=pairs.count(PairKind.MISMATCH),
        bulges=bulges,
        hybrid=hybrid,
        params=params,
        length=len(oligo),
        gc=100 * sum(b in "GC" for b in oligo) / len(oligo),
        self_complementary=selfcomp,
        opposite=opposite,
        thermo=thermo,
        perfect=perfect,
        inosines=n,
        partners=partners,
        combinations=combinations,
        combination_tm=combination_tm,
        curve=melting_curve(thermo, selfcomp, conditions, dmso_percent, span=span),
        perfect_curve=perfect_curve,
        sodium_equivalent=conditions.sodium_equivalent,
        oligo_nm=conditions.oligo_nm,
        dmso_percent=dmso_percent,
        salt_correction=conditions.salt_correction,
        notes=tuple(notes),
    )


def _rna(base: str) -> str:
    return "U" if base == "T" else base
