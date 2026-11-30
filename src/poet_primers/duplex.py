"""Melting temperature of DNA/DNA, RNA/RNA and RNA/DNA hybrid duplexes.

An oligo (5'→3') is paired with its fully complementary target strand; the
target may be DNA or RNA. Nearest-neighbour parameters (1 M Na+):

* DNA/DNA: SantaLucia (1998) PNAS 95:1460, the same table ``thermo`` uses.
* RNA/RNA: Xia et al. (1998) Biochemistry 37:14719.
* RNA/DNA: Sugimoto et al. (1995) Biochemistry 34:11211. The table is
  asymmetric (the RNA strand is not interchangeable with the DNA strand), so
  steps are always looked up on the RNA strand, read 5'→3'.
* Inosine (DNA/DNA only): Watkins & SantaLucia (2005) Nucleic Acids Res.
  33:6258, Table 2 (internal I·C, I·A, I·T and I·G pairs). The parameters do
  not cover terminal inosines or adjacent inosines, so those are rejected.

Salt is handled as in ``thermo``: the von Ahsen et al. (2001) sodium
equivalent of the monovalent, Mg2+ and dNTP concentrations, applied with
SantaLucia's entropy correction. That correction was derived for DNA; it is
used for RNA-containing duplexes as an approximation. DMSO lowers Tm by
0.6 °C per % (v/v), the default factor of Primer3.
"""

from __future__ import annotations

import enum
import itertools
import math
import statistics
from collections.abc import Sequence
from dataclasses import dataclass

from .thermo import DH, DS, GAS_CONSTANT, KELVIN, Conditions

INOSINE = "I"

#: Bases inosine may face, in decreasing order of pair stability.
INOSINE_PARTNERS = ("C", "A", "T", "G")

#: Longest oligo accepted (nearest-neighbour models are meant for oligos).
MAX_LENGTH = 200

#: Most inosines for which every combination of opposing bases is evaluated.
MAX_INOSINE_COMBINATIONS = 6

#: Tm decrease per % (v/v) DMSO (°C); Primer3's default ``dmso_fact``.
DMSO_FACTOR = 0.6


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


def _pairs(spec: str) -> dict[str, tuple[float, float]]:
    """Parse ``step dH dS`` triples."""
    t = spec.split()
    return {t[i]: (float(t[i + 1]), float(t[i + 2])) for i in range(0, len(t), 3)}


# Xia et al. (1998), keyed by the 5'→3' step of either strand.
RNA_RNA = _pairs("""
    AA -6.82 -19.0   UU -6.82 -19.0   AU -9.38 -26.7   UA -7.69 -20.5
    CA -10.44 -26.9  UG -10.44 -26.9  GU -11.40 -29.5  AC -11.40 -29.5
    CU -10.48 -27.1  AG -10.48 -27.1  GA -12.44 -32.5  UC -12.44 -32.5
    CG -10.64 -26.7  GC -14.88 -36.9  GG -13.39 -32.7  CC -13.39 -32.7
""")
RNA_RNA_INIT = (3.61, -1.5)
RNA_RNA_TERMINAL_AU = (3.72, 10.5)

# Sugimoto et al. (1995), keyed by the 5'→3' step of the RNA strand.
RNA_DNA = _pairs("""
    AA -7.8 -21.9   AC -5.9 -12.3   AG -9.1 -23.5   AU -8.3 -23.9
    CA -9.0 -26.1   CC -9.3 -23.2   CG -16.3 -47.1  CU -7.0 -19.7
    GA -5.5 -13.5   GC -8.0 -17.1   GG -12.8 -31.9  GU -7.8 -21.6
    UA -7.8 -23.2   UC -8.6 -22.9   UG -10.4 -28.4  UU -11.5 -36.4
""")
RNA_DNA_INIT = (1.9, -3.9)

# Watkins & SantaLucia (2005) Table 2. "AI/TC" is 5'-AI-3'/3'-TC-5': inosine
# on the top strand after A, facing C. "AC/TI" has inosine on the bottom.
INOSINE_NN = _pairs("""
    AI/TC -8.9 -25.5   TI/AC -5.9 -17.4   AC/TI -8.8 -25.4   TC/AI -4.9 -13.9
    CI/GC -5.4 -13.7   GI/CC -6.8 -19.1   CC/GI -8.3 -23.8   GC/CI -5.0 -12.6
    AI/TA -8.3 -25.0   TI/AA -3.4 -11.2   AA/TI -0.7 -2.6    TA/AI -1.3 -4.6
    CI/GA 2.6 8.9      GI/CA -7.8 -21.1   CA/GI -7.0 -20.0   GA/CI -7.6 -20.2
    AI/TT 0.49 -0.7    TI/AT -6.5 -22.0   AT/TI -5.6 -18.7   TT/AI -0.8 -4.3
    CI/GT -1.0 -2.4    GI/CT -3.5 -10.6   CT/GI 0.1 -1.0     GT/CI -4.3 -12.1
    AI/TG -4.9 -15.8   TI/AG -1.9 -8.5    AG/TI 0.1 -1.8     TG/AI 1.0 1.0
    CI/GG 7.1 21.3     GI/CG -1.1 -3.2    CG/GI 5.8 16.9     GG/CI -7.6 -22.0
""")

SYMMETRY_DS = -1.4  # cal/(K mol), self-complementary duplexes

_DNA_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_RNA_COMPLEMENT = str.maketrans("ACGU", "UGCA")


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
    """Tm of an oligo hybridised to its complementary target."""

    oligo: str  # normalised, 5'→3'
    target: str  # 3'→5', aligned with ``oligo``
    hybrid: Hybrid
    length: int
    gc: float  # %GC of the oligo (inosine not counted as G/C)
    self_complementary: bool
    opposite: str  # base facing the inosines in ``thermo``
    thermo: DuplexThermo
    inosines: int
    partners: tuple[InosinePartner, ...]  # one row per opposing base
    combinations: int  # 4**inosines, or 0 if not enumerated
    combination_tm: Spread | None  # Tm over every combination of opposing bases
    curve: tuple[CurvePoint, ...]
    sodium_equivalent: float  # M
    oligo_nm: float
    dmso_percent: float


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
        if hybrid is not Hybrid.DNA_DNA:
            raise ValueError("Inosine parameters are only available for DNA/DNA duplexes")
        if seq[0] == INOSINE or seq[-1] == INOSINE:
            raise ValueError("Inosine parameters only cover internal positions, not the ends")
        if INOSINE * 2 in seq:
            raise ValueError("Adjacent inosines are not covered by the parameters")
    return seq


def target_strand(oligo: str, hybrid: Hybrid, opposite: Sequence[str]) -> str:
    """Target strand 3'→5' under the oligo; ``opposite`` gives each inosine's partner."""
    table = _RNA_COMPLEMENT if hybrid.oligo_is_rna else _DNA_COMPLEMENT
    partners = iter(opposite)
    out = [next(partners) if b == INOSINE else b.translate(table) for b in oligo]
    target = "".join(out)
    return target.replace("T", "U") if hybrid.target_is_rna else target.replace("U", "T")


def is_self_complementary(oligo: str, hybrid: Hybrid) -> bool:
    if hybrid in (Hybrid.DNA_RNA, Hybrid.RNA_DNA) or INOSINE in oligo:
        return False
    table = _RNA_COMPLEMENT if hybrid.oligo_is_rna else _DNA_COMPLEMENT
    return oligo == oligo.translate(table)[::-1]


def nearest_neighbour_sum(
    oligo: str, hybrid: Hybrid, opposite: Sequence[str]
) -> tuple[float, float]:
    """ΔH (kcal/mol) and ΔS (cal/(K mol), 1 M Na+) including initiation terms."""
    if hybrid is Hybrid.DNA_DNA:
        return _dna_dna(oligo, opposite)
    if hybrid is Hybrid.RNA_RNA:
        dh, ds = RNA_RNA_INIT
        for i in range(len(oligo) - 1):
            sdh, sds = RNA_RNA[oligo[i : i + 2]]
            dh, ds = dh + sdh, ds + sds
        for end in (oligo[0], oligo[-1]):
            if end in "AU":
                dh, ds = dh + RNA_RNA_TERMINAL_AU[0], ds + RNA_RNA_TERMINAL_AU[1]
    else:
        rna = oligo if hybrid is Hybrid.RNA_DNA else oligo.translate(_DNA_COMPLEMENT)[::-1]
        rna = rna.replace("T", "U")
        dh, ds = RNA_DNA_INIT
        for i in range(len(rna) - 1):
            sdh, sds = RNA_DNA[rna[i : i + 2]]
            dh, ds = dh + sdh, ds + sds
    if is_self_complementary(oligo, hybrid):
        ds += SYMMETRY_DS
    return dh, ds


def _dna_dna(oligo: str, opposite: Sequence[str]) -> tuple[float, float]:
    partners = iter(opposite)
    facing = [next(partners) if b == INOSINE else "" for b in oligo]
    dh = DH["init" + oligo[0]] + DH["init" + oligo[-1]]
    ds = DS["init" + oligo[0]] + DS["init" + oligo[-1]]
    for i in range(len(oligo) - 1):
        a, b = oligo[i], oligo[i + 1]
        if b == INOSINE:  # 5'-aI-3'/3'-a'X-5'
            key = f"{a}I/{a.translate(_DNA_COMPLEMENT)}{facing[i + 1]}"
        elif a == INOSINE:  # 5'-Ib-3'/3'-Xb'-5' is 5'-b'X-3'/3'-bI-5' read from the other strand
            key = f"{b.translate(_DNA_COMPLEMENT)}{facing[i]}/{b}I"
        else:
            key = ""
        if key:
            sdh, sds = INOSINE_NN[key]
        else:
            sdh, sds = DH[a + b], DS[a + b]
        dh, ds = dh + sdh, ds + sds
    return dh, ds


def duplex_thermo(
    oligo: str,
    hybrid: Hybrid,
    conditions: Conditions,
    opposite: Sequence[str] = (),
    dmso_percent: float = 0.0,
) -> DuplexThermo:
    """Tm and thermodynamics of a normalised oligo (see ``normalise``)."""
    dh, ds = nearest_neighbour_sum(oligo, hybrid, opposite)
    ds += 0.368 * (len(oligo) - 1) * math.log(conditions.sodium_equivalent)
    strands = GAS_CONSTANT * math.log(_strand_term(oligo, hybrid, conditions))
    tm = dh * 1000 / (ds + strands) - KELVIN
    return DuplexThermo(
        tm=tm - DMSO_FACTOR * dmso_percent,
        dh=dh,
        ds=ds,
        dg37=dh - (KELVIN + 37) * ds / 1000,
    )


def _strand_term(oligo: str, hybrid: Hybrid, conditions: Conditions) -> float:
    """C_T for self-complementary duplexes, C_T/4 otherwise (molar)."""
    molar = conditions.oligo_nm / 1e9
    return molar if is_self_complementary(oligo, hybrid) else molar / 4


def melting_curve(
    thermo: DuplexThermo,
    self_complementary: bool,
    conditions: Conditions,
    dmso_percent: float = 0.0,
    step: float = 0.5,
) -> tuple[CurvePoint, ...]:
    """Fraction of strands in the duplex (two-state model) around Tm.

    Strands are taken as equimolar, totalling the oligo concentration, which
    is the assumption behind the C_T/4 term of the Tm equation.
    """
    ct = conditions.oligo_nm / 1e9
    shift = DMSO_FACTOR * dmso_percent
    low = max(0.0, 5 * math.floor((thermo.tm - 25) / 5))
    high = min(110.0, low + 50)
    points = []
    for i in range(round((high - low) / step) + 1):
        t = low + i * step
        kelvin = t + shift + KELVIN
        dg = thermo.dh * 1000 - kelvin * thermo.ds
        k = math.exp(min(700.0, -dg / (GAS_CONSTANT * kelvin)))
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


def analyse_duplex(
    seq: str,
    hybrid: Hybrid = Hybrid.DNA_DNA,
    conditions: Conditions | None = None,
    opposite: str = "C",
    dmso_percent: float = 0.0,
) -> DuplexAnalysis:
    """Tm, thermodynamics and melting curve of an oligo on its target.

    ``opposite`` is the base facing every inosine in the main result; the
    other partners are listed in ``partners``.

    Raises:
        ValueError: see ``normalise``; also on an unknown ``opposite`` base
            or a negative DMSO concentration.
    """
    conditions = conditions or Conditions()
    oligo = normalise(seq, hybrid)
    opposite = opposite.upper().replace("U", "T")
    if opposite not in INOSINE_PARTNERS:
        raise ValueError(f"Inosine can face {', '.join(INOSINE_PARTNERS)}, not {opposite!r}")
    if not 0 <= dmso_percent <= 50:
        raise ValueError("DMSO must be between 0 and 50 %")
    n = oligo.count(INOSINE)

    def calc(partners: Sequence[str]) -> DuplexThermo:
        return duplex_thermo(oligo, hybrid, conditions, partners, dmso_percent)

    thermo = calc([opposite] * n)
    partners = tuple(InosinePartner(b, calc([b] * n)) for b in INOSINE_PARTNERS) if n else ()
    combination_tm = None
    combinations = 0
    if 1 < n <= MAX_INOSINE_COMBINATIONS:
        tms = [calc(c).tm for c in itertools.product(INOSINE_PARTNERS, repeat=n)]
        combinations = len(tms)
        combination_tm = Spread(min(tms), statistics.fmean(tms), max(tms))
    selfcomp = is_self_complementary(oligo, hybrid)
    return DuplexAnalysis(
        oligo=oligo,
        target=target_strand(oligo, hybrid, [opposite] * n),
        hybrid=hybrid,
        length=len(oligo),
        gc=100 * sum(b in "GC" for b in oligo) / len(oligo),
        self_complementary=selfcomp,
        opposite=opposite,
        thermo=thermo,
        inosines=n,
        partners=partners,
        combinations=combinations,
        combination_tm=combination_tm,
        curve=melting_curve(thermo, selfcomp, conditions, dmso_percent),
        sodium_equivalent=conditions.sodium_equivalent,
        oligo_nm=conditions.oligo_nm,
        dmso_percent=dmso_percent,
    )
