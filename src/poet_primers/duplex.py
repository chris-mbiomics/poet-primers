"""Melting temperature of DNA/DNA, RNA/RNA and RNA/DNA hybrid duplexes.

An oligo (5'→3') is paired with its fully complementary target strand; the
target may be DNA or RNA. Nearest-neighbour parameters:

* DNA/DNA: SantaLucia (1998) PNAS 95:1460, the same table ``thermo`` uses
  (1 M NaCl).
* RNA/RNA: Zuber et al. (2022) Nucleic Acids Res. 50:5251 (1 M NaCl), which
  refits Xia et al. (1998) and makes the terminal A·U penalty depend on the
  penultimate pair.
* RNA/DNA: either Sugimoto et al. (1995) Biochemistry 34:11211 (1 M NaCl) or
  Banerjee et al. (2020) Nucleic Acids Res. 48:12042, with the ΔS values of
  the 2021 correction (49:10708), measured in 100 mM NaCl. Both tables are
  asymmetric (the RNA strand is not interchangeable with the DNA strand), so
  steps are always looked up on the RNA strand, read 5'→3'.
* Inosine in DNA/DNA: Watkins & SantaLucia (2005) Nucleic Acids Res. 33:6258,
  Table 2 (internal I·C, I·A, I·T and I·G pairs; no terminal inosines).
* Inosine in RNA/RNA: Wright et al. (2018) Nucleic Acids Res. 46:12099,
  Table 3 (I·C pairs only, including terminal ones).
* Adjacent inosines are not covered by either set and are rejected; there
  are no inosine parameters for RNA/DNA hybrids.

Salt is handled as in ``thermo`` (von Ahsen et al. 2001 with SantaLucia's
entropy term, or Owczarzy et al. 2004/2008, as ``Conditions`` says), relative
to the salt concentration the table was measured at (1 M, or 100 mM for
Banerjee et al.). Both corrections were derived for DNA; they are used for
RNA-containing duplexes as an approximation.
DMSO lowers Tm by 0.6 °C per % (v/v), the default factor of Primer3.
"""

from __future__ import annotations

import enum
import itertools
import math
import statistics
from collections.abc import Sequence
from dataclasses import dataclass

from .thermo import (
    DH,
    DS,
    GAS_CONSTANT,
    KELVIN,
    Conditions,
    SaltCorrection,
    salt_corrected_entropy,
)

INOSINE = "I"

#: Bases inosine may face, in decreasing order of pair stability.
INOSINE_PARTNERS = ("C", "A", "T", "G")

#: Sodium-equivalent range (M) around 100 mM in which Banerjee et al. is not
#: noticeably extrapolated.
BANERJEE_RANGE = (0.05, 0.2)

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

    @property
    def is_hybrid(self) -> bool:
        return self in (Hybrid.DNA_RNA, Hybrid.RNA_DNA)

    @property
    def inosine_partners(self) -> tuple[str, ...]:
        """Bases with inosine parameters opposite an inosine in the oligo."""
        if self is Hybrid.DNA_DNA:
            return INOSINE_PARTNERS
        return ("C",) if self is Hybrid.RNA_RNA else ()


class RnaDnaParams(enum.Enum):
    """Parameter set for RNA/DNA hybrids."""

    SUGIMOTO_1995 = "sugimoto1995"  # 1 M NaCl
    BANERJEE_2020 = "banerjee2020"  # 100 mM NaCl


def _pairs(spec: str) -> dict[str, tuple[float, float]]:
    """Parse ``step dH dS`` triples."""
    t = spec.split()
    return {t[i]: (float(t[i + 1]), float(t[i + 2])) for i in range(0, len(t), 3)}


# Zuber et al. (2022) Table 1A, keyed by the 5'→3' step of either strand.
RNA_RNA = _pairs("""
    AA -7.44 -20.98   UU -7.44 -20.98   AU -8.91 -25.22   UA -9.16 -25.40
    CA -10.47 -27.08  UG -10.47 -27.08  GU -11.98 -31.37  AC -11.98 -31.37
    CU -9.34 -23.66   AG -9.34 -23.66   GA -13.75 -36.53  UC -13.75 -36.53
    CG -9.61 -23.46   GC -16.52 -42.13  GG -13.94 -34.41  CC -13.94 -34.41
""")
RNA_RNA_INIT = (4.66, 1.78)
RNA_RNA_SYMMETRY_DS = -1.38
# Terminal A·U pair, added per end on top of the end stack, depending on the
# penultimate pair. An inosine·C penultimate pair counts as G·C.
RNA_RNA_AU_END_ON_AU = (4.36, 13.35)
RNA_RNA_AU_END_ON_CG = (3.17, 8.79)

# Wright et al. (2018) Table 3: inosine (top strand) facing C in RNA. "IG/CC"
# is 5'-IG-3'/3'-CC-5'. The terminal term is added per terminal I·C pair.
RNA_INOSINE_NN = _pairs("""
    IG/CC -14.5 -39.6   IC/CG -10.6 -28.2   IA/CU -15.3 -45.7   IU/CA -7.7 -21.5
    GI/CC -16.8 -45.9   CI/GC -12.7 -35.0   AI/UC -14.2 -40.7   UI/AC -11.8 -35.0
""")
RNA_INOSINE_TERMINAL = (2.0, 6.5)

# Sugimoto et al. (1995), keyed by the 5'→3' step of the RNA strand.
RNA_DNA = _pairs("""
    AA -7.8 -21.9   AC -5.9 -12.3   AG -9.1 -23.5   AU -8.3 -23.9
    CA -9.0 -26.1   CC -9.3 -23.2   CG -16.3 -47.1  CU -7.0 -19.7
    GA -5.5 -13.5   GC -8.0 -17.1   GG -12.8 -31.9  GU -7.8 -21.6
    UA -7.8 -23.2   UC -8.6 -22.9   UG -10.4 -28.4  UU -11.5 -36.4
""")
RNA_DNA_INIT = (1.9, -3.9)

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

SYMMETRY_DS = -1.4  # cal/(K mol), self-complementary DNA duplexes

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
    rna_dna_params: RnaDnaParams | None  # set for RNA/DNA hybrids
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


def reference_sodium(hybrid: Hybrid, rna_dna: RnaDnaParams) -> float:
    """Na+ concentration (M) the parameters were measured at."""
    return 0.1 if hybrid.is_hybrid and rna_dna is RnaDnaParams.BANERJEE_2020 else 1.0


def nearest_neighbour_sum(
    oligo: str,
    hybrid: Hybrid,
    opposite: Sequence[str],
    rna_dna: RnaDnaParams = RnaDnaParams.SUGIMOTO_1995,
) -> tuple[float, float]:
    """ΔH (kcal/mol) and ΔS (cal/(K mol)) including initiation terms.

    Values are at the reference salt concentration (``reference_sodium``).
    """
    if hybrid is Hybrid.DNA_DNA:
        return _dna_dna(oligo, opposite)
    if hybrid is Hybrid.RNA_RNA:
        return _rna_rna(oligo)
    rna = oligo if hybrid is Hybrid.RNA_DNA else oligo.translate(_DNA_COMPLEMENT)[::-1]
    rna = rna.replace("T", "U")
    if rna_dna is RnaDnaParams.BANERJEE_2020:
        table = RNA_DNA_100MM
        gc_end = rna[0] in "GC" or rna[-1] in "GC"
        dh, ds = RNA_DNA_100MM_INIT_GC if gc_end else RNA_DNA_100MM_INIT_AU
    else:
        table = RNA_DNA
        dh, ds = RNA_DNA_INIT
    for i in range(len(rna) - 1):
        sdh, sds = table[rna[i : i + 2]]
        dh, ds = dh + sdh, ds + sds
    return dh, ds


def _rna_rna(oligo: str) -> tuple[float, float]:
    # Inosines in RNA always face C (the only pair with parameters).
    dh, ds = RNA_RNA_INIT
    for i in range(len(oligo) - 1):
        a, b = oligo[i], oligo[i + 1]
        if b == INOSINE:
            sdh, sds = RNA_INOSINE_NN[f"{a}I/{a.translate(_RNA_COMPLEMENT)}C"]
        elif a == INOSINE:
            sdh, sds = RNA_INOSINE_NN[f"I{b}/C{b.translate(_RNA_COMPLEMENT)}"]
        else:
            sdh, sds = RNA_RNA[a + b]
        dh, ds = dh + sdh, ds + sds
    for end, penultimate in ((oligo[0], oligo[1]), (oligo[-1], oligo[-2])):
        if end == INOSINE:
            term = RNA_INOSINE_TERMINAL
        elif end in "AU":
            term = RNA_RNA_AU_END_ON_AU if penultimate in "AU" else RNA_RNA_AU_END_ON_CG
        else:
            continue
        dh, ds = dh + term[0], ds + term[1]
    if is_self_complementary(oligo, Hybrid.RNA_RNA):
        ds += RNA_RNA_SYMMETRY_DS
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
    if is_self_complementary(oligo, Hybrid.DNA_DNA):
        ds += SYMMETRY_DS
    return dh, ds


def duplex_thermo(
    oligo: str,
    hybrid: Hybrid,
    conditions: Conditions,
    opposite: Sequence[str] = (),
    dmso_percent: float = 0.0,
    rna_dna: RnaDnaParams = RnaDnaParams.SUGIMOTO_1995,
) -> DuplexThermo:
    """Tm and thermodynamics of a normalised oligo (see ``normalise``)."""
    dh, ds = nearest_neighbour_sum(oligo, hybrid, opposite, rna_dna)
    strand_molar = _strand_term(oligo, hybrid, conditions)
    reference = reference_sodium(hybrid, rna_dna)
    ds = salt_corrected_entropy(dh, ds, oligo, strand_molar, conditions, reference)
    strands = GAS_CONSTANT * math.log(strand_molar)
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
    rna_dna: RnaDnaParams = RnaDnaParams.SUGIMOTO_1995,
) -> DuplexAnalysis:
    """Tm, thermodynamics and melting curve of an oligo on its target.

    ``opposite`` is the base facing every inosine in the main result; the
    other partners with parameters are listed in ``partners``. ``rna_dna``
    picks the parameter set for RNA/DNA hybrids.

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
    allowed = hybrid.inosine_partners
    if n and opposite not in allowed:
        raise ValueError(f"RNA inosine parameters only exist for I·C pairs, not I·{_rna(opposite)}")

    def calc(partners: Sequence[str]) -> DuplexThermo:
        return duplex_thermo(oligo, hybrid, conditions, partners, dmso_percent, rna_dna)

    thermo = calc([opposite] * n)
    partners = tuple(InosinePartner(b, calc([b] * n)) for b in allowed) if n else ()
    combination_tm = None
    combinations = 0
    if 1 < n <= MAX_INOSINE_COMBINATIONS and len(allowed) > 1:
        tms = [calc(c).tm for c in itertools.product(allowed, repeat=n)]
        combinations = len(tms)
        combination_tm = Spread(min(tms), statistics.fmean(tms), max(tms))
    selfcomp = is_self_complementary(oligo, hybrid)
    notes = []
    banerjee = hybrid.is_hybrid and rna_dna is RnaDnaParams.BANERJEE_2020
    low, high = BANERJEE_RANGE
    if banerjee and not low <= conditions.sodium_equivalent <= high:
        notes.append(
            "Banerjee et al. measured their parameters in 100 mM NaCl; at "
            f"{conditions.sodium_equivalent * 1000:.0f} mM Na+ equivalent the salt "
            "correction extrapolates them"
        )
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
        rna_dna_params=rna_dna if hybrid.is_hybrid else None,
        salt_correction=conditions.salt_correction,
        notes=tuple(notes),
    )


def _rna(base: str) -> str:
    return "U" if base == "T" else base
