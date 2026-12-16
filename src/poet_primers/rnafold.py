"""RNA/DNA secondary structure prediction with ViennaRNA's RNAfold.

A thin wrapper around the ViennaRNA Python bindings (``import RNA``,
https://www.tbi.univie.ac.at/RNA/), doing what ``RNAfold -p --MEA`` does for
one sequence: the minimum free energy (MFE) structure and, from the partition
function, the ensemble free energy, the centroid and maximum expected
accuracy (MEA) structures, base-pair probabilities and positional entropy.
Layout coordinates for drawing each structure come from ViennaRNA too
(naview, or a circle for circular molecules).

Energy parameter sets are global state in ViennaRNA, so folding is
serialised with a lock (and Turner 2004 restored afterwards).
"""

from __future__ import annotations

import enum
import math
import re
import threading
from dataclasses import dataclass
from typing import Any

import RNA

from .sequence import parse_sequence

#: Longest sequence accepted (the partition function is O(n³) in time and
#: O(n²) in memory).
MAX_LENGTH = 3000

#: Base pairs below this probability are left out of the dot plot (RNAfold's
#: dot.ps cut-off).
MIN_PROBABILITY = 1e-5

#: ViennaRNA's standard salt concentration (mol/L), at which no correction applies.
STANDARD_SALT_MM = 1021.0

_CONSTRAINT = re.compile(r"[.|x<>()]*")
_BASES = re.compile(r"[ACGUTN]*")
_LOCK = threading.Lock()


class EnergyParams(enum.Enum):
    """ViennaRNA energy parameter sets (``RNAfold -P``)."""

    TURNER_2004 = "turner2004"
    ANDRONESCU_2007 = "andronescu2007"
    LANGDON_2018 = "langdon2018"
    TURNER_1999 = "turner1999"
    DNA_MATHEWS_2004 = "dna_mathews2004"
    DNA_MATHEWS_1999 = "dna_mathews1999"

    @property
    def is_dna(self) -> bool:
        return self.value.startswith("dna_")


_LOADERS = {
    EnergyParams.TURNER_2004: "params_load_RNA_Turner2004",
    EnergyParams.ANDRONESCU_2007: "params_load_RNA_Andronescu2007",
    EnergyParams.LANGDON_2018: "params_load_RNA_Langdon2018",
    EnergyParams.TURNER_1999: "params_load_RNA_Turner1999",
    EnergyParams.DNA_MATHEWS_2004: "params_load_DNA_Mathews2004",
    EnergyParams.DNA_MATHEWS_1999: "params_load_DNA_Mathews1999",
}


@dataclass(frozen=True)
class FoldSettings:
    """RNAfold options; defaults are RNAfold's."""

    params: EnergyParams = EnergyParams.TURNER_2004
    temperature: float = 37.0  # -T (°C)
    salt_mm: float = STANDARD_SALT_MM  # --salt (monovalent, mM)
    dangles: int = 2  # -d0 or -d2
    no_lonely_pairs: bool = False  # --noLP
    no_gu: bool = False  # --noGU
    no_closing_gu: bool = False  # --noClosingGU
    circular: bool = False  # -c
    partition: bool = True  # -p
    mea_gamma: float = 1.0  # --MEA gamma
    constraint: str = ""  # -C, dot-bracket with . | x < > ( )
    enforce_constraint: bool = False  # --enforceConstraint


@dataclass(frozen=True)
class Structure:
    """One predicted structure, with its layout for drawing."""

    kind: str  # "mfe", "centroid" or "mea"
    structure: str  # dot-bracket
    energy: float  # free energy of the structure (kcal/mol)
    coordinates: tuple[tuple[float, float], ...]
    distance: float | None = None  # centroid: mean base-pair distance to the ensemble
    accuracy: float | None = None  # MEA: expected accuracy


@dataclass(frozen=True)
class Ensemble:
    """Partition-function results."""

    free_energy: float  # ensemble free energy (kcal/mol)
    pf_structure: str  # pseudo-bracket summary of the pair probabilities
    mfe_frequency: float  # probability of the MFE structure in the ensemble
    diversity: float  # mean base-pair distance between ensemble structures
    pairs: tuple[tuple[int, int, float], ...]  # (i, j, p), 1-based, i < j, p >= MIN_PROBABILITY
    paired: tuple[float, ...]  # probability that each base is paired
    entropy: tuple[float, ...]  # positional entropy of each base


@dataclass(frozen=True)
class FoldResult:
    name: str
    sequence: str
    settings: FoldSettings
    structures: tuple[Structure, ...]  # MFE first, then centroid and MEA
    ensemble: Ensemble | None
    text: str  # RNAfold's standard output (without trailing spaces)
    version: str


def prepare_sequence(text: str, dna: bool) -> tuple[str, str]:
    """Return ``(name, sequence)`` from raw or FASTA input, in RNA (U) or DNA (T)."""
    name, seq = parse_sequence(text)
    seq = seq.upper()
    if not seq:
        raise ValueError("No sequence given")
    if not _BASES.fullmatch(seq):
        bad = sorted(set(re.sub(r"[ACGUTN]", "", seq)))
        raise ValueError(f"Unexpected character(s) in the sequence: {' '.join(bad)}")
    if len(seq) > MAX_LENGTH:
        raise ValueError(f"The sequence is too long ({len(seq)} nt; the limit is {MAX_LENGTH})")
    seq = seq.replace("U", "T") if dna else seq.replace("T", "U")
    return name or "sequence", seq


def _check(settings: FoldSettings, length: int) -> str:
    if settings.dangles not in (0, 2):
        raise ValueError("Dangles must be 0 or 2")
    if not -50 <= settings.temperature <= 150:
        raise ValueError("Temperature must be between -50 and 150 °C")
    if settings.salt_mm <= 0:
        raise ValueError("Salt concentration must be positive")
    if settings.mea_gamma <= 0:
        raise ValueError("MEA gamma must be positive")
    constraint = re.sub(r"\s", "", settings.constraint)
    if constraint:
        if not _CONSTRAINT.fullmatch(constraint):
            raise ValueError("The constraint may only contain . | x < > ( )")
        if len(constraint) != length:
            raise ValueError(
                f"The constraint has {len(constraint)} characters; the sequence has {length}"
            )
        if constraint.count("(") != constraint.count(")"):
            raise ValueError("Unbalanced brackets in the constraint")
    return constraint


def _coordinates(structure: str, circular: bool) -> tuple[tuple[float, float], ...]:
    if circular:
        points = RNA.simple_circplot_coordinates(structure)
    else:
        points = RNA.naview_xy_coordinates(structure)
    return tuple((round(p.X, 2), round(p.Y, 2)) for p in points[: len(structure)])


def _model(settings: FoldSettings) -> Any:
    md = RNA.md()
    md.temperature = settings.temperature
    md.salt = settings.salt_mm / 1000
    md.dangles = settings.dangles
    md.noLP = int(settings.no_lonely_pairs)
    md.noGU = int(settings.no_gu)
    md.noGUclosure = int(settings.no_closing_gu)
    md.circ = int(settings.circular)
    md.uniq_ML = 1  # needed for the MEA structure
    return md


def fold(text: str, settings: FoldSettings | None = None) -> FoldResult:
    """Fold one sequence (raw or FASTA; only the first record is used)."""
    settings = settings or FoldSettings()
    name, seq = prepare_sequence(text, settings.params.is_dna)
    constraint = _check(settings, len(seq))
    with _LOCK:
        getattr(RNA, _LOADERS[settings.params])()
        try:
            return _fold(name, seq, settings, constraint)
        finally:
            RNA.params_load_RNA_Turner2004()


def _fold(name: str, seq: str, settings: FoldSettings, constraint: str) -> FoldResult:
    fc = RNA.fold_compound(seq, _model(settings))
    if constraint:
        options = RNA.CONSTRAINT_DB_DEFAULT
        if settings.enforce_constraint:
            options |= RNA.CONSTRAINT_DB_ENFORCE_BP
        if not fc.hc_add_from_db(constraint, options):
            raise ValueError("ViennaRNA rejected the constraint")
    mfe_structure, mfe = fc.mfe()
    if mfe_structure is None or mfe >= 1e4:
        raise ValueError("No structure satisfies the constraint")
    mfe = round(mfe, 2)
    layout = _coordinates(mfe_structure, settings.circular)
    structures = [Structure("mfe", mfe_structure, mfe, layout)]
    lines = [f">{name}", seq, f"{mfe_structure} ({mfe:6.2f})"]
    ensemble = None
    if settings.partition:
        fc.exp_params_rescale(mfe)
        pf_structure, free_energy = fc.pf()
        free_energy = round(free_energy, 2)
        centroid, distance = fc.centroid()
        mea, accuracy = fc.MEA(settings.mea_gamma)
        centroid_energy = round(fc.eval_structure(centroid), 2)
        mea_energy = round(fc.eval_structure(mea), 2)
        structures += [
            Structure(
                "centroid",
                centroid,
                centroid_energy,
                _coordinates(centroid, settings.circular),
                distance=round(distance, 2),
            ),
            Structure(
                "mea",
                mea,
                mea_energy,
                _coordinates(mea, settings.circular),
                accuracy=round(accuracy, 2),
            ),
        ]
        frequency = fc.pr_structure(mfe_structure)
        diversity = fc.mean_bp_distance()
        bpp = fc.bpp()
        n = len(seq)
        paired = [0.0] * n
        pairs = []
        for i in range(1, n + 1):
            row = bpp[i]
            for j in range(i + 1, n + 1):
                p = row[j]
                if p > 0:
                    paired[i - 1] += p
                    paired[j - 1] += p
                    if p >= MIN_PROBABILITY:
                        pairs.append((i, j, round(p, 6)))
        entropy = fc.positional_entropy()[1 : n + 1]
        ensemble = Ensemble(
            free_energy=free_energy,
            pf_structure=pf_structure,
            mfe_frequency=round(frequency, 6),
            diversity=round(diversity, 2),
            pairs=tuple(pairs),
            paired=tuple(round(min(p, 1.0), 4) for p in paired),
            entropy=tuple(max(0.0, round(e, 4)) if math.isfinite(e) else 0.0 for e in entropy),
        )
        lines += [
            f"{pf_structure} [{free_energy:6.2f}]",
            f"{centroid} {{{centroid_energy:6.2f} d={distance:.2f}}}",
            f"{mea} {{{mea_energy:6.2f} MEA={accuracy:.2f}}}",
            f" frequency of mfe structure in ensemble {frequency:g};"
            f" ensemble diversity {diversity:.2f}",
        ]
    return FoldResult(
        name=name,
        sequence=seq,
        settings=settings,
        structures=tuple(structures),
        ensemble=ensemble,
        text="\n".join(lines) + "\n",
        version=str(RNA.__version__),
    )
