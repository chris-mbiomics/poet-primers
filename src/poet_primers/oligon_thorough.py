"""Thorough tests of candidate oligos: OligoN-Design's ``testThorough`` and helpers.

Ports ``testThorough``, ``selfDimer`` and ``hairPins``.

``testThorough`` (Sandin et al. 2026; GPL-3.0) counts simple self-dimers
(stretches of at least *n* complementary bases when the oligo is laid
against its own reverse), hairpins (a stretch whose reverse complement occurs
further downstream), the longest run of one base, and how many excluding
sequences an oligo still matches when 1, 2, … positions may be any base
(regular expressions with ``.``, or ``.{0,2}`` for inner positions when
indels are allowed, so a position may also be deleted or followed by an
insertion).
"""

from __future__ import annotations

import itertools
import re
from collections.abc import Sequence
from dataclasses import dataclass, field

from .sequence import reverse_complement_iupac as reverse_complement

_PAIRS = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

_IUPAC_REGEX = {
    "R": "(A|G)",
    "Y": "(C|T)",
    "S": "(G|C)",
    "W": "(A|T)",
    "K": "(G|T)",
    "M": "(A|C)",
    "B": "(C|G|T)",
    "D": "(A|G|T)",
    "H": "(A|C|T)",
    "V": "(A|C|G)",
}


# --------------------------------------------------------------------------
# selfDimer, hairPins, max consecutive bases
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class SelfDimers:
    count: int
    diagrams: tuple[tuple[str, str, str], ...] = ()


def self_dimers(sequence: str, bases: int) -> SelfDimers:
    """``selfDimerCount``: offsets at which ≥ ``bases`` positions pair with the reversed oligo."""
    length = len(sequence)
    pad = "-" * (length - bases)
    aligned = pad + sequence + pad
    iterations = len(aligned) - length + 1
    reverse = sequence[::-1]
    count = 0
    diagrams: list[tuple[str, str, str]] = []
    for i in range(iterations):
        check = "-" * i + reverse + "-" * (iterations - i - 1)
        marks = ["|" if (a, b) in _PAIRS else " " for a, b in zip(aligned, check, strict=False)]
        paired = marks.count("|")
        if paired >= bases:
            count += 1
            begin = min(i, length - bases)
            end = max(i + length, (length - bases) + length)
            diagrams.append(
                (
                    "5' " + aligned[begin:end] + " 3'",
                    "   " + "".join(marks)[begin:end] + "   ",
                    "3' " + check[begin:end] + " 5'",
                )
            )
    return SelfDimers(count, tuple(diagrams))


@dataclass(frozen=True)
class Hairpins:
    count: int
    highlights: tuple[str, ...] = ()


def hairpins(sequence: str, bases: int) -> Hairpins:
    """``hairPinCount``: stems of ≥ ``bases`` whose reverse complement lies downstream."""
    length = len(sequence)
    stems: list[str] = []
    highlights: list[str] = []
    for kmer in range(length, bases - 1, -1):
        for p in range(length):
            stem = sequence[p : p + kmer]
            rest = sequence[p + kmer :]
            rc = reverse_complement(stem)
            if rc in rest and not any(stem in s for s in stems):
                stems.append(stem)
                first = sequence.find(stem)
                forward = range(first, first + len(stem))
                back = p + kmer + rest.find(rc)
                reverse = range(back, back + len(rc))
                highlights.append(
                    "".join("*" if i in forward or i in reverse else "-" for i in range(length))
                )
    return Hairpins(len(stems), tuple(highlights))


def max_consecutive(sequence: str) -> int:
    """``maxConsecutives``: the longest run of one character."""
    best = 0
    run = 0
    previous: str | None = None
    for c in sequence:
        run = run + 1 if c == previous else 1
        best = max(best, run)
        previous = c
    return best


# --------------------------------------------------------------------------
# Mismatch search
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class MismatchPattern:
    """One ``getMismatchedOligos`` regular expression and its 1-based positions."""

    mismatches: int
    positions: tuple[int, ...]
    regex: str


def mismatch_patterns(
    oligo: str, mismatches: Sequence[int], indels: bool = True
) -> list[MismatchPattern]:
    """Every pattern with ``m`` wildcard positions, for each ``m`` (``getMismatchedOligos``).

    Patterns that come out identical are kept once (the first), as in the
    original's dict.
    """
    length = len(oligo)
    seen: set[str] = set()
    out: list[MismatchPattern] = []
    for m in mismatches:
        combos: list[tuple[int, ...]] = (
            [()] if m == 0 else list(itertools.combinations(range(1, length + 1), m))
        )
        for combo in combos:
            chars = list(oligo)
            for pos in combo:
                inner = indels and pos != 1 and pos != length
                chars[pos - 1] = ".{0,2}" if inner else "."
            regex = "".join(_IUPAC_REGEX.get(c, c) for c in chars)
            if regex in seen:
                continue
            seen.add(regex)
            out.append(MismatchPattern(m, combo, regex))
    return out


def _literal(regex: str) -> str:
    """Longest literal run of a pattern (all characters outside ``.``/groups)."""
    best = ""
    for part in re.split(r"\.\{0,2\}|\.|\([^)]*\)", regex):
        if len(part) > len(best):
            best = part
    return best


def _bases(value: float, length: int) -> int:
    """A flank/centre width: whole bases, or a fraction of the oligo length if below 1."""
    if 0 < value < 1:
        return int(length * value)
    return int(value)


def in_flanks(length: int, positions: Sequence[int], width: float) -> bool:
    """``flankCheck``: every mismatch within ``width`` of the 5' end, or every one of the 3' end."""
    bases = _bases(width, length)
    return all(p <= bases for p in positions) or all(p >= length - bases + 1 for p in positions)


def in_centre(length: int, positions: Sequence[int], width: float) -> bool:
    """``centeredCheck``: every mismatch within the central ``width`` bases."""
    bases = _bases(width, length)
    flanks = (length - bases) / 2
    return all(p > flanks for p in positions) and all(p < length - flanks + 1 for p in positions)


@dataclass(frozen=True)
class MismatchHits:
    """Hits of one mismatch count against the excluding set."""

    mismatches: int
    hits: int
    flanks: int
    centre: int
    positions: tuple[tuple[str, int], ...]  # "3,7" -> new sequences first hit at those positions
    identities: tuple[str, ...]


@dataclass(frozen=True)
class ThoroughSettings:
    """``testThorough`` options.

    ``self_dimer``/``hairpin``: minimum base pairs (0 skips the test);
    ``mismatches``: e.g. ``"1 2"`` or ``"0-3"`` (``"0"`` skips the search);
    ``flank``/``centre``: bases (or a fraction of the length below 1) for the
    flank/centre counts, 0 for none; ``indels``: inner wildcards may also be
    deleted or followed by one inserted base.
    """

    # The AutoDimer tab's default scores; testThorough's 5 and 3 flag nearly every oligo.
    self_dimer: int = 7
    hairpin: int = 4
    consecutives: bool = True
    mismatches: str = "1 2"
    flank: float = 0.0
    centre: float = 0.0
    indels: bool = True
    identity: bool = True

    def __post_init__(self) -> None:
        for label, v in (
            ("Self-dimer minimum", self.self_dimer),
            ("Hairpin minimum", self.hairpin),
            ("Flank", self.flank),
            ("Centre", self.centre),
        ):
            if v < 0:
                raise ValueError(f"{label} must not be negative")


@dataclass(frozen=True)
class ThoroughResult:
    self_dimers: SelfDimers | None
    hairpins: Hairpins | None
    max_consecutive: int | None
    mismatches: tuple[MismatchHits, ...] = field(default=())


def mismatch_hits(
    oligo: str,
    excluding: Sequence[tuple[str, str]],
    mismatches: Sequence[int],
    *,
    flank: float = 0.0,
    centre: float = 0.0,
    indels: bool = True,
) -> tuple[MismatchHits, ...]:
    """``hitsMismatchDict``: excluding sequences matched by each mismatch count's patterns.

    A sequence counts once per mismatch count, at the first pattern whose
    leftmost match is not the oligo itself. testThorough filed one-mismatch
    hits at position 2 under two mismatches; here every pattern counts under
    its own number of mismatches.
    """
    length = len(oligo)
    order = list(dict.fromkeys(mismatches))
    hit_ids: dict[int, dict[str, None]] = {m: {} for m in order}
    flank_counts = dict.fromkeys(order, 0)
    centre_counts = dict.fromkeys(order, 0)
    positions: dict[int, dict[str, int]] = {m: {} for m in order}
    for pattern in mismatch_patterns(oligo, order, indels):
        compiled = re.compile(pattern.regex)
        literal = _literal(pattern.regex)
        m = pattern.mismatches
        seen = hit_ids[m]
        new = 0
        for name, seq in excluding:
            if name in seen or (literal and literal not in seq):
                continue
            match = compiled.search(seq)
            if match is None or match.group(0) == oligo:
                continue
            seen[name] = None
            new += 1
            if in_flanks(length, pattern.positions, flank):
                flank_counts[m] += 1
            if in_centre(length, pattern.positions, centre):
                centre_counts[m] += 1
        if new:
            key = ",".join(str(p) for p in pattern.positions) or "0"
            positions[m][key] = positions[m].get(key, 0) + new
    return tuple(
        MismatchHits(
            mismatches=m,
            hits=len(hit_ids[m]),
            flanks=flank_counts[m],
            centre=centre_counts[m],
            positions=tuple(positions[m].items()),
            identities=tuple(hit_ids[m]),
        )
        for m in order
    )


def parse_numbers(text: str) -> list[int]:
    """testThorough's ``getNumersFromArgs``: ``"1 2"``, ``"0-3"`` → sorted list."""
    out: list[int] = []
    for token in text.replace(",", " ").split():
        if "-" in token:
            first, last = (int(x) for x in token.split("-", 1))
            out.extend(range(min(first, last), max(first, last) + 1))
        else:
            out.append(int(token))
    return sorted(out)


def thorough(
    oligo: str, excluding: Sequence[tuple[str, str]], settings: ThoroughSettings
) -> ThoroughResult:
    """All tests of ``testThorough`` for one oligo."""
    s = settings
    counts = parse_numbers(s.mismatches) if s.mismatches.strip() else [0]
    search = not (len(counts) == 1 and counts[0] == 0)
    return ThoroughResult(
        self_dimers=self_dimers(oligo, s.self_dimer) if s.self_dimer else None,
        hairpins=hairpins(oligo, s.hairpin) if s.hairpin else None,
        max_consecutive=max_consecutive(oligo) if s.consecutives else None,
        mismatches=(
            mismatch_hits(oligo, excluding, counts, flank=s.flank, centre=s.centre, indels=s.indels)
            if search
            else ()
        ),
    )
