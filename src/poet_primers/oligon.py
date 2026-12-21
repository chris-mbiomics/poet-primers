"""Specific probes and primers for a target group: an OligoN-Design port.

OligoN-Design (Sandin MM, Walde M, Henry N, et al. 2026, Mol Ecol Resour
26(3):e70140; https://github.com/MiguelMSandin/oligoN-design, GPL-3.0) finds
oligonucleotides that occur in most sequences of a target group and in
almost none of an excluding set, typically SSU rRNA (16S/18S) from SILVA or
PR2, for FISH probes or PCR primers. It needs no alignment: every k-mer of
the target sequences is a candidate.

This module ports the scripts of its ``oligoNdesign`` pipeline and the
thorough tests:

* :func:`select_records` (``sequenceSelect``): target/excluding sets by
  header pattern.
* :func:`find_oligos` (``findOligo``): k-mers present in at least a fraction
  of the target and at most a fraction of the excluding sequences, with
  substitution-mismatch hit counts.
* :func:`count_approximate` (``testOligo``, which runs ``agrep -c -k``):
  excluding sequences matched with up to *k* substitutions, insertions or
  deletions, without agrep (pigeonhole filter + Myers' bit-vector
  algorithm).
* :mod:`.oligon_access` (``alignOligo`` + ``rateAccess``): accessibility on the
  *S. cerevisiae* 18S / *E. coli* 16S maps of Behrens et al. 2003.
* :mod:`.oligon_thorough` (``testThorough``, ``selfDimer``, ``hairPins``).
* :func:`filter_candidates` (``filterLog``) and :func:`rank_candidates`
  (``selectLog``).
* :func:`oligon_design` (``oligoNdesign``): the whole pipeline.

Deviations from the scripts are listed in README.md ("OligoN-Design details").
"""

from __future__ import annotations

import re
import time
from bisect import bisect_right
from collections import Counter
from collections.abc import Callable, Iterable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from itertools import combinations, pairwise
from typing import TypeAlias, TypeVar

from . import oligon_access, oligon_thorough
from .dimer import primer_dimer
from .duplex import (
    XIANG_NOTE,
    DnaParams,
    Hybrid,
    Params,
    RnaDnaParams,
    RnaParams,
    duplex_thermo,
    normalise,
)
from .oligon_thorough import ThoroughResult, ThoroughSettings, parse_numbers
from .sequence import is_degenerate
from .sequence import reverse_complement_iupac as reverse_complement
from .thermo import DEFAULT_CONDITIONS, Conditions

Value: TypeAlias = "float | int | str | None"

#: Largest number of substitutions (findOligo) or edits (testOligo) searched
#: (findOligo's limit without ``--force``).
MAX_MISMATCHES = 4

#: Upper limit on candidates for the (slow) per-candidate tests.
MAX_CANDIDATES = 20_000

#: Candidates x excluding bases above which tests are split over processes.
PARALLEL_WORK = 2_000_000

_T = TypeVar("_T")
_R = TypeVar("_R")


# --------------------------------------------------------------------------
# FASTA input and sequenceSelect
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class Record:
    """One FASTA record; ``name`` is the whole header line, as OligoN-Design keys it."""

    name: str
    seq: str

    @property
    def id(self) -> str:
        return self.name.split(None, 1)[0] if self.name.strip() else ""

    @property
    def description(self) -> str:
        parts = self.name.split(None, 1)
        return parts[1].strip() if len(parts) > 1 else ""


@dataclass(frozen=True)
class FastaSet:
    """Normalised records plus the warnings OligoN-Design's ``readFasta`` prints."""

    records: tuple[Record, ...]
    warnings: tuple[str, ...] = ()

    def __len__(self) -> int:
        return len(self.records)


def parse_fasta(text: str, *, uracil: bool = True, label: str = "file") -> FastaSet:
    """Read FASTA like ``readFasta``: upper case, gaps removed, U→T.

    Repeated names keep the first position and the last sequence (a dict in
    the original); whitespace inside sequence lines is ignored.

    Raises:
        ValueError: if the text has no FASTA records.
    """
    seqs: dict[str, list[str]] = {}
    repeated = 0
    gaps = False
    has_u = False
    current: list[str] | None = None
    for raw in text.splitlines():
        if raw.startswith(">"):
            name = raw[1:].rstrip("\r\n")
            if name in seqs:
                repeated += 1
            current = seqs[name] = []
        elif current is not None:
            line = "".join(raw.split()).upper()
            if "-" in line:
                gaps = True
                line = line.replace("-", "")
            if "U" in line:
                has_u = True
                if uracil:
                    line = line.replace("U", "T")
            current.append(line)
        elif raw.strip():
            raise ValueError(f"The {label} must be in FASTA format (start with a '>' line)")
    if not seqs:
        raise ValueError(f"The {label} has no FASTA sequences")
    warnings = []
    if gaps:
        warnings.append(f"The {label} contains gaps; they were removed before the search")
    if repeated:
        warnings.append(
            f"{repeated} repeated sequence name(s) in the {label}; the last one is kept"
        )
    if has_u and uracil:
        warnings.append(f"RNA sequences in the {label} were converted to DNA (U to T)")
    records = tuple(Record(name, "".join(parts)) for name, parts in seqs.items())
    return FastaSet(records, tuple(warnings))


def select_records(
    records: Iterable[Record], patterns: Sequence[str], *, keep: bool = True
) -> tuple[Record, ...]:
    """``sequenceSelect -p``: records whose header contains any pattern.

    With ``keep=False``, the records whose header contains none of them.
    """
    pats = [p for p in patterns if p]
    if keep:
        return tuple(r for r in records if any(p in r.name for p in pats))
    return tuple(r for r in records if not any(p in r.name for p in pats))


@dataclass(frozen=True)
class TaxonCount:
    rank: int
    name: str
    sequences: int


def taxon_counts(records: Iterable[Record]) -> tuple[TaxonCount, ...]:
    """Sequences per taxon at every rank of ``;``-separated header taxonomies (SILVA style)."""
    counts: Counter[tuple[int, str]] = Counter()
    for r in records:
        for rank, name in enumerate(r.description.split(";")):
            name = name.strip()
            if name:
                counts[rank, name] += 1
    return tuple(
        TaxonCount(rank, name, n)
        for (rank, name), n in sorted(counts.items(), key=lambda kv: (kv[0][0], -kv[1], kv[0][1]))
    )


# --------------------------------------------------------------------------
# findOligo
# --------------------------------------------------------------------------


def parse_lengths(text: str) -> list[int]:
    """findOligo's ``getNumersFromArgs``, written like printer page ranges.

    ``"18,19,21-23"`` gives ``[18, 19, 21, 22, 23]``; a decreasing range such
    as ``"22-18"`` is expanded in descending order. Whitespace also separates
    entries (``"18 20"``, as on findOligo's command line).
    """
    out: list[int] = []
    try:
        for token in re.sub(r"\s*-\s*", "-", text).replace(",", " ").split():
            if "-" in token:
                first, last = (int(x) for x in token.split("-", 1))
                step = 1 if first <= last else -1
                out.extend(range(first, last + step, step))
            else:
                out.append(int(token))
    except ValueError as exc:
        raise ValueError(f"Invalid list of numbers {text!r}; use e.g. '18,20' or '18-22'") from exc
    return out


def _number_name(value: float) -> str:
    """A flank/centre width as findOligo prints it in column names."""
    return str(int(value)) if value >= 1 or value == 0 else str(value)


def _check_range(label: str, value: float | None, low: float, high: float | None = None) -> None:
    """Raises: ValueError if ``value`` (when given) lies outside ``low``..``high``."""
    if value is None:
        return
    if value < low or (high is not None and value > high):
        bound = f"between {low:g} and {high:g}" if high is not None else f"at least {low:g}"
        raise ValueError(f"{label} must be {bound}")


def _check_order(label: str, low: float | None, high: float | None) -> None:
    if low is not None and high is not None and low > high:
        raise ValueError(f"{label}: the minimum is above the maximum")


@dataclass(frozen=True)
class FindSettings:
    """``findOligo`` options.

    ``lengths``: e.g. ``"18,20"``, ``"18,19,21-23"`` or ``"22-18"`` (a
    decreasing range drops k-mers nested in longer hits). ``min_target``/``max_excluding``: fraction
    of sequences, or a number of sequences with ``*_absolute``.
    ``mismatches``: substitution counts to report (``"0"`` for none).
    ``flank``/``centre``: also count hits whose mismatches all lie within
    that many terminal/central bases (a fraction of the length below 1).
    """

    lengths: str = "18-23"
    min_target: float = 0.8
    min_target_absolute: bool = False
    max_excluding: float = 0.01
    max_excluding_absolute: bool = False
    mismatches: str = "1 2"
    flank: float = 0.0
    centre: float = 0.0
    gc_min: float | None = None
    gc_max: float | None = None

    def __post_init__(self) -> None:
        for label, v in (("GC min", self.gc_min), ("GC max", self.gc_max)):
            _check_range(label, v, 0, 1)
        _check_order("GC", self.gc_min, self.gc_max)
        _check_range("Flank", self.flank, 0)
        _check_range("Centre", self.centre, 0)


@dataclass(frozen=True)
class LengthStats:
    """``findOligo -S``: k-mers passing alternative thresholds, per length."""

    length: int
    target: tuple[tuple[str, int], ...]
    excluding: tuple[tuple[str, int], ...]


_TARGET_STEPS = (1.0, 0.95, 0.90, 0.85, 0.80, 0.75, 0.70, 0.65, 0.60, 0.55, 0.50, 0.0)
_TARGET_LABELS = tuple(f"target_{round(x * 100)}" for x in _TARGET_STEPS)
_EXCLUDING_STEPS = (0.0, 0.0001, 0.001, 0.01, 0.1, 1, 2, 3, 4, 5, 10)
_EXCLUDING_LABELS = tuple(f"excluding_{x:g}" for x in _EXCLUDING_STEPS)


@dataclass
class _Row:
    identifier: str
    sequence: str
    values: dict[str, Value]


@dataclass(frozen=True)
class FindResult:
    columns: tuple[str, ...]
    rows: tuple[tuple[str, str, tuple[Value, ...]], ...]
    stats: tuple[LengthStats, ...]


def _substitutions(oligo: str, m: int) -> dict[str, tuple[int, ...]]:
    """``getAllMismatches``: every oligo with exactly ``m`` positions changed (to A/C/G/T)."""
    out: dict[str, tuple[int, ...]] = {}
    for positions in combinations(range(1, len(oligo) + 1), m):
        variants = [oligo]
        for p in positions:
            nxt = []
            for v in variants:
                original = v[p - 1]
                for b in "ACGT":
                    if b != original:
                        nxt.append(v[: p - 1] + b + v[p:])
            variants = nxt
        for v in variants:
            out.setdefault(v, positions)
    return out


def _gc(oligo: str) -> float:
    return round((oligo.count("G") + oligo.count("C")) / len(oligo), 4)


def oligon_tm(oligo: str) -> float:
    """findOligo's Tm: Wallace rule below 14 nt, else 64.9 + 41 (GC - 16.4) / length."""
    gcs = oligo.count("G") + oligo.count("C")
    tm: float
    if len(oligo) < 14:
        tm = 2 * (oligo.count("A") + oligo.count("T")) + 4 * gcs
    else:
        tm = 64.9 + 41 * (gcs - 16.4) / len(oligo)
    return round(tm, 2)


def find_oligos(
    target: Sequence[str], excluding: Sequence[str], settings: FindSettings
) -> FindResult:
    """``findOligo``: candidate oligos with their target and excluding hits.

    Hits count k-mer occurrences, as in the original (a k-mer twice in one
    sequence counts twice).

    Raises:
        ValueError: on invalid settings or empty input.
    """
    s = settings
    lengths = parse_lengths(s.lengths)
    if not lengths or min(lengths) < 6 or max(lengths) > 100:
        raise ValueError("Oligo lengths must be between 6 and 100")
    counts = _mismatch_counts(s.mismatches)
    if not target:
        raise ValueError("The target set has no sequences")
    if not excluding:
        raise ValueError("The excluding set has no sequences")
    _check_fraction("Minimum presence in the target", s.min_target, s.min_target_absolute)
    _check_fraction(
        "Maximum presence in the excluding set", s.max_excluding, s.max_excluding_absolute
    )
    n_target, n_excluding = len(target), len(excluding)

    columns = [
        "revCom", "length", "GC", "Tm", "F35t",
        "hitsT_prop", "hitsT", "hitsE_prop", "hitsE",
    ]  # fmt: skip
    for m in counts:
        columns += [f"mismatch{m}_prop", f"mismatch{m}"]
        if s.flank:
            columns.append(f"mismatch{m}_flanks{_number_name(s.flank)}")
        if s.centre:
            columns.append(f"mismatch{m}_central{_number_name(s.centre)}")

    accepted: list[str] = []
    rows: list[tuple[str, str, tuple[Value, ...]]] = []
    stats: list[LengthStats] = []
    previous: int | None = None
    for length in lengths:
        target_kmers = Counter(
            seq[i : i + length] for seq in target for i in range(len(seq) - length + 1)
        )
        step_counts = [0] * len(_TARGET_STEPS)
        tocheck: dict[str, int] = {}
        for oligo, c in target_kmers.items():
            share = c / n_target
            if (c if s.min_target_absolute else share) >= s.min_target:
                tocheck[oligo] = c
            for i, step in enumerate(_TARGET_STEPS):
                if share == step if i == 0 else share >= step:
                    step_counts[i] += 1
        del target_kmers
        if accepted and tocheck and previous is not None and previous > length:
            nested = {a[i : i + length] for a in accepted for i in range(len(a) - length + 1)}
            tocheck = {k: v for k, v in tocheck.items() if k not in nested}
        if s.gc_min is not None or s.gc_max is not None:
            low = s.gc_min if s.gc_min is not None else 0.0
            tocheck = {
                k: v
                for k, v in tocheck.items()
                if _gc(k) >= low and (s.gc_max is None or _gc(k) <= s.gc_max)
            }
        exc_steps = [0] * len(_EXCLUDING_STEPS)
        if tocheck:
            excluding_kmers = Counter(
                seq[i : i + length] for seq in excluding for i in range(len(seq) - length + 1)
            )
            for oligo, c_target in tocheck.items():
                c_exc = excluding_kmers.get(oligo, 0)
                share = c_exc / n_excluding
                for i, step in enumerate(_EXCLUDING_STEPS):
                    if share <= step:
                        exc_steps[i] += 1
                if (c_exc if s.max_excluding_absolute else share) > s.max_excluding:
                    continue
                accepted.append(oligo)
                tm = oligon_tm(oligo)
                values: list[Value] = [
                    reverse_complement(oligo),
                    len(oligo),
                    _gc(oligo),
                    tm,
                    round((tm - 35) / 0.7, 1),
                    c_target / n_target,
                    c_target,
                    c_exc / n_excluding,
                    c_exc,
                ]
                for m in counts:
                    hits = flank_hits = centre_hits = 0
                    for variant, positions in _substitutions(oligo, m).items():
                        h = excluding_kmers.get(variant, 0)
                        hits += h
                        if s.flank and oligon_thorough.in_flanks(len(oligo), positions, s.flank):
                            flank_hits += h
                        if s.centre and oligon_thorough.in_centre(len(oligo), positions, s.centre):
                            centre_hits += h
                    values += [hits / n_excluding, hits]
                    if s.flank:
                        values.append(flank_hits)
                    if s.centre:
                        values.append(centre_hits)
                rows.append((f"oligoN{len(accepted)}", oligo, tuple(values)))
            del excluding_kmers
        stats.append(
            LengthStats(
                length,
                tuple(zip(_TARGET_LABELS, step_counts, strict=True)),
                tuple(zip(_EXCLUDING_LABELS, exc_steps, strict=True)),
            )
        )
        previous = length
    return FindResult(tuple(columns), tuple(rows), tuple(stats))


def _check_fraction(label: str, value: float, absolute: bool) -> None:
    if value < 0:
        raise ValueError(f"{label} must not be negative")
    if absolute and value != int(value):
        raise ValueError(f"{label} must be a whole number of sequences")
    if not absolute and value > 1:
        raise ValueError(f"{label} must be a fraction between 0 and 1 (or a number of sequences)")


def _mismatch_counts(text: str) -> list[int]:
    counts = parse_numbers(text) if text.strip() else [0]
    counts = list(dict.fromkeys(counts))
    if counts == [0]:
        return []
    if any(m < 1 for m in counts):
        raise ValueError("Mismatch counts must be 1 or more (or '0' for none)")
    if max(counts) > MAX_MISMATCHES:
        raise ValueError(f"At most {MAX_MISMATCHES} mismatches can be searched")
    return counts


# --------------------------------------------------------------------------
# testOligo (agrep -c -k)
# --------------------------------------------------------------------------


def _myers_min(pattern: str, text: str, limit: int) -> int:
    """Smallest edit distance of ``pattern`` to any substring of ``text`` (Myers 1999).

    Stops early once a distance of 0 is found; returns ``limit + 1`` if no
    substring is within ``limit`` edits.
    """
    m = len(pattern)
    peq: dict[str, int] = {}
    for i, c in enumerate(pattern):
        peq[c] = peq.get(c, 0) | (1 << i)
    mask = (1 << m) - 1
    high = 1 << (m - 1)
    pv, mv, score = mask, 0, m
    best = m
    for c in text:
        eq = peq.get(c, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & mask)
        mh = pv & xh
        if ph & high:
            score += 1
        elif mh & high:
            score -= 1
        ph = (ph << 1) & mask
        mh = (mh << 1) & mask
        pv = (mh | ~(xv | ph)) & mask
        mv = ph & xv
        if score < best:
            best = score
            if best == 0:
                return 0
    return best if best <= limit else limit + 1


def approximate_distances(oligo: str, excluding: Sequence[str], limit: int) -> list[int]:
    """Edit distance (capped at ``limit + 1``) of ``oligo``'s best match in each sequence.

    Any match within ``limit`` edits leaves one of ``limit + 1`` pieces of the
    oligo intact, so only windows around exact piece hits are checked.
    """
    length = len(oligo)
    none = limit + 1
    if limit >= length:
        return [0 if oligo in s else min(limit, length) for s in excluding]
    text = "\n".join(excluding)
    starts = []
    offset = 0
    for s in excluding:
        starts.append(offset)
        offset += len(s) + 1
    best = [none] * len(excluding)
    window_cache: dict[str, int] = {}
    pieces = limit + 1
    bounds = [length * i // pieces for i in range(pieces + 1)]
    for a, b in pairwise(bounds):
        piece = oligo[a:b]
        pos = text.find(piece)
        while pos >= 0:
            n = bisect_right(starts, pos) - 1
            if best[n] > 0:
                seq_start = starts[n]
                seq_end = seq_start + len(excluding[n])
                lo = max(seq_start, pos - a - limit)
                hi = min(seq_end, pos - a + length + limit)
                window = text[lo:hi]
                d = window_cache.get(window)
                if d is None:
                    d = window_cache[window] = _myers_min(oligo, window, limit)
                if d < best[n]:
                    best[n] = d
            pos = text.find(piece, pos + 1)
    return best


def count_approximate(oligo: str, excluding: Sequence[str], ks: Sequence[int]) -> dict[int, int]:
    """``testOligo``: excluding sequences with a match within ``k`` edits, for each ``k``.

    Like ``agrep -c -k``, the exact match counts too.
    """
    if not ks:
        return {}
    distances = approximate_distances(oligo, excluding, max(ks))
    return {k: sum(1 for d in distances if d <= k) for k in ks}


def _prop6(count: int, total: int) -> float:
    """testOligo's proportion: ``bc`` with ``scale=6`` truncates to 6 decimals."""
    return (count * 10**6 // total) / 10**6


# --------------------------------------------------------------------------
# filterLog
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class FilterSettings:
    """``filterLog`` thresholds; ``None`` leaves a criterion out.

    ``min_target``/``max_excluding``/``max_mismatch1``/``max_mismatch2``:
    a fraction (``*_prop`` column), or a number of sequences with
    ``absolute``. ``min_class``: weakest brightness class kept (I brightest).
    ``regions``: keep oligos touching any of these map regions (e.g. V4).
    """

    gc_min: float | None = None
    gc_max: float | None = None
    tm_min: float | None = None
    tm_max: float | None = None
    min_target: float | None = None
    max_excluding: float | None = None
    max_mismatch1: float | None = None
    max_mismatch2: float | None = None
    absolute: bool = False
    max_mismatch1_flank: int | None = None
    max_mismatch2_flank: int | None = None
    max_mismatch1_centre: int | None = None
    max_mismatch2_centre: int | None = None
    max_self_dimer: int | None = None
    max_hairpin: int | None = None
    min_class: str | None = None
    min_brightness: float | None = None
    regions: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        for label, v in (("GC min", self.gc_min), ("GC max", self.gc_max)):
            _check_range(label, v, 0, 1)
        _check_order("GC", self.gc_min, self.gc_max)
        _check_order("Tm", self.tm_min, self.tm_max)
        _check_range("Minimum brightness", self.min_brightness, 0, 1)
        share = None if self.absolute else 1
        for label, v in (
            ("Minimum in target", self.min_target),
            ("Maximum in excluded", self.max_excluding),
            ("Maximum 1-edit hits", self.max_mismatch1),
            ("Maximum 2-edit hits", self.max_mismatch2),
        ):
            _check_range(label, v, 0, share)
        for label, n in (
            ("Maximum 1-mismatch flank hits", self.max_mismatch1_flank),
            ("Maximum 2-mismatch flank hits", self.max_mismatch2_flank),
            ("Maximum 1-mismatch centre hits", self.max_mismatch1_centre),
            ("Maximum 2-mismatch centre hits", self.max_mismatch2_centre),
            ("Maximum self-dimers", self.max_self_dimer),
            ("Maximum hairpins", self.max_hairpin),
        ):
            _check_range(label, n, 0)

    @property
    def active(self) -> bool:
        return any(
            getattr(self, f) is not None
            for f in self.__dataclass_fields__
            if f not in ("absolute", "regions")
        ) or bool(self.regions)


def _last_column(columns: Sequence[str], test: Callable[[str], bool]) -> str | None:
    """filterLog picks the last matching column in table order."""
    found = None
    for c in columns:
        if test(c):
            found = c
    return found


def filter_candidates(
    columns: Sequence[str], rows: Sequence[Mapping[str, Value]], settings: FilterSettings
) -> list[bool]:
    """Which rows pass ``filterLog``'s criteria.

    Raises:
        ValueError: on an unknown class or region, or a criterion whose
            column is missing.
    """
    s = settings
    tests: list[Callable[[Mapping[str, Value]], bool]] = []

    def need(column: str | None, label: str) -> str:
        if column is None or column not in columns:
            raise ValueError(f"Cannot filter on {label}: that test was not run")
        return column

    def num(row: Mapping[str, Value], column: str) -> float | None:
        v = row.get(column)
        return float(v) if isinstance(v, (int, float)) else None

    def at_least(column: str, threshold: float) -> Callable[[Mapping[str, Value]], bool]:
        return lambda r: (v := num(r, column)) is not None and v >= threshold

    def at_most(column: str, threshold: float) -> Callable[[Mapping[str, Value]], bool]:
        return lambda r: (v := num(r, column)) is not None and v <= threshold

    if s.gc_min is not None:
        tests.append(at_least(need("GC", "GC content"), s.gc_min))
    if s.gc_max is not None:
        tests.append(at_most(need("GC", "GC content"), s.gc_max))
    if s.tm_min is not None:
        tests.append(at_least(need("Tm", "Tm"), s.tm_min))
    if s.tm_max is not None:
        tests.append(at_most(need("Tm", "Tm"), s.tm_max))
    if s.min_target is not None:
        col = "hitsT" if s.absolute else "hitsT_prop"
        tests.append(at_least(need(col, "target hits"), s.min_target))
    if s.max_excluding is not None:
        col = "hitsE" if s.absolute else "hitsE_prop"
        tests.append(at_most(need(col, "excluding hits"), s.max_excluding))
    for m, limit in ((1, s.max_mismatch1), (2, s.max_mismatch2)):
        if limit is None:
            continue
        absolute = s.absolute

        def pick(c: str, m: int = m, absolute: bool = absolute) -> bool:
            return (
                c.startswith(f"mismatch{m}")
                and c.endswith("_prop") != absolute
                and "flanks" not in c
                and "central" not in c
                and "center" not in c
            )

        tests.append(at_most(need(_last_column(columns, pick), f"{m}-mismatch hits"), limit))
    for m, kind, limit in (
        (1, "flanks", s.max_mismatch1_flank),
        (2, "flanks", s.max_mismatch2_flank),
        (1, "central", s.max_mismatch1_centre),
        (2, "central", s.max_mismatch2_centre),
    ):
        if limit is None:
            continue
        words = ("flanks",) if kind == "flanks" else ("central", "center")

        def pick_kind(c: str, m: int = m, words: tuple[str, ...] = words) -> bool:
            return c.startswith(f"mismatch{m}") and any(w in c for w in words)

        tests.append(
            at_most(need(_last_column(columns, pick_kind), f"{m}-mismatch {kind} hits"), limit)
        )
    if s.max_self_dimer is not None:
        tests.append(at_most(need("self-dimer_count", "self-dimers"), s.max_self_dimer))
    if s.max_hairpin is not None:
        tests.append(at_most(need("hairpin_count", "hairpins"), s.max_hairpin))
    if s.min_class is not None:
        if s.min_class not in oligon_access.CLASSES:
            raise ValueError(f"Unknown brightness class {s.min_class!r} (I to VI)")
        allowed = set(oligon_access.CLASSES[: oligon_access.CLASSES.index(s.min_class) + 1])
        need("class", "brightness class")
        tests.append(lambda r: r.get("class") in allowed)
    if s.min_brightness is not None:
        tests.append(at_least(need("average_brightness", "brightness"), s.min_brightness))
    if s.regions:
        wanted = set(s.regions)
        need("region", "region")
        tests.append(lambda r: bool(wanted & set(str(r.get("region") or "").split("-"))))
    return [all(t(r) for t in tests) for r in rows]


# --------------------------------------------------------------------------
# selectLog
# --------------------------------------------------------------------------

_ORDERING = {
    "length": "ascending",
    "hitsT_prop": "descending",
    "hitsT": "descending",
    "hitsE_prop": "ascending",
    "hitsE": "ascending",
    "mismatch": "ascending",
    "brightness": "descending",
    "self-dimer_count": "ascending",
    "hairpin_count": "ascending",
    "max_consecutive": "ascending",
}

#: selectLog's ``-T`` (thorough) column set.
THOROUGH_COLUMNS = (
    "length", "hitsT", "hitsE", "average_brightness", "self-dimer_count",
    "hairpin_count", "max_consecutive", "mismatch1_thorough", "mismatch2_thorough",
)  # fmt: skip


def default_order(column: str) -> str:
    """selectLog's default direction for a column.

    Raises:
        ValueError: for columns selectLog has no default for.
    """
    if column in _ORDERING:
        return _ORDERING[column]
    if "mismatch" in column:
        return "ascending"
    if "brightness" in column:
        return "descending"
    raise ValueError(f"No default ranking order for column {column!r}; give one explicitly")


def competition_ranks(values: Sequence[float], descending: bool) -> list[int]:
    """selectLog's ``rank``: 1-based, ties share the lowest rank."""
    ordered = sorted(values, reverse=descending)
    first: dict[float, int] = {}
    for i, v in enumerate(ordered):
        first.setdefault(v, i + 1)
    return [first[v] for v in values]


@dataclass(frozen=True)
class RankSettings:
    """``selectLog`` options.

    ``columns``: space-separated column names (empty: OligoN-Design's
    pipeline choice for the tests that ran). ``orders``: ``ascending``/
    ``descending`` (or ``a``/``d``) per column (empty: selectLog's defaults).
    ``weights``: per column, for a weighted mean (empty: arithmetic mean).
    ``number``: how many of the best to report.
    """

    columns: str = ""
    orders: str = ""
    weights: str = ""
    number: int = 4

    def __post_init__(self) -> None:
        _check_range("Best oligos", self.number, 1)


@dataclass(frozen=True)
class RankColumn:
    column: str
    order: str
    weight: float


def resolve_ranking(
    settings: RankSettings, available: Sequence[str], auto: Sequence[str]
) -> list[RankColumn]:
    """Columns, directions and weights for :func:`rank_candidates`.

    Raises:
        ValueError: on unknown columns or mismatched list lengths.
    """
    columns = settings.columns.split() or [c for c in auto if c in available]
    if not columns:
        raise ValueError("No columns to rank by")
    for c in columns:
        if c not in available:
            raise ValueError(f"Column {c!r} is not in the results")
    orders_in = settings.orders.split()
    if orders_in and orders_in != ["defaults"]:
        if len(orders_in) != len(columns):
            raise ValueError(f"{len(columns)} ranking columns but {len(orders_in)} orders")
        orders = []
        for o in orders_in:
            if o in ("a", "ascending"):
                orders.append("ascending")
            elif o in ("d", "descending"):
                orders.append("descending")
            else:
                raise ValueError(f"Ranking order must be ascending or descending, not {o!r}")
    else:
        orders = [default_order(c) for c in columns]
    weights_in = settings.weights.replace(",", " ").split()
    if weights_in:
        if len(weights_in) != len(columns):
            raise ValueError(f"{len(columns)} ranking columns but {len(weights_in)} weights")
        try:
            weights = [float(w) for w in weights_in]
        except ValueError as exc:
            raise ValueError("Ranking weights must be numbers") from exc
        if sum(weights) <= 0:
            raise ValueError("Ranking weights must add up to more than 0")
    else:
        weights = [1.0] * len(columns)
    return [RankColumn(c, o, w) for c, o, w in zip(columns, orders, weights, strict=True)]


def rank_candidates(
    rows: Sequence[Mapping[str, Value]], ranking: Sequence[RankColumn]
) -> list[int]:
    """selectLog: rank each column, average the ranks, and rank the averages.

    Columns are ranked numerically (selectLog compared them as text, so
    ``"10"`` ranked before ``"9"``); missing values rank last.
    """
    if not rows:
        return []
    per_column = []
    for rc in ranking:
        descending = rc.order == "descending"
        worst = float("-inf") if descending else float("inf")
        values = []
        for r in rows:
            v = r.get(rc.column)
            values.append(float(v) if isinstance(v, (int, float)) else worst)
        per_column.append(competition_ranks(values, descending))
    total = sum(rc.weight for rc in ranking)
    means = [
        sum(rc.weight * ranks[i] for rc, ranks in zip(ranking, per_column, strict=True)) / total
        for i in range(len(rows))
    ]
    return competition_ranks(means, descending=False)


# --------------------------------------------------------------------------
# The pipeline (oligoNdesign)
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class TestSettings:
    """``testOligo``: edit counts (substitutions, insertions, deletions); ``"0"`` skips the test."""

    __test__ = False  # not a pytest class

    mismatches: str = "1 2"


@dataclass(frozen=True)
class AccessSettings:
    """``rateAccess`` map: ``"18S"``, ``"16S"``, or ``""`` to skip the accessibility step."""

    gene: str = "18S"


@dataclass(frozen=True)
class TmSettings:
    """POET's ``Tm_NN``: the probe (the oligo's reverse complement) on the
    database strand, calculated as in the Duplex Tm tab.

    ``hybrid`` is written probe/target: by default a DNA probe on rRNA, with
    Banerjee et al. 2020's RNA/DNA parameters. The ``*_params`` field that
    matches ``hybrid`` applies. ``conditions`` gives the oligo, salt and
    dNTP concentrations and the salt correction.
    """

    hybrid: Hybrid = Hybrid.DNA_RNA
    dna_params: DnaParams = DnaParams.SANTALUCIA_1998
    rna_params: RnaParams = RnaParams.CHEN_2012
    rna_dna_params: RnaDnaParams = RnaDnaParams.BANERJEE_2020
    dmso_percent: float = 0.0
    conditions: Conditions = field(default_factory=Conditions)

    def __post_init__(self) -> None:
        if not 0 <= self.dmso_percent <= 20:
            raise ValueError("DMSO must be between 0 and 20 %")

    @property
    def params(self) -> Params:
        if self.hybrid is Hybrid.DNA_DNA:
            return self.dna_params
        return self.rna_params if self.hybrid is Hybrid.RNA_RNA else self.rna_dna_params


def probe_tm(oligo: str, settings: TmSettings) -> float:
    """``Tm_NN`` of a (non-degenerate) target-sense oligo: its probe on the target."""
    probe = normalise(reverse_complement(oligo), settings.hybrid)
    return duplex_thermo(
        probe, settings.hybrid, settings.conditions, "", settings.dmso_percent, settings.params
    ).tm


@dataclass(frozen=True)
class OligoNSettings:
    """Everything :func:`oligon_design` runs.

    The defaults follow ``oligoNdesign``: substitution mismatches are not
    counted by findOligo (``-n 0``) because testOligo counts indel-tolerant
    hits instead; ``thorough`` runs testThorough on the ``max_thorough``
    best candidates that pass the filter and ranks them with selectLog's
    thorough column set.
    """

    find: FindSettings = field(default_factory=lambda: FindSettings(mismatches="0"))
    test: TestSettings = field(default_factory=TestSettings)
    access: AccessSettings = field(default_factory=AccessSettings)
    filter: FilterSettings = field(default_factory=FilterSettings)
    thorough: bool = False
    thorough_settings: ThoroughSettings = field(default_factory=ThoroughSettings)
    max_thorough: int = 20
    rank: RankSettings = field(default_factory=RankSettings)
    tm: TmSettings = field(default_factory=TmSettings)


DEFAULT_SETTINGS = OligoNSettings()


@dataclass(frozen=True)
class Candidate:
    """One candidate oligo with every column of the log, plus POET's own analysis."""

    identifier: str
    sequence: str
    values: dict[str, Value]
    passed_filter: bool = True
    rank: int | None = None
    thorough: ThoroughResult | None = None


@dataclass(frozen=True)
class OligoNResult:
    columns: tuple[str, ...]
    candidates: tuple[Candidate, ...]
    best: tuple[str, ...]
    ranking: tuple[RankColumn, ...]
    target_sequences: int
    excluding_sequences: int
    stats: tuple[LengthStats, ...]
    access_method: str = ""
    mafft: str = ""
    thorough_tested: int = 0
    warnings: tuple[str, ...] = ()
    timings: tuple[tuple[str, float], ...] = ()


#: Columns POET adds to the log (after OligoN-Design's).
POET_COLUMNS = ("Tm_NN", "dimer_dG", "probe_dimer_dG")


def _chunked(items: Sequence[_T], n: int) -> list[list[_T]]:
    n = max(1, min(n, len(items)))
    return [list(items[i::n]) for i in range(n)]


def _parallel(
    fn: Callable[[list[_T], tuple[str, ...]], list[_R]],
    items: Sequence[_T],
    shared: tuple[str, ...],
    workers: int,
    work: int,
) -> list[_R]:
    """Apply ``fn`` to chunks of ``items``, in worker processes when the job is big."""
    if workers <= 1 or work < PARALLEL_WORK or len(items) < 2:
        return fn(list(items), shared)
    from .universal import _mp_context

    chunks = _chunked(items, workers)
    with ProcessPoolExecutor(len(chunks), mp_context=_mp_context()) as executor:
        parts = list(executor.map(fn, chunks, [shared] * len(chunks)))
    # undo the round-robin split
    out: list[_R | None] = [None] * len(items)
    for c, part in enumerate(parts):
        for j, r in enumerate(part):
            out[c + j * len(chunks)] = r
    return [r for r in out if r is not None]


def _test_chunk(
    job: list[tuple[str, tuple[int, ...]]], excluding: tuple[str, ...]
) -> list[dict[int, int]]:
    return [count_approximate(oligo, excluding, ks) for oligo, ks in job]


def _thorough_chunk(
    job: list[tuple[str, ThoroughSettings]], flat: tuple[str, ...]
) -> list[ThoroughResult]:
    pairs = list(zip(flat[0::2], flat[1::2], strict=True))
    return [oligon_thorough.thorough(oligo, pairs, s) for oligo, s in job]


def _poet_values(oligo: str, conditions: Conditions, tm_settings: TmSettings) -> list[Value]:
    if is_degenerate(oligo):
        return [None, None, None]
    tm = round(probe_tm(oligo, tm_settings), 2)
    dg = round(primer_dimer(oligo, oligo, conditions, full=True).dg, 2)
    probe = reverse_complement(oligo)
    probe_dg = round(primer_dimer(probe, probe, conditions, full=True).dg, 2)
    return [tm, dg, probe_dg]


def auto_rank_columns(columns: Sequence[str], thorough: bool) -> list[str]:
    """oligoNdesign's ranking columns for the tests that ran (``-T`` set with thorough)."""
    if thorough:
        return [c for c in THOROUGH_COLUMNS if c in columns]
    auto = ["hitsT", "hitsE"]
    indel = [c for c in columns if c.startswith("mismatch") and c.endswith("_indel")]
    subs = [c for c in columns if c.startswith("mismatch") and c[len("mismatch") :].isdigit()]
    auto += indel or subs
    if "average_brightness" in columns:
        auto.append("average_brightness")
    return auto


def oligon_design(
    target: Sequence[Record],
    excluding: Sequence[Record],
    settings: OligoNSettings = DEFAULT_SETTINGS,
    *,
    conditions: Conditions = DEFAULT_CONDITIONS,
    mafft: oligon_access.Mafft | bool | None = True,
    workers: int = 1,
) -> OligoNResult:
    """Run the OligoN-Design pipeline on a target and an excluding set.

    Raises:
        ValueError: on invalid settings or input.
        RuntimeError: if MAFFT fails.
    """
    s = settings
    timings: list[tuple[str, float]] = []
    warnings: list[str] = []
    if len(target) == 1:
        warnings.append("With only 1 target sequence, specificity values might be overestimated")
    if s.tm.hybrid.is_hybrid and s.tm.rna_dna_params is RnaDnaParams.XIANG_2022:
        warnings.append(XIANG_NOTE)
    target_seqs = tuple(r.seq for r in target)
    excluding_seqs = tuple(r.seq for r in excluding)
    if s.max_thorough < 1:
        raise ValueError("Thorough testing needs at least 1 candidate")

    clock = time.perf_counter()
    found = find_oligos(target_seqs, excluding_seqs, s.find)
    timings.append(("find", time.perf_counter() - clock))
    if len(found.rows) > MAX_CANDIDATES:
        raise ValueError(
            f"{len(found.rows):,} candidates found (limit {MAX_CANDIDATES:,}); raise the minimum "
            "presence in the target or lower the maximum in the excluding set"
        )
    columns = list(found.columns)
    rows = [
        _Row(i, seq, dict(zip(found.columns, vals, strict=True))) for i, seq, vals in found.rows
    ]
    n_exc = len(excluding_seqs)
    work = len(rows) * sum(len(x) for x in excluding_seqs)

    # testOligo
    ks = _mismatch_counts(s.test.mismatches)
    if ks and rows:
        clock = time.perf_counter()
        job = [(r.sequence, tuple(ks)) for r in rows]
        results = _parallel(_test_chunk, job, excluding_seqs, workers, work)
        for r, counts in zip(rows, results, strict=True):
            for k in ks:
                r.values[f"mismatch{k}_indel_prop"] = _prop6(counts[k], n_exc)
                r.values[f"mismatch{k}_indel"] = counts[k]
        timings.append(("test", time.perf_counter() - clock))
    for k in ks:
        columns += [f"mismatch{k}_indel_prop", f"mismatch{k}_indel"]

    # alignOligo + rateAccess
    access_method = mafft_source = ""
    if s.access.gene:
        clock = time.perf_counter()
        acc_cols = oligon_access.access_columns(s.access.gene)
        rated = oligon_access.rate_access(
            target_seqs, {r.identifier: r.sequence for r in rows}, s.access.gene, mafft=mafft
        )
        access_method, mafft_source = rated.method, rated.mafft
        for r in rows:
            a = rated.ratings.get(r.identifier)
            vals: list[Value] = (
                [a.start_position, a.region, a.template_start, a.average_max, a.average_min,
                 a.average, a.bright_class]
                if a is not None
                else [None] * len(acc_cols)
            )  # fmt: skip
            r.values.update(zip(acc_cols, vals, strict=True))
        columns += acc_cols
        if access_method == "approximate":
            warnings.append(
                "MAFFT was not found: accessibility uses an approximate placement on the "
                "template (install MAFFT for OligoN-Design's exact method)"
            )
        timings.append(("access", time.perf_counter() - clock))

    # filterLog
    passed = (
        filter_candidates(columns, [r.values for r in rows], s.filter)
        if s.filter.active
        else [True] * len(rows)
    )
    pool = [i for i, ok in enumerate(passed) if ok]

    # testThorough on the best filtered candidates
    thorough_results: dict[int, ThoroughResult] = {}
    if s.thorough and pool:
        clock = time.perf_counter()
        pre = resolve_ranking(RankSettings(), columns, auto_rank_columns(columns, False))
        pre_ranks = rank_candidates([rows[i].values for i in pool], pre)
        chosen = [i for _, i in sorted(zip(pre_ranks, pool, strict=True))][: s.max_thorough]
        flat = tuple(x for rec in excluding for x in (rec.name, rec.seq))
        job2 = [(rows[i].sequence, s.thorough_settings) for i in chosen]
        results2 = _parallel(
            _thorough_chunk, job2, flat, workers, len(chosen) * sum(map(len, excluding_seqs)) * 200
        )
        thorough_results = dict(zip(chosen, results2, strict=True))
        th_cols = _thorough_columns(s.thorough_settings)
        for i, res in thorough_results.items():
            rows[i].values.update(_thorough_values(res, s.thorough_settings, n_exc))
        columns += th_cols
        pool = chosen
        timings.append(("thorough", time.perf_counter() - clock))

    # POET's probe Tm (Duplex Tm) and dimer dG
    for r in rows:
        values = _poet_values(r.sequence, conditions, s.tm)
        r.values.update(zip(POET_COLUMNS, values, strict=True))
    columns += POET_COLUMNS

    # selectLog
    ranking = resolve_ranking(s.rank, columns, auto_rank_columns(columns, s.thorough))
    if s.rank.number < 1:
        raise ValueError("Report at least 1 best oligo")
    ranks: dict[int, int] = {}
    if pool:
        for i, rnk in zip(
            pool, rank_candidates([rows[i].values for i in pool], ranking), strict=True
        ):
            ranks[i] = rnk
    best = [
        rows[i].identifier
        for i in sorted(ranks, key=lambda i: (ranks[i], i))
        if ranks[i] <= s.rank.number
    ]

    candidates = tuple(
        Candidate(
            identifier=r.identifier,
            sequence=r.sequence,
            values={c: r.values.get(c) for c in columns},
            passed_filter=passed[i],
            rank=ranks.get(i),
            thorough=thorough_results.get(i),
        )
        for i, r in enumerate(rows)
    )
    return OligoNResult(
        columns=tuple(columns),
        candidates=candidates,
        best=tuple(best),
        ranking=tuple(ranking),
        target_sequences=len(target),
        excluding_sequences=len(excluding),
        stats=found.stats,
        access_method=access_method,
        mafft=mafft_source,
        thorough_tested=len(thorough_results),
        warnings=tuple(warnings),
        timings=tuple((k, round(v, 3)) for k, v in timings),
    )


def _thorough_columns(s: ThoroughSettings) -> list[str]:
    """testThorough's ``-t`` table columns."""
    cols = []
    if s.self_dimer:
        cols.append("self-dimer_count")
    if s.hairpin:
        cols.append("hairpin_count")
    if s.consecutives:
        cols.append("max_consecutive")
    counts = parse_numbers(s.mismatches) if s.mismatches.strip() else [0]
    if counts != [0]:
        for m in dict.fromkeys(counts):
            cols += [f"mismatch{m}_thorough_prop", f"mismatch{m}_thorough"]
            if s.flank > 0:
                cols.append(f"mismatch{m}_flanks{_number_name(s.flank)}_thorough")
            if s.centre > 0:
                cols.append(f"mismatch{m}_center{_number_name(s.centre)}_thorough")
    return cols


def _thorough_values(res: ThoroughResult, s: ThoroughSettings, n_exc: int) -> dict[str, Value]:
    out: dict[str, Value] = {}
    if res.self_dimers is not None:
        out["self-dimer_count"] = len(res.self_dimers)
    if res.hairpins is not None:
        out["hairpin_count"] = len(res.hairpins)
    if res.max_consecutive is not None:
        out["max_consecutive"] = res.max_consecutive
    for h in res.mismatches:
        out[f"mismatch{h.mismatches}_thorough_prop"] = h.hits / n_exc
        out[f"mismatch{h.mismatches}_thorough"] = h.hits
        if s.flank > 0:
            out[f"mismatch{h.mismatches}_flanks{_number_name(s.flank)}_thorough"] = h.flanks
        if s.centre > 0:
            out[f"mismatch{h.mismatches}_center{_number_name(s.centre)}_thorough"] = h.centre
    return out


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------


def _cell(v: Value) -> str:
    return "" if v is None else str(v)


def to_tsv(result: OligoNResult, *, best_only: bool = False) -> str:
    """The pipeline's ``_log.tsv`` (all candidates) or ``_best.tsv`` (with a ``rank`` column)."""
    header = ["identifier", "sequence", *result.columns]
    if best_only:
        by_id = {c.identifier: c for c in result.candidates}
        chosen = [by_id[i] for i in result.best]
        header.append("rank")
    else:
        chosen = list(result.candidates)
    lines = ["\t".join(header)]
    for c in chosen:
        cells = [c.identifier, c.sequence, *(_cell(c.values.get(k)) for k in result.columns)]
        if best_only:
            cells.append(_cell(c.rank))
        lines.append("\t".join(cells))
    return "\n".join(lines) + "\n"


def to_fasta(candidates: Iterable[Candidate], *, probes: bool = False) -> str:
    """Candidates as FASTA, or their reverse complements (FISH probes) as findOligo's ``-p``."""
    if probes:
        return "".join(
            f">{c.identifier}_revCom\n{reverse_complement(c.sequence)}\n" for c in candidates
        )
    return "".join(f">{c.identifier}\n{c.sequence}\n" for c in candidates)


@dataclass(frozen=True)
class EditHits:
    """Sequences whose best match to an oligo has exactly ``edits`` edits."""

    edits: int
    names: tuple[str, ...]


@dataclass(frozen=True)
class OligoHits:
    """Which sequences one oligo (target sense) matches.

    ``target_hits``: target sequences containing it exactly (bound);
    ``target_missed``: the other target sequences.
    ``excluding_hits``: excluding sequences by edit distance of the best
    match, 0 (exact) up to ``max_edits``; sequences beyond are left out.
    Names are whole FASTA headers.
    """

    target: int
    target_hits: tuple[str, ...]
    target_missed: tuple[str, ...]
    excluding: int
    max_edits: int
    excluding_hits: tuple[EditHits, ...]


def oligo_hits(
    oligo: str, target: Sequence[Record], excluding: Sequence[Record], max_edits: int = 2
) -> OligoHits:
    """List the target sequences an oligo binds and its excluding matches by edits.

    Edits are substitutions, insertions or deletions, as testOligo counts
    them (``agrep -k``). Raises ValueError for an empty oligo or
    ``max_edits`` outside 0..MAX_MISMATCHES.
    """
    seq = "".join(oligo.split()).upper().replace("U", "T")
    if not seq:
        raise ValueError("The oligo has no sequence")
    if not 0 <= max_edits <= MAX_MISMATCHES:
        raise ValueError(f"Edits must be between 0 and {MAX_MISMATCHES}")
    distances = approximate_distances(seq, [r.seq for r in excluding], max_edits)
    groups = tuple(
        EditHits(d, tuple(r.name for r, e in zip(excluding, distances, strict=True) if e == d))
        for d in range(max_edits + 1)
    )
    return OligoHits(
        target=len(target),
        target_hits=tuple(r.name for r in target if seq in r.seq),
        target_missed=tuple(r.name for r in target if seq not in r.seq),
        excluding=len(excluding),
        max_edits=max_edits,
        excluding_hits=groups,
    )
