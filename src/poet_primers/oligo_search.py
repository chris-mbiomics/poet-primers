"""Search a reference database for an oligo (Oligo search tab).

Both strands are searched: a site on strand ``+`` holds the oligo as given on
the record's sequence, one on ``-`` its reverse complement. Edits are
substitutions, insertions or deletions, as in testOligo (``agrep -k``).
Records are first screened with :func:`oligon.approximate_distances` (the
whole database at once), then each listed record is aligned exactly.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from itertools import pairwise

from .oligon import MAX_MISMATCHES, Record, approximate_distances
from .sequence import reverse_complement

#: Most records listed by :func:`search_records` (the total is still counted).
MAX_HITS = 1000
#: Shortest oligo searched: shorter ones match nearly everything.
MIN_LENGTH = 8
#: Strand choices: ``+`` holds the oligo as given, ``-`` its reverse complement.
STRANDS = ("both", "+", "-")


@dataclass(frozen=True)
class Site:
    """One match of the oligo in a record, in top-strand coordinates.

    ``start``/``end`` are 0-based, end exclusive. ``aligned`` has one
    character per record base in ``[start, end)``: the oligo's base there in
    top-strand sense (the reverse complement's on ``-``), or ``-`` where the
    record has a base the oligo lacks. ``mismatches`` lists the record
    positions that differ (substitutions and those extra bases);
    ``insertions`` the positions before which the oligo has a base the
    record lacks (``end`` for one after the last base).
    """

    start: int
    end: int
    strand: str
    edits: int
    aligned: str
    mismatches: tuple[int, ...] = ()
    insertions: tuple[int, ...] = ()


@dataclass(frozen=True)
class SearchHit:
    """A record with at least one site; ``position`` is its best site's (1-based)."""

    index: int
    name: str
    length: int
    edits: int
    sites: int
    strands: str
    position: int


@dataclass(frozen=True)
class SearchResult:
    oligo: str
    max_edits: int
    sequences: int
    total: int
    by_edits: tuple[int, ...]
    hits: tuple[SearchHit, ...]


def normalise_oligo(text: str, max_edits: int) -> str:
    """Upper-case DNA without whitespace (U→T); checks length and ``max_edits``.

    Raises:
        ValueError: empty or non-ACGT oligo, too short, or edits out of range.
    """
    seq = "".join(text.split()).upper().replace("U", "T")
    if not seq:
        raise ValueError("Enter an oligo sequence")
    bad = sorted(set(seq) - set("ACGT"))
    if bad:
        raise ValueError(f"The oligo may contain only A, C, G and T (found {', '.join(bad)})")
    if len(seq) < MIN_LENGTH:
        raise ValueError(f"The oligo must be at least {MIN_LENGTH} bases long")
    if not 0 <= max_edits <= MAX_MISMATCHES:
        raise ValueError(f"Edits must be between 0 and {MAX_MISMATCHES}")
    if 2 * max_edits >= len(seq):
        raise ValueError(f"{max_edits} edits are too many for a {len(seq)}-base oligo")
    return seq


def _windows(pattern: str, text: str, k: int) -> list[tuple[int, int]]:
    """Merged text windows that may hold a match (pigeonhole on k + 1 pieces)."""
    m = len(pattern)
    bounds = [m * i // (k + 1) for i in range(k + 2)]
    found: list[tuple[int, int]] = []
    for a, b in pairwise(bounds):
        piece = pattern[a:b]
        pos = text.find(piece)
        while pos >= 0:
            found.append((max(0, pos - a - k), min(len(text), pos - a + m + k)))
            pos = text.find(piece, pos + 1)
    found.sort()
    merged: list[tuple[int, int]] = []
    for lo, hi in found:
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return merged


def _align(pattern: str, text: str, offset: int, k: int, strand: str) -> list[Site]:
    """Non-overlapping sites of ``pattern`` in ``text`` within ``k`` edits, best first."""
    m, n = len(pattern), len(text)
    rows = [[0] * (n + 1)]
    for i in range(1, m + 1):
        prev = rows[-1]
        row = [i] + [0] * n
        p = pattern[i - 1]
        for j in range(1, n + 1):
            row[j] = min(
                prev[j - 1] + (p != text[j - 1]),
                prev[j] + 1,
                row[j - 1] + 1,
            )
        rows.append(row)
    last = rows[m]
    ends = sorted((last[j], j) for j in range(1, n + 1) if last[j] <= k)
    taken: list[tuple[int, int]] = []
    sites: list[Site] = []
    for score, j_end in ends:
        i, j = m, j_end
        aligned: list[str] = []
        mismatches: list[int] = []
        insertions: list[int] = []
        while i > 0:
            here = rows[i][j]
            if j > 0 and here == rows[i - 1][j - 1] + (pattern[i - 1] != text[j - 1]):
                aligned.append(pattern[i - 1])
                if pattern[i - 1] != text[j - 1]:
                    mismatches.append(offset + j - 1)
                i, j = i - 1, j - 1
            elif here == rows[i - 1][j] + 1:
                insertions.append(offset + j)
                i -= 1
            else:
                aligned.append("-")
                mismatches.append(offset + j - 1)
                j -= 1
        start, end = offset + j, offset + j_end
        if start == end or any(start < b and a < end for a, b in taken):
            continue
        taken.append((start, end))
        sites.append(
            Site(
                start,
                end,
                strand,
                score,
                "".join(reversed(aligned)),
                tuple(sorted(mismatches)),
                tuple(sorted(insertions)),
            )
        )
    return sites


def _strand_sites(pattern: str, seq: str, k: int, strand: str) -> list[Site]:
    if k == 0:
        sites = []
        pos = seq.find(pattern)
        while pos >= 0:
            sites.append(Site(pos, pos + len(pattern), strand, 0, pattern))
            pos = seq.find(pattern, pos + 1)
        return sites
    sites = []
    for lo, hi in _windows(pattern, seq, k):
        sites += _align(pattern, seq[lo:hi], lo, k, strand)
    return sites


def _strand_patterns(oligo: str, strands: str) -> list[tuple[str, str]]:
    """``(pattern, strand)`` pairs searched for ``strands`` (one of :data:`STRANDS`).

    A palindromic oligo is its own reverse complement: with both strands it
    is searched once, as ``+``.
    """
    if strands not in STRANDS:
        raise ValueError(f"Strands must be one of {', '.join(STRANDS)}")
    rc = reverse_complement(oligo)
    pairs = []
    if strands != "-":
        pairs.append((oligo, "+"))
    if strands == "-" or (strands == "both" and rc != oligo):
        pairs.append((rc, "-"))
    return pairs


def find_sites(oligo: str, seq: str, max_edits: int, strands: str = "both") -> tuple[Site, ...]:
    """Every site of ``oligo`` (normalised) in ``seq`` on ``strands``, by position."""
    sites: list[Site] = []
    for pattern, strand in _strand_patterns(oligo, strands):
        sites += _strand_sites(pattern, seq, max_edits, strand)
    return tuple(sorted(sites, key=lambda s: (s.start, s.strand)))


def search_records(
    oligo: str,
    records: Sequence[Record],
    max_edits: int,
    strands: str = "both",
    *,
    limit: int = MAX_HITS,
) -> SearchResult:
    """Records holding ``oligo`` within ``max_edits`` edits, best first.

    Hits are sorted by their best site's edits, then database order; the
    first ``limit`` are listed with their sites counted.

    Raises:
        ValueError: see :func:`normalise_oligo`, or ``strands`` not in :data:`STRANDS`.
    """
    seq = normalise_oligo(oligo, max_edits)
    texts = [r.seq for r in records]
    best = [max_edits + 1] * len(texts)
    for pattern, _ in _strand_patterns(seq, strands):
        found = approximate_distances(pattern, texts, max_edits)
        best = [min(a, b) for a, b in zip(best, found, strict=True)]
    order = sorted((d, i) for i, d in enumerate(best) if d <= max_edits)
    by_edits = [0] * (max_edits + 1)
    for d, _ in order:
        by_edits[d] += 1
    hits = []
    for _, i in order[:limit]:
        record = records[i]
        sites = find_sites(seq, record.seq, max_edits, strands)
        if not sites:  # cannot happen: the screen and the alignment agree
            continue
        top = min(sites, key=lambda s: (s.edits, s.start))
        hits.append(
            SearchHit(
                index=i,
                name=record.name,
                length=len(record.seq),
                edits=top.edits,
                sites=len(sites),
                strands="".join(s for s in "+-" if any(x.strand == s for x in sites)),
                position=top.start + 1,
            )
        )
    return SearchResult(
        oligo=seq,
        max_edits=max_edits,
        sequences=len(records),
        total=len(order),
        by_edits=tuple(by_edits),
        hits=tuple(hits),
    )
