"""Tests for the Oligo search tab: oligo sites in a reference database."""

from __future__ import annotations

import random

import pytest

from poet_primers.oligo_search import find_sites, normalise_oligo, search_records
from poet_primers.oligon import Record, approximate_distances
from poet_primers.sequence import reverse_complement

from .helpers import random_dna

OLIGO = "ACGTACGGATCCAAGT"


def _flank(rng: random.Random, middle: str) -> str:
    return random_dna(rng, 40) + middle + random_dna(rng, 40)


def test_exact_sites_on_both_strands() -> None:
    rng = random.Random(1)
    seq = _flank(rng, OLIGO + random_dna(rng, 30) + reverse_complement(OLIGO))
    sites = [s for s in find_sites(OLIGO, seq, 0) if s.edits == 0]
    assert [(s.start, s.strand) for s in sites] == [(40, "+"), (40 + len(OLIGO) + 30, "-")]
    plus, minus = sites
    assert plus.aligned == OLIGO and plus.end == 40 + len(OLIGO)
    assert minus.aligned == reverse_complement(OLIGO)


def test_substitution_and_indels() -> None:
    rng = random.Random(2)
    sub = OLIGO[:5] + ("A" if OLIGO[5] != "A" else "C") + OLIGO[6:]
    (site,) = find_sites(OLIGO, _flank(rng, sub), 1)
    assert site.edits == 1 and site.mismatches == (45,) and site.aligned == OLIGO

    # The record lacks a base of the oligo: an insertion point, no mismatch.
    (site,) = find_sites(OLIGO, _flank(rng, OLIGO[:8] + OLIGO[9:]), 1)
    assert site.edits == 1 and len(site.insertions) == 1 and not site.mismatches
    assert site.end - site.start == len(OLIGO) - 1

    # The record has an extra base: a gap in the aligned oligo.
    (site,) = find_sites(OLIGO, _flank(rng, OLIGO[:8] + "T" + OLIGO[8:]), 1)
    assert site.edits == 1 and site.aligned.count("-") == 1 and len(site.mismatches) == 1
    assert site.aligned.replace("-", "") == OLIGO


def test_sites_agree_with_screen() -> None:
    rng = random.Random(3)
    for _ in range(200):
        oligo = random_dna(rng, rng.randint(12, 22))
        planted = list(oligo)
        for _ in range(rng.randint(0, 3)):
            planted[rng.randrange(len(planted))] = rng.choice("ACGT")
        seq = _flank(rng, "".join(planted))
        k = rng.randint(0, 3)
        sites = find_sites(oligo, seq, k)
        best = min(approximate_distances(oligo, [seq], k)[0],
                   approximate_distances(reverse_complement(oligo), [seq], k)[0])  # fmt: skip
        assert (min(s.edits for s in sites) if sites else k + 1) == best
        for s in sites:
            assert s.edits <= k
            assert len(s.aligned) == s.end - s.start


def test_search_records_sorts_and_limits() -> None:
    rng = random.Random(4)
    one = OLIGO[:3] + ("A" if OLIGO[3] != "A" else "C") + OLIGO[4:]
    records = [
        Record("r0 none", random_dna(rng, 100)),
        Record("r1 one", _flank(rng, one)),
        Record("r2 exact", _flank(rng, reverse_complement(OLIGO))),
    ]
    result = search_records(OLIGO.lower(), records, 1)
    assert result.oligo == OLIGO and result.total == 2 and result.by_edits == (1, 1)
    assert [(h.index, h.edits, h.strands, h.position) for h in result.hits] == [
        (2, 0, "-", 41),
        (1, 1, "+", 41),
    ]
    assert len(search_records(OLIGO, records, 1, limit=1).hits) == 1


@pytest.mark.parametrize(
    ("oligo", "edits", "message"),
    [("", 0, "Enter"), ("ACGTNACGTAC", 0, "only A, C"), ("ACGT", 0, "at least"),
     ("ACGTACGTAC", 5, "between"), ("ACGTACGT", 4, "too many")],
)  # fmt: skip
def test_normalise_errors(oligo: str, edits: int, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        normalise_oligo(oligo, edits)


def test_strand_filter() -> None:
    rng = random.Random(5)
    seq = _flank(rng, OLIGO + random_dna(rng, 30) + reverse_complement(OLIGO))
    assert {s.strand for s in find_sites(OLIGO, seq, 0, "+")} == {"+"}
    assert {s.strand for s in find_sites(OLIGO, seq, 0, "-")} == {"-"}
    records = [
        Record("plus", _flank(rng, OLIGO)),
        Record("minus", _flank(rng, reverse_complement(OLIGO))),
    ]
    assert [h.name for h in search_records(OLIGO, records, 0, "+").hits] == ["plus"]
    assert [h.name for h in search_records(OLIGO, records, 0, "-").hits] == ["minus"]
    assert search_records(OLIGO, records, 0).total == 2
    # A palindrome is found once with both strands, and as "-" when asked for.
    palindrome = "ACGTACGTAATTACGTACGT"
    assert reverse_complement(palindrome) == palindrome
    pal = _flank(rng, palindrome)
    assert [s.strand for s in find_sites(palindrome, pal, 0) if s.start == 40] == ["+"]
    assert [s.strand for s in find_sites(palindrome, pal, 0, "-") if s.start == 40] == ["-"]
    with pytest.raises(ValueError, match="Strands"):
        find_sites(OLIGO, seq, 0, "x")
