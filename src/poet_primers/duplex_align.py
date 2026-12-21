"""Align an oligo to a binding strand for the Duplex Tm tab.

The binding strand is any target sequence (5'→3'); the alignment is the
most stable duplex the oligo forms with it under the same nearest-neighbour
model ``duplex`` calculates: Watson-Crick and G·U stacks, single internal
mismatches, tandem mismatches and internal loops, and (DNA/DNA) bulges in
either strand, each between Watson-Crick pairs. A dynamic programme finds
the paired region with the lowest ΔG°37 at 1 M Na⁺ (Biopython's tables,
loop and bulge initiation from ``duplex``); it is then extended over any
further Watson-Crick pairs at its ends, and each end is given the terminal
mismatch or dangling base, if the strands have one, that ``duplex_thermo``
finds most stable at the given conditions.
"""

from __future__ import annotations

import itertools
import math

from .duplex import (
    GAP,
    INOSINE,
    BindingSiteError,
    Hybrid,
    Params,
    _chemistry,
    biopython_tables,
    bulge_value,
    complement_strand,
    default_params,
    duplex_thermo,
    internal_loop_dg37,
    join_site,
)
from .thermo import KELVIN, Conditions

#: Longest binding strand accepted.
MAX_BINDING_STRAND = 1000

#: Longest run of mismatches, and largest bulge, the alignment considers.
MAX_LOOP = 6

_T37 = KELVIN + 37
_INF = math.inf

# Kinds of base pair, for the alignment.
_MATCH, _PAIR, _MISMATCH = 0, 1, 2  # _PAIR: G·U wobble or inosine


def _dg(value: tuple[float, float]) -> float:
    return value[0] - _T37 * value[1] / 1000


class _Model:
    """ΔG°37 terms (1 M Na⁺) for one oligo on one target strand."""

    def __init__(self, oligo: str, target: str, hybrid: Hybrid, params: Params) -> None:
        self.oligo = oligo.replace("U", "T")
        self.target = target.replace("U", "T")  # 3'→5', facing the oligo
        self.hybrid = hybrid
        self.tables = biopython_tables(hybrid, params)
        self.dna = hybrid is Hybrid.DNA_DNA
        comp = complement_strand(self.oligo.replace(INOSINE, "A"), Hybrid.DNA_DNA)
        self.kind = [
            [self._kind(o, c, t) for t in self.target]
            for o, c in zip(self.oligo, comp, strict=True)
        ]
        nn = self.tables["nn_table"]
        self.init = _dg(nn.get("init", (0.0, 0.0)))
        self.end = {
            "AT": _dg(nn.get("init_A/T", (0.0, 0.0))),
            "GC": _dg(nn.get("init_G/C", (0.0, 0.0))),
        }

    def _kind(self, o: str, comp: str, t: str) -> int:
        if o == INOSINE:
            return _PAIR
        if t == comp:
            return _MATCH
        if self.hybrid is Hybrid.RNA_RNA and {o, t} == {"G", "T"}:
            return _PAIR
        return _MISMATCH

    def step(self, i1: int, j1: int, i2: int, j2: int) -> float | None:
        """ΔG of the stack of pair (i1, j1) on pair (i2, j2), or None."""
        o, t = self.oligo, self.target
        if self.hybrid is Hybrid.DNA_RNA:  # RNA strand on top, as in ``duplex``
            key = f"{t[j2]}{t[j1]}/{o[i2]}{o[i1]}"
        else:
            key = f"{o[i1]}{o[i2]}/{t[j1]}{t[j2]}"
        for table in (self.tables["imm_table"], self.tables["nn_table"]):
            for k in (key, key[::-1]):
                if k in table:
                    return _dg(table[k])
        return None

    def end_cost(self, i: int) -> float:
        return self.end["AT" if self.oligo[i] in "AT" else "GC"]

    def mismatch_run(self, i: int, j: int, k: int) -> float | None:
        """ΔG from pair (i - k - 1, j - k - 1) to (i, j) across ``k`` mismatches."""
        li, lj = i - k - 1, j - k - 1
        first = self.step(li, lj, li + 1, lj + 1)
        last = self.step(i - 1, j - 1, i, j)
        if first is None or last is None:
            return None
        if k == 1:
            return first + last
        if not self.dna:
            return None
        if k == 2:  # measured tandem (G·T/G·T)?
            middle = self.step(i - 2, j - 2, i - 1, j - 1)
            if middle is not None:
                return first + middle + last
        return first + last + internal_loop_dg37(2 * k)

    def bulge(self, li: int, lj: int, i: int, j: int) -> float:
        """ΔG of a bulge closed by Watson-Crick pairs (li, lj) and (i, j)."""
        o, t = self.oligo, self.target
        if i - li > 1:
            strand, bases = "oligo", o[li + 1 : i]
        else:
            strand, bases = "target", t[lj + 1 : j]
        closing = (o[li], o[i], t[lj], t[j])
        return _dg(bulge_value(closing, strand, bases, self.tables["nn_table"]))


# DP states of a pair: stacked on the pair before it (a helix of two or more
# pairs, or across a single mismatch), or open (the first pair, or the first
# after a loop or bulge). Loops and bulges must leave a stacked pair, and the
# structure must end on one, so no pair stands alone between two of them.
_STACKED, _OPEN = 0, 1

_Node = tuple[int, int, int]


def _best_core(model: _Model) -> list[tuple[int, int]] | None:
    """Pairs (oligo, target index) of the most stable paired region, or None.

    Every pair of the result is listed, mismatches included; positions
    skipped in either strand are bulges.
    """
    n, m = len(model.oligo), len(model.target)
    kind = model.kind
    best: dict[_Node, float] = {}
    back: dict[_Node, _Node] = {}
    for i, j in itertools.product(range(n), range(m)):
        here = kind[i][j]
        if here == _MISMATCH:
            continue
        stacked: list[tuple[float, _Node]] = []
        opened: list[tuple[float, _Node]] = []
        if i and j:
            step = model.step(i - 1, j - 1, i, j)
            if step is not None:
                for state in (_STACKED, _OPEN):
                    prev = best.get((i - 1, j - 1, state))
                    if prev is not None:
                        stacked.append((prev + step, (i - 1, j - 1, state)))
        if here == _MATCH:
            for k in range(1, MAX_LOOP + 1):
                li, lj = i - k - 1, j - k - 1
                if li < 0 or lj < 0 or kind[i - k][j - k] != _MISMATCH:
                    break
                if kind[li][lj] != _MATCH:
                    continue
                cost = model.mismatch_run(i, j, k)
                if cost is None:
                    continue
                states = (_STACKED, _OPEN) if k == 1 else (_STACKED,)
                for state in states:
                    prev = best.get((li, lj, state))
                    if prev is not None:
                        (stacked if k == 1 else opened).append((prev + cost, (li, lj, state)))
            if model.dna:
                for k in range(1, MAX_LOOP + 1):
                    for li, lj in ((i - k - 1, j - 1), (i - 1, j - k - 1)):
                        prev = best.get((li, lj, _STACKED))
                        if prev is not None and kind[li][lj] == _MATCH:
                            cost = prev + model.bulge(li, lj, i, j)
                            opened.append((cost, (li, lj, _STACKED)))
        if stacked:
            best[(i, j, _STACKED)], back[(i, j, _STACKED)] = min(stacked)
        start = model.init + model.end_cost(i) if here == _MATCH else _INF
        if opened and min(opened)[0] < start:
            best[(i, j, _OPEN)], back[(i, j, _OPEN)] = min(opened)
        elif start < _INF:
            best[(i, j, _OPEN)] = start
    ends = [
        (cost + model.end_cost(i), (i, j, state))
        for (i, j, state), cost in best.items()
        if state == _STACKED and kind[i][j] == _MATCH
    ]
    if not ends:
        return None
    node: _Node | None = min(ends)[1]
    path = []
    while node is not None:
        path.append(node[:2])
        node = back.get(node)
    path.reverse()
    return _fill(path)


def _fill(path: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """``path`` with the mismatched pairs of mismatch runs added."""
    out = [path[0]]
    for (li, lj), (i, j) in itertools.pairwise(path):
        if i - li == j - lj:
            out += [(li + k, lj + k) for k in range(1, i - li)]
        out.append((i, j))
    return out


def _site(n: int, target: str, pairs: list[tuple[int, int]], ends: tuple[str, str]) -> str:
    """Binding site (``parse_target``'s form) for ``pairs`` and end options."""
    layout = [GAP] * (n + 2)
    insertions: dict[int, str] = {}
    pairs = list(pairs)
    (i0, j0), (i1, j1) = pairs[0], pairs[-1]
    left, right = ends
    if left == "mismatch":
        pairs.insert(0, (i0 - 1, j0 - 1))
    if right == "mismatch":
        pairs.append((i1 + 1, j1 + 1))
    for (li, lj), (i, j) in itertools.pairwise(pairs):
        if i - li == 1 and j - lj > 1:
            insertions[li] = target[lj + 1 : j]
    for i, j in pairs:
        layout[i + 1] = target[j]
    if left == "dangle":
        layout[0] = target[j0 - 1]
    if right == "dangle":
        layout[n + 1] = target[j1 + 1]
    return join_site("".join(layout), insertions)


def normalise_strand(strand: str, hybrid: Hybrid) -> str:
    """Upper-case binding strand (5'→3') in the target's chemistry.

    Raises:
        ValueError: on an empty, too short or too long strand, or invalid bases.
    """
    strand = "".join(strand.split()).upper()
    bad = sorted(set(strand) - set("ACGTU"))
    if bad:
        raise ValueError(f"Not a binding-strand base: {', '.join(bad)} (use A, C, G, T or U)")
    if len(strand) < 2:
        raise ValueError("The binding strand must be at least 2 bases long")
    if len(strand) > MAX_BINDING_STRAND:
        raise ValueError(
            f"The binding strand is too long ({len(strand)} bases; "
            f"the limit is {MAX_BINDING_STRAND})"
        )
    return _chemistry(strand, hybrid.target_is_rna)


def align_binding_strand(
    oligo: str,
    strand: str,
    hybrid: Hybrid,
    conditions: Conditions,
    dmso_percent: float = 0.0,
    params: Params | None = None,
) -> str:
    """Binding site (``parse_target``'s form) of a normalised oligo on ``strand``.

    ``strand`` is the target strand 5'→3'.

    Raises:
        ValueError: on an invalid strand, or one that does not pair with the oligo.
    """
    params = params or default_params(hybrid)
    target = normalise_strand(strand, hybrid)[::-1]  # 3'→5', facing the oligo
    n, m = len(oligo), len(target)
    model = _Model(oligo, target, hybrid, params)
    pairs = _best_core(model)
    if pairs is None:
        raise ValueError("The binding strand has no stretch the oligo can pair with")
    # Take in further Watson-Crick pairs the ΔG optimum left off at the ends.
    while (
        pairs[0][0] > 0
        and pairs[0][1] > 0
        and model.kind[pairs[0][0] - 1][pairs[0][1] - 1] == _MATCH
    ):
        pairs.insert(0, (pairs[0][0] - 1, pairs[0][1] - 1))
    while (
        pairs[-1][0] < n - 1
        and pairs[-1][1] < m - 1
        and model.kind[pairs[-1][0] + 1][pairs[-1][1] + 1] == _MATCH
    ):
        pairs.append((pairs[-1][0] + 1, pairs[-1][1] + 1))
    (i0, j0), (i1, j1) = pairs[0], pairs[-1]
    left = ["none"]
    if j0 > 0:
        left.append("dangle" if i0 == 0 else "mismatch")
    right = ["none"]
    if j1 < m - 1:
        right.append("dangle" if i1 == n - 1 else "mismatch")
    best: tuple[float, str] | None = None
    error: BindingSiteError | None = None
    for ends in itertools.product(left, right):
        site = _site(n, target, pairs, ends)
        try:
            dg = duplex_thermo(oligo, hybrid, conditions, site, dmso_percent, params).dg37
        except BindingSiteError as exc:
            error = error or exc
            continue
        if best is None or dg < best[0] - 1e-9:
            best = (dg, site)
    if best is None:
        assert error is not None
        raise error
    return best[1]
