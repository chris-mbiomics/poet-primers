"""rRNA accessibility of candidate oligos: OligoN-Design's ``alignOligo`` + ``rateAccess``.

OligoN-Design (Sandin et al. 2026, Mol Ecol Resour 26:e70140; GPL-3.0) rates
how accessible an oligo's binding site is to FISH probes using the in situ
accessibility maps of Behrens et al. (2003, Appl Environ Microbiol
69:1748-1758): the *Saccharomyces cerevisiae* 18S and *Escherichia coli* 16S
rRNA, each position with a brightness class and range.

``alignOligo`` places the oligos on the map's template with MAFFT: it aligns
the target set, builds two consensus sequences (``alignmentConsensus``),
aligns the template with them and adds the oligos with ``--addfragments``.
``rateAccess`` then maps every oligo base to the ungapped template position
of its column and averages the brightness. :func:`rate_access` does the same
with MAFFT when one is available (:func:`find_mafft`) and otherwise aligns a
target sequence that contains each oligo directly to the template
(:func:`_fallback_columns`), which needs no external program but only
approximates MAFFT's placement.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from importlib import resources
from pathlib import Path
from statistics import mean

#: Accessibility maps shipped as package data, by gene.
GENES = ("18S", "16S")

#: Template organism per gene, as in rateAccess's column names.
TEMPLATE_COLUMN = {"18S": "Scerevisae_start_position", "16S": "Ecoli_start_position"}
TEMPLATE_NAME = {
    "18S": "Saccharomyces_cerevisiae_template",
    "16S": "Escherichia_coli_template",
}

#: Brightness classes, brightest first.
CLASSES = ("I", "II", "III", "IV", "V", "VI")


#: Columns added by :func:`rate_access`, after ``identifier``/``sequence``.
def access_columns(gene: str) -> tuple[str, ...]:
    return (
        "start_position",
        "region",
        TEMPLATE_COLUMN[gene],
        "average_max_brightness",
        "average_min_brightness",
        "average_brightness",
        "class",
    )


@dataclass(frozen=True)
class MapPosition:
    """One template position of an accessibility map."""

    region: str
    base: str
    bright_class: str
    bright_max: float
    bright_min: float


@dataclass(frozen=True)
class AccessMap:
    gene: str
    positions: tuple[MapPosition, ...]

    @property
    def template(self) -> str:
        return "".join(p.base for p in self.positions)


@cache
def access_map(gene: str) -> AccessMap:
    """The 18S or 16S map (``rateAccess -a``), 1-based positions in order."""
    if gene not in GENES:
        raise ValueError(f"Unknown accessibility map {gene!r}; choose 18S or 16S")
    text = resources.files("poet_primers").joinpath(f"data/access_{gene}.tsv").read_text("utf-8")
    rows = []
    for line in text.splitlines()[1:]:
        if not line.strip():
            continue
        _pos, region, base, klass, high, low = line.split("\t")
        rows.append(MapPosition(region, base, klass, float(high), float(low)))
    return AccessMap(gene, tuple(rows))


def brightness_class(mean_brightness: float) -> str:
    """rateAccess's class for a mean relative brightness."""
    if mean_brightness <= 0.05:
        return "VI"
    if mean_brightness <= 0.2:
        return "V"
    if mean_brightness <= 0.4:
        return "IV"
    if mean_brightness <= 0.6:
        return "III"
    if mean_brightness <= 0.8:
        return "II"
    if mean_brightness <= 1:
        return "I"
    return "NA"


# --------------------------------------------------------------------------
# MAFFT
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class Mafft:
    """A MAFFT installation: the command to run and extra environment."""

    command: tuple[str, ...]
    env: tuple[tuple[str, str], ...] = ()
    source: str = ""

    def run(self, args: Sequence[str], cwd: str) -> str:
        env = dict(os.environ)
        env.update(self.env)
        proc = subprocess.run(
            [*self.command, *args],
            cwd=cwd,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            message = proc.stderr.strip().splitlines()[-1:] or [f"exit code {proc.returncode}"]
            raise RuntimeError(f"MAFFT failed: {message[0]}")
        return proc.stdout

    def version(self) -> str:
        try:
            with tempfile.TemporaryDirectory() as tmp:
                env = dict(os.environ)
                env.update(self.env)
                proc = subprocess.run(
                    [*self.command, "--version"],
                    cwd=tmp,
                    env=env,
                    capture_output=True,
                    text=True,
                    check=False,
                    timeout=30,
                )
        except (OSError, subprocess.SubprocessError):
            return ""
        # MAFFT prints "v7.526 (2024/Apr/26)"; the Windows launcher prints other lines first.
        lines = [x.strip() for x in (proc.stderr + "\n" + proc.stdout).splitlines() if x.strip()]
        version = next((x for x in lines if x.startswith("v") and x[1:2].isdigit()), None)
        return version or (lines[0] if lines else "")


def _repo_miniforge() -> Path | None:
    """``miniforge3`` at the root of the main checkout this source lives in, if any."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        candidate = parent / "miniforge3" / "bin" / "mafft"
        if candidate.is_file():
            return candidate
    return None


def _bundled() -> Mafft | None:
    """MAFFT shipped in the standalone app (``packaging/mafft.py`` layout)."""
    base = getattr(sys, "_MEIPASS", None)
    if base is None:
        return None
    root = Path(base) / "tools" / "mafft"
    if sys.platform == "win32":
        bat = root / "mafft.bat"
        return Mafft(("cmd", "/c", str(bat)), source="bundled") if bat.is_file() else None
    script = root / "bin" / "mafft"
    if not script.is_file():
        return None
    # The driver is a bash script (sh is dash on Debian and Ubuntu).
    return Mafft(("bash", str(script)), (("MAFFT_BINARIES", str(root / "libexec")),), "bundled")


@cache
def find_mafft() -> Mafft | None:
    """MAFFT to use: bundled copy, ``POET_MAFFT``, the repo's Miniforge, then ``PATH``."""
    bundled = _bundled()
    if bundled is not None:
        return bundled
    explicit = os.environ.get("POET_MAFFT")
    if explicit:
        if explicit.lower() in ("", "0", "none", "off"):
            return None
        return Mafft((explicit,), source="POET_MAFFT")
    local = _repo_miniforge()
    if local is not None:
        return Mafft((str(local),), source=str(local))
    found = shutil.which("mafft")
    if found:
        return Mafft((found,), source=found)
    return None


# --------------------------------------------------------------------------
# alignmentConsensus
# --------------------------------------------------------------------------

_IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "AG": "R",
    "CT": "Y",
    "CG": "S",
    "AT": "W",
    "GT": "K",
    "AC": "M",
    "CGT": "B",
    "AGT": "D",
    "ACT": "H",
    "ACG": "V",
    "ACGT": "N",
}


def consensus(
    rows: Sequence[str],
    *,
    threshold: float = 0.7,
    base_threshold: float = 0.3,
    gaps: float = 0.8,
    most_abundant: bool = False,
    remove_gaps: bool = True,
) -> str:
    """Consensus of aligned rows (``alignmentConsensus``, upper-cased input)."""
    rows = [r.upper() for r in rows]
    n = len(rows)
    out: list[str] = []
    for column in zip(*rows, strict=True):
        counts: dict[str, int] = {}
        for b in column:
            counts[b] = counts.get(b, 0) + 1
        base: str | None = None
        candidate: list[str] = []
        most: str | None = None
        most_share = 0.0
        total = n
        if "-" in counts:
            c = counts["-"]
            if c / n >= gaps:
                base = "-"
            else:
                total = n - c
                del counts["-"]
        if base is None:
            for b, c in counts.items():
                share = c / total
                if share >= threshold:
                    base = b
                elif share >= base_threshold:
                    candidate.append(b)
                if share > most_share:
                    most, most_share = b, share
        if base is not None:
            if not (remove_gaps and base == "-"):
                out.append(base)
        elif most_abundant:
            if most is not None:
                out.append(most)
        elif candidate:
            if "N" in candidate:
                out.append("N")
            else:
                out.append(_IUPAC.get("".join(sorted(candidate)), "N"))
    return "".join(out)


# --------------------------------------------------------------------------
# Placing oligos on the template
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class Placement:
    """Where an oligo sits: template positions of its bases and its start in the target."""

    template_positions: tuple[int, ...]
    target_start: int


def _parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    for line in text.splitlines():
        if line.startswith(">"):
            records.append((line[1:].strip(), ""))
        elif records:
            name, seq = records[-1]
            records[-1] = (name, seq + line.strip().upper())
    return records


def _ungapped_positions(aligned: str) -> list[int]:
    """rateAccess's ``extractPositions``: ungapped position at each column (gaps repeat)."""
    out = []
    pos = 0
    for c in aligned:
        if c != "-":
            pos += 1
        out.append(pos)
    return out


def _place_with_mafft(
    mafft: Mafft, target: Sequence[str], oligos: Mapping[str, str], gene: str
) -> dict[str, Placement]:
    """``alignOligo -t`` followed by rateAccess's position extraction."""
    template = access_map(gene).template
    with tempfile.TemporaryDirectory(prefix="poet-oligon-") as tmp:
        target_file = Path(tmp, "target.fasta")
        target_file.write_text("".join(f">t{i}\n{s}\n" for i, s in enumerate(target)))
        if len(target) > 1:
            aligned = [s for _, s in _parse_fasta(mafft.run(["--quiet", "target.fasta"], tmp))]
        else:
            aligned = [target[0].upper()]
        most = consensus(aligned, most_abundant=True)
        ambiguous = consensus(aligned)
        Path(tmp, "merged.fasta").write_text(
            f">{TEMPLATE_NAME[gene]}\n{template}\n"
            f">target_consensus_t70_b30_g80_mostAbundant\n{most}\n"
            f">target_consensus_t70_b30_g80\n{ambiguous}\n"
        )
        Path(tmp, "template.fasta").write_text(mafft.run(["--quiet", "merged.fasta"], tmp))
        Path(tmp, "oligos.fasta").write_text(
            "".join(f">{name}\n{seq}\n" for name, seq in oligos.items())
        )
        result = mafft.run(["--quiet", "--addfragments", "oligos.fasta", "template.fasta"], tmp)
    return placements_from_alignment(dict(_parse_fasta(result)), oligos)


def placements_from_alignment(
    records: Mapping[str, str], oligos: Iterable[str]
) -> dict[str, Placement]:
    """rateAccess's position extraction from an alignment of template, consensus and oligos.

    The template is the first record whose name contains ``template``; the
    consensus the one named ``…consensus…mostAbundant`` (else the first
    ``…consensus…``). Each oligo base takes the ungapped template position of
    its column (0 becomes 1).
    """
    template = next((row for name, row in records.items() if "template" in name), None)
    if template is None:
        raise ValueError("The alignment has no sequence named 'template'")
    consensus = next(
        (row for name, row in records.items() if "consensus" in name and "mostAbundant" in name),
        None,
    ) or next((row for name, row in records.items() if "consensus" in name), None)
    if consensus is None:
        raise ValueError("The alignment has no sequence named 'consensus'")
    template_cols = _ungapped_positions(template)
    consensus_cols = _ungapped_positions(consensus)
    placements: dict[str, Placement] = {}
    for name in oligos:
        row = records.get(name)
        if row is None:
            continue
        columns = [i for i, c in enumerate(row) if c != "-"]
        if not columns:
            continue
        placements[name] = Placement(
            tuple(max(1, template_cols[i]) for i in columns), consensus_cols[columns[0]]
        )
    return placements


# Pure-Python fallback: semi-global alignment of a target sequence to the template.

_MATCH, _MISMATCH, _GAP = 2, -1, -2


def _diagonal(seq: str, template: str, k: int = 12) -> int | None:
    """Most common offset (template - sequence position) of shared k-mers."""
    index: dict[str, int] = {}
    for i in range(len(template) - k + 1):
        index.setdefault(template[i : i + k], i)
    votes: dict[int, int] = {}
    for j in range(len(seq) - k + 1):
        hit = index.get(seq[j : j + k])
        if hit is not None:
            votes[hit - j] = votes.get(hit - j, 0) + 1
    if not votes:
        return None
    return max(votes, key=lambda d: votes[d])


def _align_to_template(seq: str, template: str) -> list[int]:
    """Template column (0-based, -1 before the first base) for every base of ``seq``.

    Banded semi-global Needleman-Wunsch with free end gaps; bases inserted
    relative to the template take the preceding template position, as gap
    columns do in rateAccess.
    """
    n, m = len(seq), len(template)
    diagonal = _diagonal(seq, template)
    band = max(150, abs(m - n) + 50)
    if diagonal is None:
        diagonal, band = 0, max(n, m)
    neg = -(10**9)
    # score[j] rows over template positions, restricted to |(i - j) - diagonal| <= band
    prev = [0] * (m + 1)  # free leading gaps in the sequence
    trace: list[bytearray] = []
    lo_hi: list[tuple[int, int]] = []
    for j in range(1, n + 1):
        lo = max(0, j + diagonal - band)
        hi = min(m, j + diagonal + band)
        cur = [neg] * (m + 1)
        row = bytearray(m + 1)
        cj = seq[j - 1]
        if lo == 0:
            cur[0] = 0  # free leading gaps in the template
            row[0] = 2
            start = 1
        else:
            start = lo
        for i in range(start, hi + 1):
            diag = prev[i - 1] + (_MATCH if template[i - 1] == cj else _MISMATCH)
            up = prev[i] + _GAP  # base of seq against a gap in the template
            left = cur[i - 1] + _GAP  # template base against a gap in seq
            if diag >= up and diag >= left:
                cur[i], row[i] = diag, 0
            elif up >= left:
                cur[i], row[i] = up, 2
            else:
                cur[i], row[i] = left, 1
        prev = cur
        trace.append(row)
        lo_hi.append((lo, hi))
    # free trailing gaps: best cell in the last row, or the last column of any row
    best_i = max(range(m + 1), key=lambda i: prev[i])
    best = prev[best_i]
    end_j = n
    # (trailing template gaps are free; trailing sequence bases are handled by the
    # last-row maximum, which is good enough for placing a contained oligo)
    columns = [-1] * n
    j, i = end_j, best_i
    if best <= neg // 2:
        return [min(m - 1, max(0, k + diagonal)) for k in range(n)]
    while j > 0:
        move = trace[j - 1][i] if lo_hi[j - 1][0] <= i <= lo_hi[j - 1][1] else 2
        if i == 0:
            move = 2
        if move == 0:
            columns[j - 1] = i - 1
            i -= 1
            j -= 1
        elif move == 2:
            columns[j - 1] = i - 1  # inserted base: preceding template position
            j -= 1
        else:
            i -= 1
    return columns


def _place_fallback(
    target: Sequence[str], oligos: Mapping[str, str], gene: str
) -> dict[str, Placement]:
    template = access_map(gene).template
    remaining = dict(oligos)
    placements: dict[str, Placement] = {}
    cache_cols: dict[int, list[int]] = {}
    while remaining:
        # the target sequence that contains the most still-unplaced oligos
        best_n, best_count = -1, 0
        for n, seq in enumerate(target):
            count = sum(1 for o in remaining.values() if o in seq)
            if count > best_count:
                best_n, best_count = n, count
        if best_n < 0:
            break
        seq = target[best_n]
        if best_n not in cache_cols:
            cache_cols[best_n] = _align_to_template(seq, template)
        cols = cache_cols[best_n]
        for name, oligo in list(remaining.items()):
            start = seq.find(oligo)
            if start < 0:
                continue
            positions = tuple(max(1, cols[k] + 1) for k in range(start, start + len(oligo)))
            placements[name] = Placement(positions, start + 1)
            del remaining[name]
    return placements


# --------------------------------------------------------------------------
# rateAccess
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class AccessRating:
    start_position: int
    region: str
    template_start: int
    average_max: float
    average_min: float
    average: float
    bright_class: str


def rate(placement: Placement, gene: str) -> AccessRating:
    """rateAccess's averages for one placed oligo.

    The region is listed in order along the oligo (rateAccess joins a set,
    so its order varies between runs).
    """
    amap = access_map(gene).positions
    last = len(amap)
    regions: list[str] = []
    highs: list[float] = []
    lows: list[float] = []
    for p in placement.template_positions:
        entry = amap[min(p, last) - 1]
        if entry.region not in regions:
            regions.append(entry.region)
        highs.append(entry.bright_max)
        lows.append(entry.bright_min)
    average = round(mean(highs + lows), 2)
    return AccessRating(
        start_position=placement.target_start,
        region="-".join(regions),
        template_start=placement.template_positions[0],
        average_max=round(mean(highs), 2),
        average_min=round(mean(lows), 2),
        average=average,
        bright_class=brightness_class(average),
    )


@dataclass(frozen=True)
class AccessResult:
    ratings: dict[str, AccessRating]
    method: str  # "mafft" or "approximate"
    mafft: str = ""


def rate_access(
    target: Sequence[str],
    oligos: Mapping[str, str],
    gene: str,
    *,
    mafft: Mafft | bool | None = True,
) -> AccessResult:
    """Accessibility of each oligo (name → sequence) on the 18S or 16S map.

    ``mafft=True`` uses :func:`find_mafft`; ``False``/``None`` forces the
    pure-Python placement; a :class:`Mafft` uses that installation.
    """
    access_map(gene)
    if not oligos:
        return AccessResult({}, "none")
    program = find_mafft() if mafft is True else (mafft or None)
    if program is not None:
        placements = _place_with_mafft(program, target, oligos, gene)
        method, source = "mafft", program.source
    else:
        placements = _place_fallback(target, oligos, gene)
        method, source = "approximate", ""
    return AccessResult({name: rate(p, gene) for name, p in placements.items()}, method, source)
