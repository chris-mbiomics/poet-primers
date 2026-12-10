"""``poet-primers oligon``: the OligoN-Design pipeline on the command line."""

from __future__ import annotations

import argparse
import os
import random
import sys
from dataclasses import fields
from pathlib import Path
from typing import Any

from . import oligon_access
from .oligon import (
    AccessSettings,
    FilterSettings,
    FindSettings,
    OligoNResult,
    OligoNSettings,
    RankSettings,
    Record,
    TestSettings,
    oligon_design,
    parse_fasta,
    select_records,
    to_fasta,
    to_tsv,
)
from .refdb import Registry


def _threshold(text: str, label: str) -> tuple[float, bool]:
    """OligoN-Design's rule: an integer is a number of sequences, a decimal a fraction."""
    try:
        return float(int(text)), True
    except ValueError:
        try:
            return float(text), False
        except ValueError:
            raise ValueError(f"{label} must be a number, not {text!r}") from None


def _filter(items: list[str]) -> FilterSettings:
    known = {f.name: f for f in fields(FilterSettings)}
    values: dict[str, Any] = {}
    for item in items:
        key, sep, value = item.partition("=")
        if not sep or key not in known:
            raise ValueError(
                f"Unknown filter {item!r}; use KEY=VALUE with KEY one of {', '.join(known)}"
            )
        if key == "regions":
            values[key] = tuple(value.replace(",", " ").split())
        elif key == "absolute":
            values[key] = value.lower() in ("1", "true", "yes")
        elif key == "min_class":
            values[key] = value
        elif key.startswith("max_") and (
            "flank" in key or "centre" in key or key in ("max_self_dimer", "max_hairpin")
        ):
            values[key] = int(value)
        else:
            values[key] = float(value)
    return FilterSettings(**values)


def _read(path: str, label: str) -> tuple[Record, ...]:
    text = (
        sys.stdin.read()
        if path == "-"
        else Path(path).read_text(encoding="utf-8", errors="replace")
    )
    fasta = parse_fasta(text, label=label)
    for w in fasta.warnings:
        print(f"Warning: {w}", file=sys.stderr)
    return fasta.records


def _inputs(args: argparse.Namespace) -> tuple[tuple[Record, ...], tuple[Record, ...]]:
    if args.database:
        if args.target or args.excluding:
            raise ValueError("Use either -t/-e or --database, not both")
        if not args.pattern:
            raise ValueError("--database needs --pattern to select the target group")
        registry = Registry(args.reference_db)
        try:
            records = registry.load(args.database).records
        except KeyError:
            names = ", ".join(d.name for d in registry.databases()) or "none configured"
            raise ValueError(f"Unknown database {args.database!r} ({names})") from None
        target = select_records(records, args.pattern)
        rest = select_records(records, args.pattern, keep=False)
        excluding = select_records(rest, args.excluding_pattern) if args.excluding_pattern else rest
        return target, excluding
    if not (args.target and args.excluding):
        raise ValueError("Give -t TARGET and -e EXCLUDING, or --database with --pattern")
    return _read(args.target, "target file"), _read(args.excluding, "excluding file")


def _settings(args: argparse.Namespace) -> OligoNSettings:
    minimum, min_abs = _threshold(args.minimum, "-m/--minimum")
    specificity, spec_abs = _threshold(args.specificity, "-s/--specificity")
    gc_min = gc_max = None
    if args.gc:
        gc_min = args.gc[0]
        gc_max = args.gc[1] if len(args.gc) > 1 else None
    return OligoNSettings(
        find=FindSettings(
            lengths=args.lengths,
            min_target=minimum,
            min_target_absolute=min_abs,
            max_excluding=specificity,
            max_excluding_absolute=spec_abs,
            mismatches="1 2" if args.fast else "0",
            gc_min=gc_min,
            gc_max=gc_max,
        ),
        test=TestSettings("0" if args.fast else "1 2"),
        access=AccessSettings("" if args.no_access else args.gene.upper()),
        filter=_filter(args.filter),
        thorough=args.thorough,
        max_thorough=args.max_thorough,
        rank=RankSettings(number=args.best),
    )


def _summary(result: OligoNResult) -> str:
    by_id = {c.identifier: c for c in result.candidates}
    cols = [r.column for r in result.ranking]
    lines = ["rank\tidentifier\tsequence\tprobe (revCom)\t" + "\t".join(cols)]
    for ident in result.best:
        c = by_id[ident]
        lines.append(
            "\t".join(
                [str(c.rank), ident, c.sequence, str(c.values.get("revCom", ""))]
                + [str(c.values.get(k, "")) for k in cols]
            )
        )
    return "\n".join(lines)


def run(args: argparse.Namespace) -> int:
    if args.self_test:
        return self_test()
    workers = args.workers or min(8, os.cpu_count() or 1)
    try:
        target, excluding = _inputs(args)
        settings = _settings(args)
        if not target:
            raise ValueError("No target sequences selected")
        if not excluding:
            raise ValueError("No excluding sequences selected")
        print(
            f"Target: {len(target)} sequences; excluding: {len(excluding)} sequences",
            file=sys.stderr,
        )
        result = oligon_design(
            target, excluding, settings, mafft=not args.no_mafft, workers=workers
        )
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    for w in result.warnings:
        print(f"Warning: {w}", file=sys.stderr)
    if not result.candidates:
        print("No oligonucleotides were found with the given parameters.", file=sys.stderr)
        return 0
    prefix = args.output
    Path(f"{prefix}_log.tsv").write_text(to_tsv(result))
    Path(f"{prefix}_candidates.fasta").write_text(to_fasta(result.candidates))
    Path(f"{prefix}_best.tsv").write_text(to_tsv(result, best_only=True))
    timing = ", ".join(f"{k} {v:.1f} s" for k, v in result.timings)
    access = f"; accessibility: {result.access_method}" if result.access_method else ""
    if result.mafft:
        access += f" ({result.mafft})"
    print(
        f"{len(result.candidates)} candidates ({timing}{access}). "
        f"Wrote {prefix}_log.tsv, {prefix}_candidates.fasta, {prefix}_best.tsv",
        file=sys.stderr,
    )
    print(_summary(result))
    return 0


def _mutate(seq: str, rng: random.Random, n: int) -> str:
    chars = list(seq)
    for i in rng.sample(range(len(chars)), n):
        chars[i] = rng.choice([b for b in "ACGT" if b != chars[i]])
    return "".join(chars)


def self_test() -> int:
    """A small synthetic 16S example through the whole pipeline, with MAFFT."""
    mafft = oligon_access.find_mafft()
    if mafft is None:
        print("Error: MAFFT was not found (bundled, POET_MAFFT or PATH)", file=sys.stderr)
        return 1
    print(f"MAFFT: {mafft.source} {mafft.version()}")
    rng = random.Random(7)
    template = oligon_access.access_map("16S").template[:600]
    group = _mutate(template, rng, 30)
    target = tuple(Record(f"t{i}", _mutate(group, rng, 3)) for i in range(6))
    excluding = tuple(Record(f"e{i}", _mutate(template, rng, 30)) for i in range(12))
    try:
        result = oligon_design(
            target,
            excluding,
            OligoNSettings(access=AccessSettings("16S"), thorough=True, max_thorough=3),
            mafft=mafft,
        )
    except (ValueError, RuntimeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    if not result.candidates or result.access_method != "mafft" or not result.best:
        print("Error: the example found no candidates or did not use MAFFT", file=sys.stderr)
        return 1
    print(f"{len(result.candidates)} candidates; best:")
    print(_summary(result))
    return 0
