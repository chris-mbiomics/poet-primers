"""JSON API of the OligoN-Design tab (routes on the shared ``api`` blueprint)."""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import cache
from typing import Any

from flask import Response, current_app, jsonify

from .. import oligon_access
from ..oligon import (
    FastaSet,
    OligoNSettings,
    Record,
    oligon_design,
    parse_fasta,
    select_records,
    taxon_counts,
)
from ..refdb import Registry
from ..thermo import Conditions
from .api import ApiError, _payload, api
from .schema import build, dump


@dataclass(frozen=True)
class OligoNSource:
    """Either a reference database and header patterns, or two pasted FASTA sets.

    ``patterns`` select the target group; the excluding set is every other
    sequence, or those matching ``excluding_patterns`` when given.
    """

    database: str = ""
    patterns: tuple[str, ...] = ()
    excluding_patterns: tuple[str, ...] = ()
    target: str = ""
    excluding: str = ""


@dataclass(frozen=True)
class OligoNRequest:
    source: OligoNSource = field(default_factory=OligoNSource)
    settings: OligoNSettings = field(default_factory=OligoNSettings)
    conditions: Conditions = field(default_factory=Conditions)


@dataclass(frozen=True)
class TaxaRequest:
    source: OligoNSource = field(default_factory=OligoNSource)


def _registry() -> Registry:
    registry: Registry = current_app.config["REFERENCE_DBS"]
    return registry


def _database(name: str) -> FastaSet:
    try:
        return _registry().load(name)
    except KeyError:
        raise ApiError(f"Unknown reference database {name!r}") from None
    except ValueError as exc:
        raise ApiError(str(exc)) from exc


def _patterns(items: tuple[str, ...]) -> list[str]:
    return [p.strip() for p in items if p.strip()]


def _sets(source: OligoNSource) -> tuple[tuple[Record, ...], tuple[Record, ...], list[str]]:
    """Target and excluding records, plus input warnings."""
    if source.database:
        db = _database(source.database)
        patterns = _patterns(source.patterns)
        if not patterns:
            raise ApiError("Enter a pattern (e.g. a genus name) to select the target group")
        target = select_records(db.records, patterns)
        rest = select_records(db.records, patterns, keep=False)
        others = _patterns(source.excluding_patterns)
        excluding = select_records(rest, others) if others else rest
        return target, excluding, list(db.warnings)
    try:
        target_set = parse_fasta(source.target, label="target set")
        excluding_set = parse_fasta(source.excluding, label="excluding set")
    except ValueError as exc:
        raise ApiError(str(exc)) from exc
    return (
        target_set.records,
        excluding_set.records,
        [*target_set.warnings, *excluding_set.warnings],
    )


@cache
def _mafft_info() -> dict[str, Any]:
    mafft = oligon_access.find_mafft()
    if mafft is None:
        return {"available": False, "source": "", "version": ""}
    return {"available": True, "source": mafft.source, "version": mafft.version()}


@api.get("/oligon/databases")
def oligon_databases() -> Response:
    """Configured reference databases and the MAFFT POET will use."""
    from ..refdb import config_file

    return jsonify(
        databases=[
            {"name": d.name, "path": d.path, "source": d.source} for d in _registry().databases()
        ],
        config=str(config_file()),
        mafft=_mafft_info(),
    )


@api.post("/oligon/taxa")
def oligon_taxa() -> Response:
    """Taxa of a database (for autocompletion) and the sizes of the selected sets."""
    req = build(TaxaRequest, _payload())
    source = req.source
    if not source.database:
        raise ApiError("Choose a reference database")
    db = _database(source.database)
    target = excluding = 0
    if _patterns(source.patterns):
        target_set, excluding_set, _ = _sets(source)
        target, excluding = len(target_set), len(excluding_set)
    return jsonify(
        sequences=len(db),
        taxa=dump(taxon_counts(db.records)),
        target=target,
        excluding=excluding,
    )


@api.post("/oligon")
def oligon() -> Response:
    """Run the OligoN-Design pipeline."""
    req = build(OligoNRequest, _payload())
    target, excluding, warnings = _sets(req.source)
    if not target:
        raise ApiError("No target sequences: the pattern matches no sequence")
    if not excluding:
        raise ApiError("No excluding sequences to test specificity against")
    try:
        result = oligon_design(
            target,
            excluding,
            req.settings,
            conditions=req.conditions,
            workers=current_app.config["DEGEPRIME_WORKERS"],
        )
    except ValueError as exc:
        raise ApiError(str(exc)) from exc
    except RuntimeError as exc:
        raise ApiError(str(exc), 500) from exc
    payload = dump(result)
    payload["warnings"] = [*warnings, *payload["warnings"]]
    return jsonify(payload)


@api.get("/oligon/map/<gene>")
def oligon_map(gene: str) -> Response:
    """An accessibility map as runs of one class and the regions, for plotting."""
    try:
        amap = oligon_access.access_map(gene)
    except ValueError as exc:
        raise ApiError(str(exc)) from exc
    runs: list[dict[str, Any]] = []
    regions: list[dict[str, Any]] = []
    for i, p in enumerate(amap.positions, 1):
        level = round((p.bright_max + p.bright_min) / 2, 3)
        if runs and runs[-1]["class"] == p.bright_class and runs[-1]["level"] == level:
            runs[-1]["end"] = i
        else:
            shade = oligon_access.brightness_class(level)
            runs.append(
                {"start": i, "end": i, "class": p.bright_class, "level": level, "shade": shade}
            )
        if regions and regions[-1]["name"] == p.region:
            regions[-1]["end"] = i
        else:
            regions.append({"name": p.region, "start": i, "end": i})
    return jsonify(gene=gene, length=len(amap.positions), runs=runs, regions=regions)
