"""JSON API of the OligoN-Design tab (routes on the shared ``api`` blueprint)."""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import cache
from typing import Any

from flask import Response, current_app, jsonify, request

from .. import oligon_access
from ..oligon import (
    FastaSet,
    OligoNSettings,
    Record,
    oligo_hits,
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


@dataclass(frozen=True)
class HitsRequest:
    """One oligo (target sense) against ``source``'s target and excluding sets."""

    source: OligoNSource = field(default_factory=OligoNSource)
    oligo: str = ""
    max_edits: int = 2


@dataclass(frozen=True)
class AddDatabaseRequest:
    """A FASTA file on the server's computer; ``name`` defaults to the file's stem."""

    path: str = ""
    name: str = ""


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


def _local_client() -> bool:
    """True for requests from this computer.

    Only those may add databases, since adding takes a file path: clients of
    ``serve --host`` on other computers can only choose among the listed names.
    Cross-site pages cannot post here either: the API reads only
    ``application/json`` bodies, which browsers send cross-origin only after a
    CORS preflight that this server never answers.
    """
    addr = request.remote_addr or ""
    return addr == "::1" or addr.startswith("127.") or addr.startswith("::ffff:127.")


def _require_local() -> None:
    if not _local_client():
        raise ApiError("Databases can only be added or removed on the computer running POET", 403)


def _database_listing(**extra: Any) -> Response:
    registry = _registry()
    return jsonify(
        databases=[
            {"name": d.name, "path": d.path, "source": d.source} for d in registry.databases()
        ],
        config=str(registry.config),
        editable=_local_client(),
        mafft=_mafft_info(),
        **extra,
    )


@api.get("/oligon/databases")
def oligon_databases() -> Response:
    """Configured reference databases and the MAFFT POET will use."""
    return _database_listing()


@api.post("/oligon/databases")
def oligon_add_database() -> Response:
    """Add a FASTA file to ``databases.ini``; answers with the new listing."""
    _require_local()
    req = build(AddDatabaseRequest, _payload())
    try:
        db = _registry().add(req.name, req.path)
    except ValueError as exc:
        raise ApiError(str(exc)) from exc
    return _database_listing(added=db.name)


@api.delete("/oligon/databases/<path:name>")
def oligon_remove_database(name: str) -> Response:
    """Remove a database from ``databases.ini`` (the file itself is kept)."""
    _require_local()
    registry = _registry()
    try:
        registry.remove(name)
    except KeyError:
        source = next((d.source for d in registry.databases() if d.name == name), None)
        if source is None:
            raise ApiError(f"Unknown reference database {name!r}", 404) from None
        raise ApiError(
            f"{name!r} is set by the {source}, not in {registry.config}; remove it there"
        ) from None
    except ValueError as exc:
        raise ApiError(str(exc)) from exc
    return _database_listing()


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


@api.post("/oligon/hits")
def oligon_hits() -> Response:
    """Target sequences an oligo binds, and excluding matches by number of edits."""
    req = build(HitsRequest, _payload())
    target, excluding, _ = _sets(req.source)
    try:
        hits = oligo_hits(req.oligo, target, excluding, req.max_edits)
    except ValueError as exc:
        raise ApiError(str(exc)) from exc
    return jsonify(dump(hits))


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
