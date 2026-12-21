"""JSON API of the Oligo search tab (routes on the shared ``api`` blueprint)."""

from __future__ import annotations

from dataclasses import dataclass

from flask import Response, jsonify

from ..oligo_search import find_sites, normalise_oligo, search_records
from ..oligon import select_records
from .api import ApiError, _payload, api
from .oligon_api import _database, _patterns
from .schema import build, dump


@dataclass(frozen=True)
class SearchRequest:
    """An oligo searched in ``database``, optionally only in headers matching ``patterns``.

    ``strands``: ``both``, ``+`` (the oligo as given) or ``-`` (its reverse complement).
    """

    database: str = ""
    oligo: str = ""
    max_edits: int = 0
    patterns: tuple[str, ...] = ()
    strands: str = "both"


@dataclass(frozen=True)
class SearchRecordRequest:
    """One record of a search (``index`` in the database; ``name`` guards against edits)."""

    database: str = ""
    index: int = 0
    name: str = ""
    oligo: str = ""
    max_edits: int = 0
    strands: str = "both"


@api.post("/search")
def oligo_search() -> Response:
    """Records of a database that hold an oligo, on either strand."""
    req = build(SearchRequest, _payload())
    if not req.database:
        raise ApiError("Choose a reference database")
    records = _database(req.database).records
    patterns = _patterns(req.patterns)
    indices = list(range(len(records)))
    if patterns:
        selected = {id(r) for r in select_records(records, patterns)}
        indices = [i for i in indices if id(records[i]) in selected]
    try:
        result = search_records(
            req.oligo, [records[i] for i in indices], req.max_edits, req.strands
        )
    except ValueError as exc:
        raise ApiError(str(exc)) from exc
    payload = dump(result)
    for hit in payload["hits"]:
        hit["index"] = indices[hit["index"]]
    return jsonify(payload)


@api.post("/search/record")
def oligo_search_record() -> Response:
    """A record's sequence and every site of the oligo in it."""
    req = build(SearchRecordRequest, _payload())
    records = _database(req.database).records
    if not 0 <= req.index < len(records) or (req.name and records[req.index].name != req.name):
        raise ApiError("The database has changed since the search: search again")
    record = records[req.index]
    try:
        oligo = normalise_oligo(req.oligo, req.max_edits)
        sites = find_sites(oligo, record.seq, req.max_edits, req.strands)
    except ValueError as exc:
        raise ApiError(str(exc)) from exc
    return jsonify(
        index=req.index, name=record.name, sequence=record.seq, oligo=oligo, sites=dump(sites)
    )
