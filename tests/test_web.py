"""Tests for the web interface and JSON API."""

from __future__ import annotations

import io
import json
import random
from collections.abc import Iterator
from typing import Any

import pytest
from flask import Flask
from flask.testing import FlaskClient

from poet_primers import ensembl
from poet_primers.design import PCRSettings, TargetRange
from poet_primers.web import create_app
from poet_primers.web.schema import SchemaError, build

from .helpers import orf_sequence, random_dna


@pytest.fixture
def app() -> Flask:
    return create_app({"TESTING": True, "MAX_SEQUENCE_LENGTH": 20_000})


@pytest.fixture
def client(app: Flask) -> FlaskClient:
    return app.test_client()


@pytest.fixture(scope="module")
def seq() -> str:
    return orf_sequence(random.Random(11), 250, 200, 250)


def post(client: FlaskClient, path: str, body: Any) -> tuple[int, Any]:
    response = client.post(f"/api{path}", json=body)
    return response.status_code, response.get_json()


def test_index(client: FlaskClient) -> None:
    response = client.get("/")
    assert response.status_code == 200
    assert b"POET" in response.data
    assert client.get("/static/app.js").status_code == 200


def test_defaults(client: FlaskClient) -> None:
    data = client.get("/api/defaults").get_json()
    assert data["pcr"]["min_tm"] == 57
    assert data["pcr"]["repeats"] == {"enabled": True, "run": 4, "repeat": 3}
    assert data["conditions"]["oligo_nm"] == 200
    assert data["conditions"]["salt_correction"] == "von_ahsen"
    assert data["autodimer"]["min_score"] == 7
    assert data["autodimer"]["hairpin_min_score"] == 4
    assert data["oligon"]["find"]["lengths"] == "18-23"
    assert data["oligon"]["find"]["mismatches"] == "0"  # oligoNdesign tests indels instead
    assert data["oligon"]["tm"]["hybrid"] == "dna/rna"
    assert data["oligon"]["tm"]["rna_dna_params"] == "banerjee2020"


def test_features(client: FlaskClient, seq: str) -> None:
    status, data = post(client, "/features", {"sequence": seq, "kind": "orf"})
    assert status == 200
    region = data["regions"][0]
    assert data["target"]["inner_start"] == region["start"]
    assert data["highlighted"][region["start"] : region["end"]].isupper()


def test_design_pcr_and_details(client: FlaskClient, seq: str) -> None:
    status, data = post(client, "/design/pcr", {"sequence": seq})
    assert status == 200, data
    assert data["total"] >= len(data["pairs"]) > 0
    assert data["target"] == {
        "outer_start": 0,
        "inner_start": len(seq) // 4,
        "inner_end": len(seq) - len(seq) // 4 - 1,
        "outer_end": len(seq),
    }
    pair = data["pairs"][0]

    status, details = post(
        client,
        "/details",
        {
            "mode": "pcr",
            "sequence": seq,
            "pair": pair,
            "cloning": {"forward_enzyme": "EcoRI", "reverse_enzyme": "BamHI", "forward_frame": 0},
        },
    )
    assert status == 200, details
    assert details["analysis"]["forward"]["seq"] == pair["forward"]
    assert details["cloned"]["forward"].startswith("GCGCGCGAATTC")
    assert details["cloned"]["reverse"].startswith("GCGCGCGGATCC_")
    assert details["map"]["sequence"] == seq.upper()

    response = client.post("/api/report", json={"mode": "pcr", "sequence": seq, "pair": pair})
    assert response.status_code == 200
    assert "attachment" in response.headers["Content-Disposition"]
    assert "SEQUENCE MAP" in response.get_data(as_text=True)


def test_design_pcr_truncates(app: Flask, seq: str) -> None:
    app.config["MAX_PAIRS"] = 2
    status, data = post(app.test_client(), "/design/pcr", {"sequence": seq})
    assert status == 200
    assert len(data["pairs"]) == 2 and data["truncated"]


def test_design_errors(client: FlaskClient, seq: str) -> None:
    assert post(client, "/design/pcr", {"sequence": ""})[0] == 400
    status, data = post(client, "/design/pcr", {"sequence": seq, "bogus": 1})
    assert status == 400 and "bogus" in data["error"]
    status, data = post(client, "/design/pcr", {"sequence": seq, "settings": {"min_tm": "hot"}})
    assert status == 400 and "min_tm" in data["error"]
    status, data = post(client, "/design/pcr", {"sequence": "A" * 30_000})
    assert status == 400 and "too long" in data["error"]
    response = client.post("/api/design/pcr", data="not json", content_type="application/json")
    assert response.status_code == 400


def test_design_qpcr_with_genomic(client: FlaskClient) -> None:
    rng = random.Random(9)
    exons = [random_dna(rng, n) for n in (250, 160, 220)]
    introns = ["GT" + random_dna(rng, n) + "AG" for n in (300, 400)]
    genomic = exons[0] + introns[0] + exons[1] + introns[1] + exons[2]
    status, data = post(client, "/design/qpcr", {"mrna": "".join(exons), "genomic": genomic})
    assert status == 200, data
    assert data["exon_boundaries"] == [250, 410]
    assert len(data["exons"]) == 3


def test_design_bisulphite_and_sequencing(client: FlaskClient) -> None:
    rng = random.Random(8)
    status, data = post(client, "/design/sequencing", {"sequence": random_dna(rng, 3000)})
    assert status == 200 and data["primers"]
    status, data = post(
        client,
        "/design/bisulphite",
        {"sequence": random_dna(rng, 600), "target": {"inner_start": 200, "inner_end": 400}},
    )
    assert status == 200 and "pairs" in data


def test_analyse(client: FlaskClient) -> None:
    status, data = post(client, "/analyse", {"forward": "GAGAATGTGGGCTCTCAAGC"})
    assert status == 200
    assert data["forward"]["tm"] == 61.23 and data["reverse"] is None
    assert post(client, "/analyse", {})[0] == 400


def test_autodimer(client: FlaskClient) -> None:
    oligos = ">F\nGTCAGCTAGTAGCTAGCGCA\n>R\nTGCGCTAGCTACTAGCTGAC\n"
    body = {"sequences": oligos, "settings": {"min_score": 20, "hairpin_min_score": 3}}
    status, data = post(client, "/autodimer", body)
    assert status == 200 and data["sequences"] == 2
    dimers, hairpins = data["dimers"], data["hairpins"]
    assert dimers["comparisons"] == 3 and hairpins["comparisons"] == 2
    assert [(h["label_1"], h["label_2"], h["score"]) for h in dimers["hits"]] == [
        ("R", "F", 20)
    ] * 2
    assert dimers["hits"][0]["tm"] == pytest.approx(59.7, abs=0.05)
    assert [h["label"] for h in hairpins["hits"]] == ["F", "R"]
    assert "PRIMER-DIMERS" in data["text"] and "HAIRPINS" in data["text"]

    # A single oligo still gets its self-dimers and hairpins screened.
    status, data = post(client, "/autodimer", {"sequences": "GAATTCCGGAATTC"})
    assert status == 200 and data["dimers"]["hits"][0]["self_dimer"]


@pytest.mark.parametrize(
    ("body", "message"),
    [
        ({"sequences": ""}, "at least one"),
        ({"sequences": "ACGT", "screen": "dimer"}, "unknown field"),
        ({"sequences": "ACGT\nACGT", "settings": {"sodium_m": 0}}, "greater than zero"),
        ({"sequences": "ACGT\n" * 101}, "Too many"),
    ],
)
def test_autodimer_errors(client: FlaskClient, body: dict[str, object], message: str) -> None:
    status, data = post(client, "/autodimer", body)
    assert status == 400 and message in data["error"]


def test_degenerate(client: FlaskClient) -> None:
    body = {"sequence": "agagtttgat ymtggctcag", "conditions": {"oligo_nm": 250}}
    status, data = post(client, "/degenerate", body)
    assert status == 200
    assert data["sequence"] == "AGAGTTTGATYMTGGCTCAG" and data["complexity"] == 4
    assert [v["seq"][10:12] for v in data["variants"]] == ["CA", "CC", "TA", "TC"]
    assert data["gc"] == {"min": 40, "avg": 45, "max": 50}
    assert data["tm"]["min"] < data["tm"]["avg"] < data["tm"]["max"]
    assert data["probabilities"][10] == {"C": 0.5, "T": 0.5}
    assert data["inosine"] == {"sequence": "AGAGTTTGATIITGGCTCAG", "complexity": 1, "replaced": 2}

    status, data = post(client, "/degenerate", {"sequence": "N" * 10, "inosine_threshold": 4})
    assert status == 200 and data["tm"] is None and data["variants"] is None
    assert data["complexity"] == 4**10 and data["inosine"]["sequence"] == "I" * 10


@pytest.mark.parametrize(
    ("body", "message"),
    [
        ({"sequence": ""}, "Enter a primer"),
        ({"sequence": "ACGZ"}, "Not an IUPAC"),
        ({"sequence": "ACGT", "inosine_threshold": 1}, "at least 2"),
        ({"sequence": "ACGT", "inosine": 2}, "unknown field"),
    ],
)
def test_degenerate_errors(client: FlaskClient, body: dict[str, object], message: str) -> None:
    status, data = post(client, "/degenerate", body)
    assert status == 400 and message in data["error"]


def test_duplex(client: FlaskClient) -> None:
    body = {"sequence": "atgcgtacgitagcatgc", "opposite": "T", "dmso_percent": 2}
    status, data = post(client, "/duplex", body)
    assert status == 200
    assert data["oligo"] == "ATGCGTACGITAGCATGC" and data["target"][10] == "T"
    assert data["pairs"][9] == "inosine" and data["perfect"] is None
    assert [p["base"] for p in data["partners"]] == ["C", "A", "T", "G"]
    assert data["thermo"] == data["partners"][2]["thermo"]
    assert data["curve"][0]["fraction"] > 0.99 > 0.01 > data["curve"][-1]["fraction"]

    owc = {"sequence": "ACGTACGGATGC", "conditions": {"salt_correction": "owczarzy"}}
    status, data = post(client, "/duplex", owc)
    assert status == 200 and data["salt_correction"] == "owczarzy"
    body = {"forward": "ACGTACGGATGC", "conditions": owc["conditions"]}
    status, data = post(client, "/analyse", body)
    assert status == 200

    status, data = post(client, "/duplex", {"sequence": "ACGUACGGA", "hybrid": "rna/dna"})
    assert status == 200 and data["oligo"] == "ACGUACGGA" and data["inosines"] == 0
    assert data["params"] == "sugimoto1995" and data["notes"] == []

    body = {"sequence": "ACGUACGGA", "hybrid": "rna/dna", "rna_dna_params": "banerjee2020"}
    status, data = post(client, "/duplex", body)
    assert status == 200 and data["params"] == "banerjee2020"
    assert data["notes"] == []  # default conditions are near 100 mM Na+ equivalent

    body = {"sequence": "ACGUACGGA", "hybrid": "rna/dna", "rna_dna_params": "xiang2022"}
    body["target"] = "UGCAAGCCU".replace("U", "T")
    status, data = post(client, "/duplex", body)
    assert status == 200 and data["params"] == "xiang2022" and data["mismatches"] == 1
    assert "not been peer-reviewed" in data["notes"][0]

    body = {"sequence": "ACGUACGGA", "hybrid": "rna/rna", "rna_params": "xia1998"}
    status, data = post(client, "/duplex", body)
    assert status == 200 and data["params"] == "xia1998"


def test_duplex_binding_site(client: FlaskClient) -> None:
    # G·T mismatch at position 5 and a dangling G past the 5' end.
    body = {"sequence": "ATGCGTACGTTAGC", "target": "GTACGTATGCAATCG-"}
    status, data = post(client, "/duplex", body)
    assert status == 200
    assert data["pairs"][4] == "mismatch" and data["mismatches"] == 1
    assert data["complement"] == "-TACGCATGCAATCG-"
    assert data["thermo"]["tm"] < data["perfect"]["tm"]
    assert len(data["perfect_curve"]) == len(data["curve"])

    # Adjacent internal mismatches are an internal loop, with a warning.
    status, data = post(client, "/duplex", {"sequence": "ACGTACGT", "target": "TGCTAGCA"})
    assert status == 200 and data["mismatches"] == 2
    assert "internal loop" in data["notes"][-1]

    # Adjacent mismatches at an end: the error names the target columns involved.
    status, data = post(client, "/duplex", {"sequence": "ACGTACGT", "target": "CACATGCA"})
    assert status == 400 and data["columns"] == [1, 2]


def test_duplex_binding_strand(client: FlaskClient) -> None:
    # An extra A in the binding strand: aligned as a bulge in the target.
    oligo = "ATGCGTACGTTAGCATGC"
    body = {"sequence": oligo, "binding_strand": "GCATGCTAAACGTACGCAT"}
    status, data = post(client, "/duplex", body)
    assert status == 200
    assert data["site"] == "-TACGCATGCAaATCGTACG-"
    assert data["insertions"] == [{"after": 9, "bases": "A"}]
    assert data["bulges"][0]["strand"] == "target"
    assert data["target"] == data["complement"]
    # The site it returns gives the same result.
    status, again = post(client, "/duplex", {"sequence": oligo, "target": data["site"]})
    assert status == 200 and again["thermo"] == data["thermo"]
    # A bulge next to a mismatch: the error names the columns and the extra bases.
    status, data = post(client, "/duplex", {"sequence": oligo, "target": "-TACGCATGCTaATCGTACG-"})
    assert status == 400 and data["columns"] == [10, 11] and data["insertions"] == [9]
    body = {"sequence": oligo, "binding_strand": "GCAT", "target": "-" * 20}
    status, data = post(client, "/duplex", body)
    assert status == 400 and "either a binding site or a binding strand" in data["error"]


@pytest.mark.parametrize(
    ("body", "message"),
    [
        ({"sequence": "ACGIACG", "hybrid": "rna/dna"}, "RNA/DNA hybrids"),
        ({"sequence": "ACGIACG", "hybrid": "rna/rna", "opposite": "G"}, "I·C"),
        ({"sequence": "ACGU", "rna_dna_params": "xia"}, "invalid value"),
        ({"sequence": "ACGT", "hybrid": "dna/xna"}, "invalid value"),
        ({"sequence": "ACGTIA", "opposite": "N"}, "Inosine can face"),
        ({"sequence": "ACGT", "conditions": {"oligo_nm": 0}}, "concentration"),
        ({"sequence": "ACGT", "target": "TG"}, "needs 4 bases"),
        ({"sequence": "ACGIACGT", "target": "TGCCCGCA"}, "No SantaLucia 1998 parameters"),
        ({"sequence": "ACGU", "dna_params": "chen2012"}, "invalid value"),
    ],
)
def test_duplex_errors(client: FlaskClient, body: dict[str, object], message: str) -> None:
    status, data = post(client, "/duplex", body)
    assert status == 400 and message in data["error"]


UNIVERSAL_ALIGNMENT = """\
>a1 Bacteria;Firmicutes;Bacilli
AGAGTTTGATCCTGGCTCAG-ACGAACGCT
>a2 Bacteria;Firmicutes;Clostridia
AGAGTTTGATCATGGCTCAG-ACGAACGCT
>a3 Bacteria;Proteobacteria;Gamma
AGAGTTTGATCCTGGCTCAGTACGAACGCT
>a4
AGAGTTTGATTATGGCTCAG-ACGAACGCT
"""


def test_universal(client: FlaskClient) -> None:
    body = {
        "alignment": UNIVERSAL_ALIGNMENT,
        "trim": {"min_occupancy": 0.5},
        "settings": {"length": 12, "max_degeneracy": 5, "skip": 0, "start": 4, "end": 6},
        "taxonomy_source": "headers",
        "taxonomy_level": 2,
    }
    status, data = post(client, "/universal", body)
    assert status == 200
    assert (data["sequences"], data["columns_in"], data["columns_out"]) == (4, 30, 29)
    assert (data["max_degeneracy"], data["max_degeneracy_requested"]) == (4, 5)
    assert data["taxa"] == ["Bacteria;Firmicutes", "Bacteria;Proteobacteria", "(unassigned)"]
    assert [w["pos"] for w in data["windows"]] == [4, 5, 6]
    first = data["windows"][0]
    assert first["primer"] == "TTTGATYMTGGC" and first["matching"] == 4 and first["fraction"] == 1
    assert first["taxa"] == [
        {"spanning": 2, "matching": 2},
        {"spanning": 1, "matching": 1},
        {"spanning": 1, "matching": 1},
    ]

    table = {**body, "taxonomy_source": "table", "taxonomy": "a1\tB;F\na2\tB;F\n"}
    status, data = post(client, "/universal", table)
    assert status == 200 and data["taxa"] == ["B;F", "(unassigned)"]

    status, data = post(
        client,
        "/universal/trim",
        {"alignment": UNIVERSAL_ALIGNMENT, "trim": {"min_occupancy": 0.5}},
    )
    assert status == 200 and data["columns"] == 29
    assert data["fasta"].splitlines()[4:6] == [">a3", "AGAGTTTGATCCTGGCTCAgACGAACGCT"]


@pytest.mark.parametrize(
    ("body", "message"),
    [
        ({"alignment": ""}, "FASTA"),
        ({"alignment": ">a\nACGT\n>b\nACG"}, "same length"),
        ({"alignment": UNIVERSAL_ALIGNMENT, "trim": {"reference": "zz"}}, "not in the alignment"),
        ({"alignment": UNIVERSAL_ALIGNMENT, "settings": {"length": 40}}, "longer than"),
        ({"alignment": UNIVERSAL_ALIGNMENT, "taxonomy_source": "silva"}, "Unknown taxonomy"),
        (
            {"alignment": UNIVERSAL_ALIGNMENT, "taxonomy_source": "table", "taxonomy": "x\tB"},
            "None of the",
        ),
        ({"alignment": UNIVERSAL_ALIGNMENT, "settings": {"length": "12"}}, "whole number"),
        ({"alignment": UNIVERSAL_ALIGNMENT, "primer_length": 12}, "unknown field"),
    ],
)
def test_universal_errors(client: FlaskClient, body: dict[str, object], message: str) -> None:
    status, data = post(client, "/universal", body)
    assert status == 400 and message in data["error"]


def test_enzymes(client: FlaskClient) -> None:
    status, data = post(client, "/enzymes", {"region": "GAATTC"})
    assert status == 200
    names = {e["name"] for e in data}
    assert "BamHI" in names and "EcoRI" not in names


def test_exons_endpoint_error(client: FlaskClient) -> None:
    status, data = post(client, "/exons", {"mrna": "ACGT" * 10, "genomic": "TTTT" * 50})
    assert status == 400 and "align" in data["error"]


class FakeResponse(io.BytesIO):
    def __enter__(self) -> FakeResponse:
        return self

    def __exit__(self, *args: object) -> None:
        self.close()


@pytest.fixture
def fake_ensembl(monkeypatch: pytest.MonkeyPatch) -> Iterator[list[str]]:
    gene = {
        "object_type": "Gene", "id": "ENSG01", "display_name": "ABC1", "species": "homo_sapiens",
        "description": "test gene", "seq_region_name": "7", "start": 100, "end": 900, "strand": -1,
        "Transcript": [
            {"id": "ENST02", "display_name": "ABC1-202", "biotype": "protein_coding",
             "is_canonical": 0, "Exon": [{"start": 100, "end": 199}]},
            {"id": "ENST01", "display_name": "ABC1-201", "biotype": "protein_coding",
             "is_canonical": 1, "Exon": [{"start": 100, "end": 149}, {"start": 400, "end": 499},
                                          {"start": 800, "end": 819}]},
        ],
    }  # fmt: skip
    calls: list[str] = []

    def urlopen(request: Any, timeout: float) -> FakeResponse:
        url = request.full_url
        calls.append(url)
        body = {"seq": "ACGT"} if "/sequence/" in url else gene
        return FakeResponse(json.dumps(body).encode())

    monkeypatch.setattr(ensembl.urllib.request, "urlopen", urlopen)
    yield calls


def test_ensembl_lookup(client: FlaskClient, fake_ensembl: list[str]) -> None:
    data = client.get("/api/ensembl/gene?species=Homo sapiens&q=ABC1").get_json()
    assert "/lookup/symbol/homo_sapiens/ABC1" in fake_ensembl[0]
    first = data["transcripts"][0]
    assert first["id"] == "ENST01" and first["canonical"]
    # Minus strand: exons are ordered from the highest coordinate.
    assert first["exon_lengths"] == [20, 100, 50]
    assert first["exon_boundaries"] == [20, 120]

    data = client.get("/api/ensembl/sequence?id=ENST01&type=cdna").get_json()
    assert data["sequence"] == "ACGT"
    assert "type=cdna" in fake_ensembl[-1]


def test_ensembl_lookup_by_id(fake_ensembl: list[str]) -> None:
    ensembl.lookup_gene("homo_sapiens", "ENSG00000139618")
    assert "/lookup/id/ENSG00000139618" in fake_ensembl[0]


def test_ensembl_unavailable(client: FlaskClient, monkeypatch: pytest.MonkeyPatch) -> None:
    def fail(request: Any, timeout: float) -> None:
        raise ensembl.urllib.error.URLError("offline")

    monkeypatch.setattr(ensembl.urllib.request, "urlopen", fail)
    response = client.get("/api/ensembl/gene?q=ABC1")
    assert response.status_code == 502
    assert "Could not reach Ensembl" in response.get_json()["error"]


class TestSchema:
    def test_nested_and_optional(self) -> None:
        settings = build(PCRSettings, {"min_tm": 55, "gc": {"min_gc": 30}, "repeats": None})
        assert settings.min_tm == 55.0 and settings.gc.min_gc == 30.0
        target = build(TargetRange, {"inner_start": 5, "inner_end": None})
        assert target.inner_start == 5 and target.inner_end is None

    @pytest.mark.parametrize(
        "payload",
        [{"min_length": 20.5}, {"exclude_gc": 1}, {"min_tm": True}, {"gc": 5}, {"x": 1}],
    )
    def test_rejects_bad_types(self, payload: dict[str, Any]) -> None:
        with pytest.raises(SchemaError):
            build(PCRSettings, payload)

    def test_validation_errors_become_schema_errors(self) -> None:
        with pytest.raises(SchemaError, match="Tm"):
            build(PCRSettings, {"min_tm": 70})


# ------------------------------------------------------------ OligoN-Design


@pytest.fixture
def oligon_client(tmp_path: Any) -> FlaskClient:
    from poet_primers.refdb import Registry

    rng = random.Random(8)
    root = random_dna(rng, 300)
    group = "".join(
        b if i % 15 else "ACGT"[(("ACGT".index(b)) + 1) % 4] for i, b in enumerate(root)
    )

    def variant(seq: str) -> str:
        chars = list(seq)
        for i in rng.sample(range(len(chars)), 2):
            chars[i] = rng.choice("ACGT")
        return "".join(chars)

    lines = [f">t{i} Bacteria;Target;Genus_a\n{variant(group)}\n" for i in range(6)]
    lines += [f">e{i} Bacteria;Other;Genus_b\n{variant(root)}\n" for i in range(10)]
    fasta = tmp_path / "ref.fasta"
    fasta.write_text("".join(lines))
    config = tmp_path / "databases.ini"
    config.write_text(f"[databases]\nTest DB = {fasta}\n")
    registry = Registry(config=config, environ="")
    return create_app({"TESTING": True, "REFERENCE_DBS": registry}).test_client()


def test_oligon_databases_and_taxa(oligon_client: FlaskClient) -> None:
    data = oligon_client.get("/api/oligon/databases").get_json()
    assert [d["name"] for d in data["databases"]] == ["Test DB"]
    assert "available" in data["mafft"]
    status, data = post(
        oligon_client, "/oligon/taxa", {"source": {"database": "Test DB", "patterns": ["Genus_a"]}}
    )
    assert status == 200
    assert (data["sequences"], data["target"], data["excluding"]) == (16, 6, 10)
    assert {"rank": 1, "name": "Target", "sequences": 6} in data["taxa"]


def test_oligon_add_remove_database(oligon_client: FlaskClient, tmp_path: Any) -> None:
    fasta = tmp_path / "more.fasta"
    fasta.write_text(">x Bacteria;Y\nACGTACGT\n")
    status, data = post(oligon_client, "/oligon/databases", {"path": str(fasta)})
    assert status == 200, data
    assert data["added"] == "more" and data["editable"]
    assert [d["name"] for d in data["databases"]] == ["Test DB", "more"]
    assert "more = " in (tmp_path / "databases.ini").read_text()
    status, data = post(oligon_client, "/oligon/databases", {"path": str(fasta), "name": "B"})
    assert status == 400 and "already listed" in data["error"]

    response = oligon_client.delete("/api/oligon/databases/more")
    assert response.status_code == 200
    assert [d["name"] for d in response.get_json()["databases"]] == ["Test DB"]
    assert oligon_client.delete("/api/oligon/databases/more").status_code == 404


def test_oligon_databases_read_only_for_remote_clients(
    oligon_client: FlaskClient, tmp_path: Any
) -> None:
    remote = {"REMOTE_ADDR": "192.0.2.7"}
    data = oligon_client.get("/api/oligon/databases", environ_base=remote).get_json()
    assert data["editable"] is False
    response = oligon_client.post(
        "/api/oligon/databases", json={"path": str(tmp_path / "ref.fasta")}, environ_base=remote
    )
    assert response.status_code == 403
    response = oligon_client.delete("/api/oligon/databases/Test DB", environ_base=remote)
    assert response.status_code == 403
    assert "Test DB" in (tmp_path / "databases.ini").read_text()


def test_oligon_design_from_database(oligon_client: FlaskClient) -> None:
    body = {
        "source": {"database": "Test DB", "patterns": ["Genus_a"]},
        "settings": {"access": {"gene": ""}, "find": {"lengths": "16"}},
    }
    status, data = post(oligon_client, "/oligon", body)
    assert status == 200, data
    assert data["target_sequences"] == 6 and data["excluding_sequences"] == 10
    assert data["candidates"] and data["best"]
    first = data["candidates"][0]
    assert {"identifier", "sequence", "values", "rank", "passed_filter"} <= set(first)
    assert "mismatch1_indel" in data["columns"] and "Tm_NN" in data["columns"]
    # Tm settings change the probe Tm (DNA probe on RNA, Banerjee 2020, by default).
    dna = {**body, "settings": {**body["settings"], "tm": {"hybrid": "dna/dna"}}}
    status, data2 = post(oligon_client, "/oligon", dna)
    assert status == 200, data2
    tms = [c["values"]["Tm_NN"] for c in data["candidates"]]
    assert tms != [c["values"]["Tm_NN"] for c in data2["candidates"]]


def test_oligon_design_from_fasta(client: FlaskClient) -> None:
    body = {
        "source": {
            "target": ">t1\nACGTACGTTTGACCAGTAGG\n>t2\nACGTACGTTTGACCAGTAGC\n",
            "excluding": ">e1\nACGTACGTAAAAAAAAAAAA\n",
        },
        "settings": {"access": {"gene": ""}, "find": {"lengths": "12", "min_target": 1.0}},
    }
    status, data = post(client, "/oligon", body)
    assert status == 200, data
    assert {c["sequence"] for c in data["candidates"]} >= {"GTTTGACCAGTA"}


def test_oligon_map(client: FlaskClient) -> None:
    data = client.get("/api/oligon/map/16S").get_json()
    assert data["length"] == 1542
    assert data["runs"][0]["start"] == 1 and data["runs"][-1]["end"] == 1542
    assert [r["name"] for r in data["regions"] if r["name"].startswith("V")][:2] == ["V1", "V2"]
    assert client.get("/api/oligon/map/23S").status_code == 400


@pytest.mark.parametrize(
    ("body", "message"),
    [
        ({"source": {"database": "Nope", "patterns": ["x"]}}, "Unknown reference database"),
        ({"source": {"database": "Test DB"}}, "Enter a pattern"),
        ({"source": {"database": "Test DB", "patterns": ["zzz"]}}, "No target sequences"),
        ({"source": {"target": "", "excluding": ">e\nAC"}}, "no FASTA"),
        ({"source": {"path": "/etc/passwd"}}, "unknown field"),
        (
            {
                "source": {"database": "Test DB", "patterns": ["Genus_a"]},
                "settings": {"find": {"lengths": "4"}},
            },
            "between 6 and 100",
        ),
        (
            {
                "source": {"database": "Test DB", "patterns": ["Genus_a"]},
                "settings": {"find": {"gc_min": -0.1}},
            },
            "GC min must be between 0 and 1",
        ),
        (
            {
                "source": {"database": "Test DB", "patterns": ["Genus_a"]},
                "settings": {"find": {"gc_min": 0.6, "gc_max": 0.4}},
            },
            "minimum is above the maximum",
        ),
        (
            {
                "source": {"database": "Test DB", "patterns": ["Genus_a"]},
                "settings": {"filter": {"min_brightness": 2}},
            },
            "brightness must be between 0 and 1",
        ),
        (
            {
                "source": {"database": "Test DB", "patterns": ["Genus_a"]},
                "settings": {"rank": {"number": 0}},
            },
            "Best oligos must be at least 1",
        ),
    ],
)
def test_oligon_errors(oligon_client: FlaskClient, body: Any, message: str) -> None:
    status, data = post(oligon_client, "/oligon", body)
    assert status == 400 and message in data["error"], data


def test_oligon_hits(oligon_client: FlaskClient) -> None:
    body = {
        "source": {
            "target": ">t1 A;sp1\nAAACCCGGGTTT\n>t2 A;sp2\nTTTTTTTT\n",
            "excluding": ">e1 X;sp3\nAAACCAGGGTTT\n>e2\nGGGG\n",
        },
        "oligo": "CCCGGG",
        "max_edits": 1,
    }
    status, data = post(oligon_client, "/oligon/hits", body)
    assert status == 200, data
    assert data["target_hits"] == ["t1 A;sp1"] and data["target_missed"] == ["t2 A;sp2"]
    assert data["excluding_hits"] == [
        {"edits": 0, "names": []},
        {"edits": 1, "names": ["e1 X;sp3"]},
    ]
    status, data = post(oligon_client, "/oligon/hits", dict(body, oligo=""))
    assert status == 400 and "no sequence" in data["error"]


def test_oligo_search(oligon_client: FlaskClient) -> None:
    db = oligon_client.application.config["REFERENCE_DBS"].load("Test DB")
    oligo = db.records[0].seq[100:120]
    status, data = post(oligon_client, "/search", {"database": "Test DB", "oligo": oligo})
    assert status == 200, data
    assert data["total"] >= 1 and data["hits"][0]["position"] == 101
    status, data = post(
        oligon_client,
        "/search",
        {"database": "Test DB", "oligo": oligo, "patterns": ["Genus_b"], "max_edits": 2},
    )
    assert status == 200 and all(
        db.records[h["index"]].name.endswith("Genus_b") for h in data["hits"]
    )
    hit = data["hits"][0] if data["hits"] else {"index": 0, "name": db.records[0].name}
    body = {"database": "Test DB", "oligo": oligo, "max_edits": 2, **hit}
    body = {k: body[k] for k in ("database", "oligo", "max_edits", "index", "name")}
    status, data = post(oligon_client, "/search/record", body)
    assert status == 200 and data["sequence"] == db.records[body["index"]].seq and data["sites"]
    status, data = post(oligon_client, "/search/record", dict(body, name="other"))
    assert status == 400 and "search again" in data["error"]
    status, data = post(oligon_client, "/search", {"database": "Test DB", "oligo": "ACG"})
    assert status == 400 and "at least" in data["error"]
    status, data = post(
        oligon_client, "/search", {"database": "Test DB", "oligo": oligo, "strands": "-"}
    )
    assert status == 200 and all(h["strands"] == "-" for h in data["hits"])
    status, data = post(oligon_client, "/search/record", dict(body, strands="sideways"))
    assert status == 400 and "Strands" in data["error"]
