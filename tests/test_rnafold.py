"""Tests for the RNAfold wrapper."""

from __future__ import annotations

import pytest
import RNA
from flask.testing import FlaskClient

from poet_primers.rnafold import EnergyParams, FoldSettings, fold, prepare_sequence
from poet_primers.web import create_app

# The example from the RNAfold tutorial
# (https://www.tbi.univie.ac.at/RNA/usage/tutorial/RNAfold.html), RNAfold -p --MEA.
TUTORIAL = "CUACGGCGCGGCGCCCUUGGCGA"
TUTORIAL_OUTPUT = """\
>sequence
CUACGGCGCGGCGCCCUUGGCGA
...........((((...)))). ( -5.00)
....{,{{...||||...)}}}. [ -5.72]
....................... {  0.00 d=4.66}
......((...))((...))... {  2.90 MEA=14.79}
 frequency of mfe structure in ensemble 0.311796; ensemble diversity 6.36
"""


def test_tutorial_output() -> None:
    result = fold(TUTORIAL)
    assert result.text == TUTORIAL_OUTPUT
    assert [s.kind for s in result.structures] == ["mfe", "centroid", "mea"]
    mfe = result.structures[0]
    assert mfe.energy == -5.0
    assert len(mfe.coordinates) == len(TUTORIAL)
    assert result.ensemble is not None
    assert result.ensemble.free_energy == -5.72
    assert len(result.ensemble.paired) == len(result.ensemble.entropy) == len(TUTORIAL)
    assert all(1 <= i < j <= len(TUTORIAL) for i, j, _ in result.ensemble.pairs)


def test_matches_viennarna_directly() -> None:
    seq = "GGGAAAUCCCGCGCGAAAGCGCGAUUUCCC"
    structure, energy = RNA.fold(seq)
    result = fold(f">hp\n{seq}", FoldSettings(partition=False))
    assert result.name == "hp"
    assert result.ensemble is None
    assert result.structures[0].structure == structure
    assert result.structures[0].energy == round(energy, 2)


def test_dna_parameters_and_restore() -> None:
    seq = "ACGTTGCAAAAAGCAACGT"
    dna = fold(seq, FoldSettings(params=EnergyParams.DNA_MATHEWS_2004, partition=False))
    assert dna.sequence == seq
    rna = fold(seq, FoldSettings(partition=False))
    assert rna.sequence == seq.replace("T", "U")
    assert dna.structures[0].energy != rna.structures[0].energy
    # The global parameter set is back to Turner 2004 afterwards.
    assert RNA.fold(seq.replace("T", "U"))[1] == pytest.approx(rna.structures[0].energy, abs=0.01)


def test_options() -> None:
    seq = "GGGAAAUCCCGCGCGAAAGCGCGAUUUCCC"
    blocked = fold(seq, FoldSettings(constraint="x" * 10 + "." * 20, partition=False))
    assert blocked.structures[0].structure.startswith("." * 10)
    circular = fold(seq, FoldSettings(circular=True, dangles=0))
    assert len(circular.structures[0].coordinates) == len(seq)
    salty = fold(seq, FoldSettings(salt_mm=50, partition=False))
    standard = fold(seq, FoldSettings(partition=False))
    assert salty.structures[0].energy > standard.structures[0].energy


@pytest.mark.parametrize(
    ("text", "settings", "message"),
    [
        ("", FoldSettings(), "No sequence"),
        ("ACGZ", FoldSettings(), "Unexpected"),
        ("ACGU", FoldSettings(dangles=1), "Dangles"),
        ("ACGU", FoldSettings(constraint="..."), "constraint has 3"),
        ("ACGU", FoldSettings(constraint="((.."), "Unbalanced"),
        ("ACGU", FoldSettings(constraint="ab.."), "may only contain"),
    ],
)
def test_errors(text: str, settings: FoldSettings, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        fold(text, settings)


def test_prepare_sequence() -> None:
    assert prepare_sequence("acgt u", dna=False) == ("sequence", "ACGUU")
    assert prepare_sequence(">x y\nACGU", dna=True) == ("x y", "ACGT")


@pytest.fixture
def client() -> FlaskClient:
    return create_app({"TESTING": True}).test_client()


def test_api(client: FlaskClient) -> None:
    defaults = client.get("/api/defaults").get_json()["rnafold"]
    assert defaults["params"] == "turner2004"
    response = client.post("/api/rnafold", json={"sequence": TUTORIAL})
    assert response.status_code == 200
    data = response.get_json()
    assert data["structures"][0]["structure"] == "...........((((...))))."
    assert data["settings"]["dangles"] == 2
    response = client.post("/api/rnafold", json={"sequence": "ACGZ"})
    assert response.status_code == 400
    response = client.post("/api/rnafold", json={"sequence": TUTORIAL, "settings": {"params": "x"}})
    assert response.status_code == 400


def test_cli(capsys: pytest.CaptureFixture[str]) -> None:
    from poet_primers.cli import main

    assert main(["rnafold", TUTORIAL, "-p"]) == 0
    assert capsys.readouterr().out == TUTORIAL_OUTPUT
    assert main(["rnafold", "ACGZ"]) == 1
