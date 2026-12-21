"""Tests for the OligoN-Design port (group-specific probes and primers)."""

from __future__ import annotations

import os
import random
import shutil
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path

import pytest

from poet_primers import oligon_access, oligon_thorough
from poet_primers.autodimer import AutoDimerSettings, Oligo, screen_dimers
from poet_primers.duplex import DnaParams, Hybrid, RnaDnaParams, analyse_duplex
from poet_primers.oligon import (
    AccessSettings,
    FilterSettings,
    FindSettings,
    OligoNSettings,
    RankColumn,
    RankSettings,
    Record,
    TestSettings,
    TmSettings,
    approximate_distances,
    auto_rank_columns,
    competition_ranks,
    count_approximate,
    filter_candidates,
    find_oligos,
    oligon_design,
    oligon_tm,
    parse_fasta,
    parse_lengths,
    probe_tm,
    rank_candidates,
    resolve_ranking,
    select_records,
    taxon_counts,
    to_fasta,
    to_tsv,
)
from poet_primers.oligon_thorough import (
    ThoroughSettings,
    hairpins,
    max_consecutive,
    mismatch_hits,
    mismatch_patterns,
    self_dimers,
)
from poet_primers.refdb import Registry, parse_spec
from poet_primers.sequence import reverse_complement

from .helpers import random_dna


def mutate(seq: str, rng: random.Random, n: int) -> str:
    chars = list(seq)
    for i in rng.sample(range(len(chars)), n):
        chars[i] = rng.choice([b for b in "ACGT" if b != chars[i]])
    return "".join(chars)


def family(
    rng: random.Random, n: int, length: int, mutations: int, base: str | None = None
) -> list[str]:
    root = base or random_dna(rng, length)
    return [mutate(root, rng, mutations) for _ in range(n)]


def edit_distance_in(pattern: str, text: str) -> int:
    """Reference: smallest edit distance of pattern to any substring of text (Sellers)."""
    prev = [0] * (len(text) + 1)
    for i, p in enumerate(pattern, 1):
        cur = [i] + [0] * len(text)
        for j, t in enumerate(text, 1):
            cur[j] = min(prev[j - 1] + (p != t), prev[j] + 1, cur[j - 1] + 1)
        prev = cur
    return min(prev)


# ------------------------------------------------------------------ input


def test_parse_fasta_normalises_like_readfasta() -> None:
    fs = parse_fasta(">a x;y\nac-gu\nAC\n>b\nTTTT\n>a x;y\nGGGG\n")
    assert [(r.name, r.seq) for r in fs.records] == [("a x;y", "GGGG"), ("b", "TTTT")]
    assert fs.records[0].id == "a" and fs.records[0].description == "x;y"
    text = " ".join(fs.warnings)
    assert "gaps" in text and "repeated" in text and "U to T" in text


@pytest.mark.parametrize(("text", "message"), [("", "no FASTA"), ("ACGT", "FASTA format")])
def test_parse_fasta_errors(text: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        parse_fasta(text)


def test_select_records_and_taxa() -> None:
    recs = [
        Record("a Bacteria;Actino;Bifidobacterium", "A"),
        Record("b Bacteria;Firm;Blautia", "C"),
        Record("c Bacteria;Actino;Collinsella", "G"),
    ]
    assert [r.id for r in select_records(recs, ["Actino"])] == ["a", "c"]
    assert [r.id for r in select_records(recs, ["Actino"], keep=False)] == ["b"]
    assert [r.id for r in select_records(recs, ["Blautia", "Collinsella"])] == ["b", "c"]
    counts = {(t.rank, t.name): t.sequences for t in taxon_counts(recs)}
    assert counts[(0, "Bacteria")] == 3 and counts[(1, "Actino")] == 2


def test_parse_lengths() -> None:
    assert parse_lengths("18 20") == [18, 20]
    assert parse_lengths("18-20") == [18, 19, 20]
    assert parse_lengths("20-18") == [20, 19, 18]
    assert parse_lengths("18,19,21-23") == [18, 19, 21, 22, 23]
    assert parse_lengths(" 18 , 21 - 22 ") == [18, 21, 22]
    with pytest.raises(ValueError, match="Invalid"):
        parse_lengths("x")


# -------------------------------------------------------------- findOligo


def test_find_oligos_counts_and_thresholds() -> None:
    target = ["AAAACCCCGG", "AAAACCCCTT", "TTAAAACCCC"]
    excluding = ["GGAAAACCCA", "AAAACCCCGA"]
    s = FindSettings(lengths="8", min_target=1.0, max_excluding=0.5, mismatches="1")
    found = find_oligos(target, excluding, s)
    rows = {seq: dict(zip(found.columns, vals, strict=True)) for _, seq, vals in found.rows}
    assert set(rows) == {"AAAACCCC"}
    r = rows["AAAACCCC"]
    assert r["hitsT"] == 3 and r["hitsE"] == 1 and r["hitsT_prop"] == 1.0
    assert r["revCom"] == "GGGGTTTT" and r["GC"] == 0.5
    assert r["Tm"] == 2 * 4 + 4 * 4  # Wallace below 14 nt
    # one substitution: AAAACCCA in the first excluding sequence
    assert r["mismatch1"] == 1
    assert found.rows[0][0] == "oligoN1"


def test_find_oligos_absolute_thresholds_and_gc() -> None:
    target = ["ACGTACGTAA", "ACGTACGTCC"]
    excluding = ["TTTTTTTTTT"]
    s = FindSettings(lengths="8", min_target=2, min_target_absolute=True, mismatches="0")
    assert [seq for _, seq, _ in find_oligos(target, excluding, s).rows] == ["ACGTACGT"]
    s = FindSettings(
        lengths="8", min_target=2, min_target_absolute=True, mismatches="0", gc_min=0.6
    )
    assert find_oligos(target, excluding, s).rows == ()


def test_find_oligos_decreasing_lengths_drop_nested() -> None:
    target = ["GATTACAGATTACA"] * 2
    s = FindSettings(lengths="14-13", min_target=1.0, mismatches="0")
    seqs = [seq for _, seq, _ in find_oligos(target, ["CCCCCCCCCCCCCCCC"], s).rows]
    assert seqs == ["GATTACAGATTACA"]  # both 13-mers are nested in the 14-mer
    s = FindSettings(lengths="13 14", min_target=1.0, mismatches="0")
    assert len(find_oligos(target, ["CCCCCCCCCCCCCCCC"], s).rows) == 3


def test_oligon_tm() -> None:
    assert oligon_tm("ACGTACGTACGTACGTAC") == round(64.9 + 41 * (9 - 16.4) / 18, 2)


@pytest.mark.parametrize(
    "settings",
    [FindSettings(lengths="5"), FindSettings(min_target=1.5), FindSettings(mismatches="5")],
)
def test_find_oligos_rejects_bad_settings(settings: FindSettings) -> None:
    with pytest.raises(ValueError):
        find_oligos(["ACGT" * 10], ["ACGT" * 10], settings)


# --------------------------------------------------------------- testOligo


def test_approximate_distances_match_reference() -> None:
    rng = random.Random(3)
    for _ in range(30):
        oligo = random_dna(rng, rng.randint(10, 20))
        seqs = [random_dna(rng, rng.randint(20, 80)) for _ in range(6)]
        # plant near-matches
        seqs[0] = seqs[0][:5] + mutate(oligo, rng, 1) + seqs[0][5:]
        seqs[1] = seqs[1][:7] + oligo[:4] + oligo[5:] + seqs[1][7:]  # deletion
        seqs[2] = seqs[2][:3] + oligo[:6] + "A" + oligo[6:] + seqs[2][3:]  # insertion
        for limit in (1, 2, 3):
            got = approximate_distances(oligo, seqs, limit)
            want = [min(edit_distance_in(oligo, s), limit + 1) for s in seqs]
            assert got == want, (oligo, limit)


def test_count_approximate_counts_exact_hits_too() -> None:
    assert count_approximate(
        "ACGTTGCAAC", ["xxACGTTGCAACxx", "ACGTTGCATC", "GGGGGGGGGG"], [1, 2]
    ) == {
        1: 2,
        2: 2,
    }


# ------------------------------------------------------------ testThorough


def test_self_dimers_and_hairpins() -> None:
    # AutoDimer screens, as in the AutoDimer tab.
    oligo = "GAATTCGAATTCAAGG"
    expected = screen_dimers([Oligo("oligo", oligo)], AutoDimerSettings(min_score=7)).hits
    assert self_dimers(oligo, 7) == tuple(expected) and expected
    assert all(d.self_dimer and d.score >= 7 for d in expected)
    assert self_dimers("AAAAAAAAAAAAAAAAAA", 3) == ()
    assert self_dimers("GAATTCNNGAATTC", 7)  # degenerate bases read as N
    hp = hairpins("GGGGGCAAAAGCCCCC", 4)
    assert hp and all(h.score >= 4 for h in hp)
    assert hairpins("AAAAAAAAAAAAAAAAAA", 4) == ()
    assert max_consecutive("ACGGGTTA") == 3


def test_mismatch_patterns() -> None:
    pats = mismatch_patterns("ACGR", [1], indels=True)
    assert [p.regex for p in pats] == [".CG(A|G)", "A.{0,2}G(A|G)", "AC.{0,2}(A|G)", "ACG."]
    assert len(mismatch_patterns("ACGTACGT", [2], indels=False)) == 28


def test_mismatch_hits_counts_each_sequence_once() -> None:
    oligo = "ACGTACGTAC"
    exc = [
        ("e1", "TTACGTACGTCCTT"),
        ("e2", "TTACGTTCGTACTT"),
        ("e3", "GGGGGGGGGGGG"),
        ("e4", oligo),
    ]
    hits = mismatch_hits(oligo, exc, [1, 2], indels=False)
    # e4 is the exact oligo (not a mismatch hit); e1 and e2 differ at one position
    assert [(h.mismatches, h.hits) for h in hits] == [(1, 2), (2, 2)]
    assert set(hits[0].identities) == {"e1", "e2"}


# --------------------------------------------------- filterLog, selectLog


def test_competition_ranks() -> None:
    assert competition_ranks([3, 1, 3, 2], descending=False) == [3, 1, 3, 2]
    assert competition_ranks([3, 1, 3, 2], descending=True) == [1, 4, 1, 3]


def test_rank_is_numeric_not_text() -> None:
    rows = [{"hitsE": 10}, {"hitsE": 9}]
    assert rank_candidates(rows, [RankColumn("hitsE", "ascending", 1.0)]) == [2, 1]


def test_rank_weights_and_defaults() -> None:
    cols = ["hitsT", "hitsE", "average_brightness"]
    ranking = resolve_ranking(RankSettings(weights="1 0 0"), cols, cols)
    assert [r.order for r in ranking] == ["descending", "ascending", "descending"]
    rows = [
        {"hitsT": 1, "hitsE": 0, "average_brightness": 1},
        {"hitsT": 5, "hitsE": 9, "average_brightness": 0},
    ]
    assert rank_candidates(rows, ranking) == [2, 1]
    with pytest.raises(ValueError, match="not in the results"):
        resolve_ranking(RankSettings(columns="nope"), cols, cols)


def test_auto_rank_columns() -> None:
    cols = ["hitsT", "hitsE", "mismatch1", "mismatch1_indel", "average_brightness"]
    assert auto_rank_columns(cols, False) == [
        "hitsT",
        "hitsE",
        "mismatch1_indel",
        "average_brightness",
    ]
    assert auto_rank_columns(["hitsT", "hitsE", "mismatch1"], False) == [
        "hitsT",
        "hitsE",
        "mismatch1",
    ]


def test_filter_candidates() -> None:
    cols = ["GC", "hitsT_prop", "mismatch1_indel", "region", "class", "average_brightness"]
    rows = [
        {
            "GC": 0.5,
            "hitsT_prop": 0.9,
            "mismatch1_indel": 3,
            "region": "V1-C2",
            "class": "II",
            "average_brightness": 0.7,
        },
        {
            "GC": 0.7,
            "hitsT_prop": 0.9,
            "mismatch1_indel": 0,
            "region": "C10",
            "class": "V",
            "average_brightness": 0.1,
        },
    ]
    assert filter_candidates(cols, rows, FilterSettings(gc_max=0.6)) == [True, False]
    assert filter_candidates(cols, rows, FilterSettings(min_class="III")) == [True, False]
    assert filter_candidates(cols, rows, FilterSettings(regions=("C1",))) == [False, False]
    assert filter_candidates(cols, rows, FilterSettings(regions=("C2",))) == [True, False]
    assert filter_candidates(cols, rows, FilterSettings(max_mismatch1=1, absolute=True)) == [
        False,
        True,
    ]
    with pytest.raises(ValueError, match="not run"):
        filter_candidates(cols, rows, FilterSettings(max_hairpin=1))


# ----------------------------------------------------------- accessibility


def test_access_maps() -> None:
    for gene, length in (("16S", 1542), ("18S", 1800)):
        amap = oligon_access.access_map(gene)
        assert len(amap.positions) == length
        assert set(amap.template) <= set("ACGT")
    assert oligon_access.brightness_class(0.61) == "II"
    assert oligon_access.brightness_class(0.05) == "VI"


def test_consensus() -> None:
    rows = ["ACGT-", "ACGTA", "ACCT-", "TCGT-"]
    # 3 gaps of 4 is below the 0.8 gap threshold, so the last column keeps its A
    assert oligon_access.consensus(rows, most_abundant=True) == "ACGTA"
    assert oligon_access.consensus(["ACGT-", "ACGT-", "ACCT-", "TCGTA", "TCGT-"]) == "WCGT"
    assert oligon_access.consensus(["AC", "AG", "AT"], base_threshold=0.3) == "AB"


def test_placements_from_alignment_and_rate() -> None:
    records = {
        "Escherichia_coli_template": "AA-ATTGAAG",
        "x_consensus_mostAbundant": "-AAATTGAAG",
        "oligoN1": "--AATT----",
    }
    placements = oligon_access.placements_from_alignment(records, ["oligoN1"])
    p = placements["oligoN1"]
    # columns 3-6: template positions 2 (gap column repeats 2), 3, 4, 5; consensus start 2
    assert p.template_positions == (2, 3, 4, 5) and p.target_start == 2
    rating = oligon_access.rate(p, "16S")
    assert rating.template_start == 2 and rating.region == "C1"


def test_fallback_placement_finds_template_position() -> None:
    rng = random.Random(5)
    template = oligon_access.access_map("16S").template
    target = [mutate(template[300:1100], rng, 20) for _ in range(3)]
    oligo = target[0][400:418]
    placed = oligon_access.rate_access(target, {"o": oligo}, "16S", mafft=False)
    assert placed.method == "approximate"
    assert abs(placed.ratings["o"].template_start - 701) <= 2


@pytest.mark.skipif(oligon_access.find_mafft() is None, reason="MAFFT not installed")
def test_mafft_placement_matches_template_position() -> None:
    rng = random.Random(9)
    template = oligon_access.access_map("16S").template
    target = [mutate(template[200:900], rng, 10) for _ in range(4)]
    oligo = template[500:520]
    placed = oligon_access.rate_access(target, {"oligoN1": oligo}, "16S")
    assert placed.method == "mafft"
    assert placed.ratings["oligoN1"].template_start == 501


# ---------------------------------------------------------------- pipeline


def synthetic_sets(seed: int = 1) -> tuple[list[Record], list[Record]]:
    rng = random.Random(seed)
    template = oligon_access.access_map("16S").template[:500]
    group = mutate(template, rng, 25)
    target = [Record(f"t{i} Bacteria;G1", s) for i, s in enumerate(family(rng, 8, 0, 2, group))]
    excluding = [
        Record(f"e{i} Bacteria;G2", s) for i, s in enumerate(family(rng, 15, 0, 25, template))
    ]
    return target, excluding


def test_oligon_design_pipeline() -> None:
    target, excluding = synthetic_sets()
    result = oligon_design(
        target,
        excluding,
        OligoNSettings(access=AccessSettings("16S"), thorough=True, max_thorough=5),
        mafft=False,
    )
    assert result.candidates and result.best
    assert "mismatch2_indel" in result.columns and "Ecoli_start_position" in result.columns
    assert "self-dimer_count" in result.columns and "Tm_NN" in result.columns
    assert result.thorough_tested == 5 and result.access_method == "approximate"
    ranked = [c for c in result.candidates if c.rank is not None]
    assert len(ranked) == 5 and all(c.thorough is not None for c in ranked)
    best = {c.identifier: c for c in result.candidates}[result.best[0]]
    assert best.rank == 1 and best.values["hitsE"] == 0
    log = to_tsv(result)
    assert log.splitlines()[0].startswith("identifier\tsequence\trevCom\tlength\tGC\tTm")
    assert to_tsv(result, best_only=True).splitlines()[0].endswith("\trank")
    assert to_fasta(result.candidates[:1], probes=True).startswith(">oligoN1_revCom\n")


def test_probe_tm_matches_duplex_tab() -> None:
    oligo = "GCTGCCTCCCGTAGGAGT"  # 16S, target sense
    probe = reverse_complement(oligo)
    default = TmSettings()
    assert default.hybrid is Hybrid.DNA_RNA and default.params is RnaDnaParams.BANERJEE_2020
    expected = analyse_duplex(
        probe, Hybrid.DNA_RNA, default.conditions, params=RnaDnaParams.BANERJEE_2020
    )
    assert probe_tm(oligo, default) == pytest.approx(expected.thermo.tm)
    dna = TmSettings(hybrid=Hybrid.DNA_DNA)
    assert dna.params is DnaParams.SANTALUCIA_1998
    assert probe_tm(oligo, dna) == pytest.approx(
        analyse_duplex(probe, Hybrid.DNA_DNA, dna.conditions).thermo.tm
    )
    with pytest.raises(ValueError, match="DMSO"):
        TmSettings(dmso_percent=50)


def test_xiang_params_warn() -> None:
    target, excluding = synthetic_sets(2)
    tm = TmSettings(rna_dna_params=RnaDnaParams.XIANG_2022)
    settings = OligoNSettings(test=TestSettings("0"), access=AccessSettings(""), tm=tm)
    result = oligon_design(target, excluding, settings)
    assert any("not been peer-reviewed" in w for w in result.warnings)
    plain = OligoNSettings(test=TestSettings("0"), access=AccessSettings(""))
    assert not any("peer-reviewed" in w for w in oligon_design(target, excluding, plain).warnings)


def test_oligon_design_without_tests() -> None:
    target, excluding = synthetic_sets(2)
    result = oligon_design(
        target,
        excluding,
        OligoNSettings(
            find=FindSettings(mismatches="1"), test=TestSettings("0"), access=AccessSettings("")
        ),
    )
    assert "mismatch1" in result.columns and "mismatch1_indel" not in result.columns
    assert [r.column for r in result.ranking] == ["hitsT", "hitsE", "mismatch1"]


def test_cli_oligon(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    from poet_primers import cli

    target, excluding = synthetic_sets(3)
    (tmp_path / "t.fasta").write_text("".join(f">{r.name}\n{r.seq}\n" for r in target))
    (tmp_path / "e.fasta").write_text("".join(f">{r.name}\n{r.seq}\n" for r in excluding))
    prefix = str(tmp_path / "run")
    code = cli.main(
        ["oligon", "-t", str(tmp_path / "t.fasta"), "-e", str(tmp_path / "e.fasta"),
         "-o", prefix, "-a", "-n", "3", "--workers", "1"]
    )  # fmt: skip
    assert code == 0
    out = capsys.readouterr().out
    assert out.startswith("rank\tidentifier\tsequence")
    for suffix in ("_log.tsv", "_candidates.fasta", "_best.tsv"):
        assert Path(prefix + suffix).is_file()
    best = Path(prefix + "_best.tsv").read_text().splitlines()
    assert best[0].endswith("\trank") and len(best) >= 4


def test_cli_oligon_database(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    from poet_primers import cli

    target, excluding = synthetic_sets(4)
    db = tmp_path / "db.fasta"
    db.write_text("".join(f">{r.name}\n{r.seq}\n" for r in [*target, *excluding]))
    code = cli.main(
        ["oligon", "--reference-db", f"DB={db}", "--database", "DB", "--pattern", "G1",
         "-o", str(tmp_path / "x"), "-a", "--workers", "1"]
    )  # fmt: skip
    assert code == 0
    assert "Target: 8 sequences; excluding: 15 sequences" in capsys.readouterr().err
    assert (
        cli.main(["oligon", "--database", "nope", "--pattern", "x", "--reference-db", f"DB={db}"])
        == 1
    )


# ------------------------------------------------------- reference databases


def test_registry(tmp_path: Path) -> None:
    fasta = tmp_path / "db.fasta"
    fasta.write_text(">a Bacteria;X\nACGT\n>b Bacteria;Y\nGGCC\n")
    config = tmp_path / "databases.ini"
    config.write_text(f"[databases]\nMy DB = {fasta}\n")
    reg = Registry(["Other=/nonexistent.fasta"], config=config, environ="")
    assert [(d.name, d.source) for d in reg.databases()] == [
        ("My DB", "config"),
        ("Other", "command line"),
    ]
    assert len(reg.load("My DB")) == 2
    assert reg.load("My DB") is reg.load("My DB")  # cached
    with pytest.raises(KeyError):
        reg.load("missing")
    with pytest.raises(ValueError, match="cannot read"):
        reg.load("Other")
    assert parse_spec("x=/a/b.fa") == ("x", "/a/b.fa")
    assert parse_spec("/a/b.fa") == ("b", "/a/b.fa")


def test_registry_add_remove_keeps_other_lines(tmp_path: Path) -> None:
    fasta = tmp_path / "db.fasta"
    fasta.write_text("\n>a Bacteria;X\nACGT\n")
    other = tmp_path / "other.fa"
    other.write_text(">b\nGG\n")
    config = tmp_path / "databases.ini"
    original = (
        "# my databases\n[general]\nx = 1\n\n[databases]\n"
        "Old = /old.fasta\n  continued\n; keep me\n\n[later]\ny = 2"
    )
    config.write_text(original)
    reg = Registry(config=config, environ="")
    added = reg.add("", str(fasta))
    assert (added.name, added.source) == ("db", "config")
    assert reg.add("Other DB", str(other)).path == str(other.resolve())
    assert [d.name for d in reg.databases()] == ["Old", "db", "Other DB"]
    text = config.read_text()
    assert text.startswith("# my databases\n[general]\nx = 1\n")
    assert f"; keep me\ndb = {fasta}\nOther DB = {other}\n\n[later]\ny = 2\n" in text
    reg.remove("Old")
    assert "Old" not in config.read_text() and "continued" not in config.read_text()
    assert "; keep me" in config.read_text()
    reg.remove("db")
    reg.remove("Other DB")
    assert reg.databases() == []
    with pytest.raises(KeyError):
        reg.remove("Other DB")


def test_registry_add_creates_config_and_validates(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fasta"
    fasta.write_text(">a\nACGT\n")
    config = tmp_path / "new" / "databases.ini"
    reg = Registry(["CLI=/cli.fasta"], config=config, environ="")
    reg.add("Ref", str(fasta))
    assert config.read_text() == f"[databases]\nRef = {fasta}\n"
    not_fasta = tmp_path / "notes.txt"
    not_fasta.write_text("hello\n")
    for name, path, message in [
        ("Ref", str(fasta), "already exists"),
        ("CLI", str(fasta), "already exists"),
        ("Again", str(fasta), "already listed"),
        ("X", "", "Enter the path"),
        ("X", "relative.fasta", "full path"),
        ("X", str(tmp_path / "missing.fasta"), "no such file"),
        ("X", str(not_fasta), "not a FASTA file"),
        ("A=B", str(not_fasta), "cannot contain"),
        ("#x", str(not_fasta), "cannot contain"),
        ("x" * 101, str(not_fasta), "at most"),
    ]:
        with pytest.raises(ValueError, match=message):
            reg.add(name, path)
    assert config.read_text() == f"[databases]\nRef = {fasta}\n"
    with pytest.raises(KeyError):
        reg.remove("CLI")  # not in databases.ini


# ---------------------------------------------------------------- parity

OLIGON_DIR = os.environ.get("OLIGON_DESIGN_DIR")
parity = pytest.mark.skipif(
    not OLIGON_DIR,
    reason="set OLIGON_DESIGN_DIR to OligoN-Design's scripts (or an env's bin) to compare",
)

_BIO_SHIM = """
_C = str.maketrans("ACGTMRWSYKVHDBNXacgtmrwsykvhdbnx", "TGCAKYWSRMBDHVNXtgcakywsrmbdhvnx")
class Seq(str):
    def reverse_complement(self):
        return Seq(str(self).translate(_C)[::-1])
"""


def _run_script(
    tmp_path: Path, name: str, args: Sequence[str], patch: dict[str, str] | None = None
) -> None:
    assert OLIGON_DIR
    source = (Path(OLIGON_DIR) / name).read_text(encoding="utf-8")
    for old, new in (patch or {}).items():
        assert old in source, f"{name}: patch target not found"
        source = source.replace(old, new)
    script = tmp_path / f"{name}.py"
    script.write_text(source, encoding="utf-8")
    env = dict(os.environ)
    try:
        import Bio  # noqa: F401
    except ImportError:
        shim = tmp_path / "shim" / "Bio"
        shim.mkdir(parents=True, exist_ok=True)
        (shim / "__init__.py").write_text("")
        (shim / "Seq.py").write_text(_BIO_SHIM)
        env["PYTHONPATH"] = str(shim.parent)
    subprocess.run(
        [sys.executable, str(script), *args], check=True, capture_output=True, cwd=tmp_path, env=env
    )


def _read_tsv(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"), strict=True)) for line in lines[1:] if line.strip()]


def _write_fasta(path: Path, seqs: Sequence[str], prefix: str) -> None:
    path.write_text("".join(f">{prefix}{i}\n{s}\n" for i, s in enumerate(seqs)))


CENTRE_BUG = "centeredCheck(poligo, val, bases=flank)"


@parity
@pytest.mark.parametrize("seed", range(4))
def test_parity_find_oligo(tmp_path: Path, seed: int) -> None:
    rng = random.Random(seed)
    root = random_dna(rng, 200)
    group = mutate(root, rng, 20)  # the target group differs from the rest at 20 sites
    target = family(rng, 12, 0, 2, group)
    excluding = family(rng, 30, 0, 4, root) + [random_dna(rng, 150) for _ in range(5)]
    _write_fasta(tmp_path / "t.fasta", target, "t")
    _write_fasta(tmp_path / "e.fasta", excluding, "e")
    lengths, minimum, spec = rng.choice([("12 14", "0.6", "0.1"), ("16-14", "8", "2")])
    _run_script(
        tmp_path,
        "findOligo",
        ["-t", "t.fasta", "-e", "e.fasta", "-o", "out.tsv", "-l", *lengths.split(),
         "-m", minimum, "-s", spec, "-n", "1", "2", "-b", "3", "-c", "4", "-v"],
        # findOligo checks centred mismatches against the flank width; POET uses the centre.
        patch={CENTRE_BUG: CENTRE_BUG.replace("flank", "center")},
    )  # fmt: skip
    expected = _read_tsv(tmp_path / "out.tsv") if (tmp_path / "out.tsv").exists() else []
    settings = FindSettings(
        lengths=lengths,
        min_target=float(minimum),
        min_target_absolute="." not in minimum,
        max_excluding=float(spec),
        max_excluding_absolute="." not in spec,
        mismatches="1 2",
        flank=3,
        centre=4,
    )
    found = find_oligos(target, excluding, settings)
    got = [
        {
            "identifier": i,
            "sequence": s,
            **{k: str(v) for k, v in zip(found.columns, vals, strict=True)},
        }
        for i, s, vals in found.rows
    ]
    assert got == expected
    assert len(expected) >= 3, "the random sets should give candidates"


@parity
def test_parity_select_log(tmp_path: Path) -> None:
    rng = random.Random(4)
    head = ["identifier", "sequence", "hitsT", "hitsE", "mismatch1_indel", "average_brightness"]
    rows = []
    for i in range(40):
        rows.append(
            {
                "identifier": f"oligoN{i + 1}",
                "sequence": random_dna(rng, 18),
                # equal-width values: selectLog's text ordering equals numeric ordering
                "hitsT": rng.randint(10, 99),
                "hitsE": rng.randint(10, 30),
                "mismatch1_indel": rng.randint(10, 99),
                "average_brightness": round(rng.uniform(0.1, 0.9), 2),
            }
        )
    (tmp_path / "log.tsv").write_text(
        "\t".join(head) + "\n" + "".join("\t".join(str(r[h]) for h in head) + "\n" for r in rows)
    )
    _run_script(
        tmp_path,
        "selectLog",
        ["-f", "log.tsv", "-c", "hitsT", "hitsE", "mismatch1_indel", "average_brightness",
         "-n", "6", "-o", "best.tsv", "-v"],
    )  # fmt: skip
    expected = {r["identifier"]: int(r["rank"]) for r in _read_tsv(tmp_path / "best.tsv")}
    ranking = resolve_ranking(RankSettings(), head[2:], head[2:])
    ranks = rank_candidates(rows, ranking)
    got = {r["identifier"]: rk for r, rk in zip(rows, ranks, strict=True) if rk <= 6}
    assert got == expected


@parity
def test_parity_rate_access(tmp_path: Path) -> None:
    rng = random.Random(11)
    template = oligon_access.access_map("16S").template
    # an alignment with gaps in the template and consensus, and two oligos
    t_row = template[:300] + "--" + template[300:]
    c_row = "-" * 5 + t_row[5:]
    o1 = "-" * 290 + t_row[290:312] + "-" * (len(t_row) - 312)
    o2 = "-" * 1000 + t_row[1000:1020] + "-" * (len(t_row) - 1020)
    records = {
        "Escherichia_coli_template": t_row,
        "tgt_consensus_t70_b30_g80_mostAbundant": c_row,
        "oligoN1": o1.replace("-", "-"),
        "oligoN2": o2,
    }
    (tmp_path / "aln.fasta").write_text("".join(f">{k}\n{v}\n" for k, v in records.items()))
    _run_script(tmp_path, "rateAccess", ["-f", "aln.fasta", "-a", "16S", "-o", "out.tsv", "-v"])
    expected = {r["identifier"]: r for r in _read_tsv(tmp_path / "out.tsv")}
    placements = oligon_access.placements_from_alignment(records, ["oligoN1", "oligoN2"])
    for name, p in placements.items():
        got = oligon_access.rate(p, "16S")
        want = expected[name]
        assert str(got.start_position) == want["start_position"]
        assert str(got.template_start) == want["Ecoli_start_position"]
        assert set(got.region.split("-")) == set(want["region"].split("-"))  # a set there
        assert str(got.average_max) == want["average_max_brightness"]
        assert str(got.average_min) == want["average_min_brightness"]
        assert str(got.average) == want["average_brightness"]
        assert got.bright_class == want["class"]
    del rng


@parity
@pytest.mark.parametrize("seed", range(3))
def test_parity_test_thorough(tmp_path: Path, seed: int) -> None:
    rng = random.Random(seed)
    root = random_dna(rng, 120)
    excluding = family(rng, 25, 0, 6, root)
    oligos = [root[i : i + 16] for i in (10, 40, 70)] + ["GAATTCGAATTCAAGG"]
    _write_fasta(tmp_path / "o.fasta", oligos, "oligoN")
    _write_fasta(tmp_path / "e.fasta", excluding, "e")
    _run_script(
        tmp_path,
        "testThorough",
        ["-f", "o.fasta", "-e", "e.fasta", "-m", "1", "2", "-b", "3", "-c", "4",
         "-t", "table.tsv", "-o", "detail.txt", "-v"],
        # testThorough files 1-mismatch hits at position 2 under 2 mismatches; POET does not.
        patch={"if tmp > 2:": "if tmp > 0:", "if n > 2:": "if n > 0:"},
    )  # fmt: skip
    expected = _read_tsv(tmp_path / "table.tsv")
    names = [f"e{i}" for i in range(len(excluding))]
    pairs = list(zip(names, excluding, strict=True))
    # Self-dimers and hairpins come from AutoDimer, so only the rest is compared.
    s = ThoroughSettings(self_dimer=0, hairpin=0, mismatches="1 2", flank=3, centre=4)
    for row, oligo in zip(expected, oligos, strict=True):
        res = oligon_thorough.thorough(oligo, pairs, s)
        assert int(row["max_consecutive"]) == res.max_consecutive
        for h in res.mismatches:
            assert int(row[f"mismatch{h.mismatches}_thorough"]) == h.hits
            assert int(row[f"mismatch{h.mismatches}_flanks3_thorough"]) == h.flanks
            assert int(row[f"mismatch{h.mismatches}_center4_thorough"]) == h.centre


@parity
@pytest.mark.skipif(not (shutil.which("agrep") and shutil.which("bc")), reason="needs agrep and bc")
def test_parity_test_oligo(tmp_path: Path) -> None:
    rng = random.Random(21)
    root = random_dna(rng, 150)
    excluding = family(rng, 40, 0, 8, root)
    oligos = [root[i : i + 16] for i in range(0, 120, 15)]
    _write_fasta(tmp_path / "o.fasta", oligos, "oligoN")
    _write_fasta(tmp_path / "e.fasta", excluding, "e")
    assert OLIGON_DIR
    subprocess.run(
        ["bash", str(Path(OLIGON_DIR) / "testOligo"), "-p", "o.fasta", "-e", "e.fasta",
         "-o", "out.tsv", "-m", "1 2", "-v"],
        check=True, capture_output=True, cwd=tmp_path,
    )  # fmt: skip
    for row, oligo in zip(_read_tsv(tmp_path / "out.tsv"), oligos, strict=True):
        counts = count_approximate(oligo, excluding, [1, 2])
        assert int(row["mismatch1_indel"]) == counts[1]
        assert int(row["mismatch2_indel"]) == counts[2]


def test_oligo_hits() -> None:
    from poet_primers.oligon import EditHits, Record, oligo_hits

    target = [Record("t1 A;B;sp1", "AAACCCGGGTTT"), Record("t2 A;B;sp2", "TTTTTTTT")]
    excluding = [
        Record("e1 X;sp3", "AAACCCGGGTTT"),  # exact
        Record("e2 X;sp3", "AAACCAGGGTTT"),  # 1 substitution
        Record("e3", "AAACCCGGTTT"),  # 1 deletion
        Record("e4", "AAACAAGGGTTT"),  # 2 substitutions
        Record("e5", "GGGGGGGG"),
    ]
    hits = oligo_hits("cccggg", target, excluding, 2)
    assert hits.target == 2 and hits.target_hits == ("t1 A;B;sp1",)
    assert hits.target_missed == ("t2 A;B;sp2",)
    assert hits.excluding == 5 and hits.max_edits == 2
    assert hits.excluding_hits == (
        EditHits(0, ("e1 X;sp3",)),
        EditHits(1, ("e2 X;sp3", "e3")),
        EditHits(2, ("e4",)),
    )
    assert [g.edits for g in oligo_hits("CCCGGG", target, excluding, 0).excluding_hits] == [0]
    with pytest.raises(ValueError, match="no sequence"):
        oligo_hits(" ", target, excluding)
    with pytest.raises(ValueError, match="between 0"):
        oligo_hits("ACGT", target, excluding, 9)
