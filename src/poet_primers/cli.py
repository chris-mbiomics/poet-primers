"""Command-line entry point: ``poet-primers serve`` (browser or desktop window), quick primer
analysis, AutoDimer, OligoN-Design and RNAfold. Without a command, POET opens in its desktop
window."""

from __future__ import annotations

import argparse
import sys
import webbrowser
from collections.abc import Sequence

from . import __version__
from .autodimer import AutoDimerSettings, full_report, parse_oligos, screen_dimers, screen_hairpins
from .report import analyse_pair

SERVE_PORT = 8000
# Fixed so the window's localStorage origin (and thus saved preferences) is stable.
WINDOW_PORT = 8765


def main(argv: Sequence[str] | None = None) -> int:
    # Finder passes -psn_* on some macOS versions when an app is double-clicked.
    arguments = [a for a in (sys.argv[1:] if argv is None else argv) if not a.startswith("-psn_")]
    if not arguments:  # double-click / bare `poet-primers`: open the desktop window
        from ._winconsole import hide_if_owned

        hide_if_owned()
        arguments = ["serve", "--window"]

    parser = argparse.ArgumentParser(
        prog="poet-primers",
        description="Primer design for PCR, bisulphite PCR, real-time PCR and sequencing. "
        "Run without a command to open POET in its own desktop window.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    serve = commands.add_parser("serve", help="start the web interface")
    serve.add_argument(
        "--host", default="127.0.0.1", help="interface to bind (default: %(default)s)"
    )
    serve.add_argument(
        "--port",
        type=int,
        default=None,
        help=f"port (default: {SERVE_PORT}, or {WINDOW_PORT} with --window)",
    )
    serve.add_argument("--open", action="store_true", help="open the interface in a browser")
    serve.add_argument("--debug", action="store_true", help="run Flask's debug server")
    serve.add_argument(
        "--window",
        action="store_true",
        help="run as a standalone app in its own desktop window instead of a browser "
        "(needs poet-primers[desktop])",
    )
    serve.add_argument(
        "--reference-db",
        action="append",
        default=[],
        metavar="NAME=PATH",
        help="FASTA file offered as a reference database in the OligoN-Design tab "
        "(repeatable; also read from databases.ini, see the README)",
    )

    tm = commands.add_parser("analyse", help="print Tm and primer-dimers for one or two primers")
    tm.add_argument("forward")
    tm.add_argument("reverse", nargs="?")

    defaults = AutoDimerSettings()
    ad = commands.add_parser(
        "autodimer", help="screen a set of oligos for primer-dimers and hairpins (AutoDimer)"
    )
    ad.add_argument("file", help="text/FASTA file of oligos ('-' for standard input)")
    ad.add_argument(
        "--score",
        type=int,
        default=defaults.min_score,
        help="minimum primer-dimer score (default: %(default)s)",
    )
    ad.add_argument(
        "--hairpin-score",
        type=int,
        default=defaults.hairpin_min_score,
        help="minimum hairpin score (default: %(default)s)",
    )
    ad.add_argument(
        "--na", type=float, default=defaults.sodium_m, help="Na+ in M (default: %(default)s)"
    )
    ad.add_argument(
        "--ct",
        type=float,
        default=defaults.strand_um,
        help="total strand concentration in uM (default: %(default)s)",
    )
    ad.add_argument(
        "--dg-temp",
        type=float,
        default=defaults.dg_temp_c,
        help="temperature for dG in C (default: %(default)s)",
    )

    _add_oligon_parser(commands)
    _add_rnafold_parser(commands)

    args = parser.parse_args(arguments)
    if args.command == "serve":
        if args.window:
            if args.debug or args.open:
                serve.error("--window cannot be combined with --debug or --open")
            if args.host not in ("127.0.0.1", "localhost"):
                serve.error("--window always serves on 127.0.0.1; drop --host")
            from .desktop import run_window

            return run_window(WINDOW_PORT if args.port is None else args.port, args.reference_db)
        port = SERVE_PORT if args.port is None else args.port
        return _serve(args.host, port, args.open, args.debug, args.reference_db)
    if args.command == "autodimer":
        return _autodimer(args)
    if args.command == "oligon":
        from .oligon_cli import run

        return run(args)
    if args.command == "rnafold":
        return _rnafold(args)
    return _analyse(args.forward, args.reverse)


def _serve(
    host: str, port: int, open_browser: bool, debug: bool, reference_dbs: Sequence[str] = ()
) -> int:
    from .refdb import Registry
    from .web import create_app

    app = create_app({"REFERENCE_DBS": Registry(reference_dbs)})
    url = f"http://{'localhost' if host in ('127.0.0.1', '0.0.0.0') else host}:{port}/"
    print(f"POET {__version__} running at {url} (press Ctrl+C to stop)")
    if open_browser:
        webbrowser.open(url)
    if debug:
        app.run(host=host, port=port, debug=True)
        return 0
    try:
        from waitress import serve
    except ImportError:
        app.run(host=host, port=port, threaded=True)
    else:
        serve(app, host=host, port=port)
    return 0


def _add_oligon_parser(commands: argparse._SubParsersAction[argparse.ArgumentParser]) -> None:
    og = commands.add_parser(
        "oligon",
        help="design group-specific probes/primers from target and excluding FASTA (OligoN-Design)",
        description="OligoN-Design pipeline (findOligo, testOligo, alignOligo/rateAccess, "
        "filterLog, testThorough, selectLog). Writes PREFIX_log.tsv, PREFIX_candidates.fasta "
        "and PREFIX_best.tsv.",
    )
    source = og.add_argument_group("input (either -t/-e or --database/--pattern)")
    source.add_argument("-t", "--target", help="FASTA file of the target group")
    source.add_argument("-e", "--excluding", help="FASTA file of sequences to exclude")
    source.add_argument("--database", help="name of a configured reference database")
    source.add_argument(
        "--pattern", nargs="+", default=[], help="header pattern(s) selecting the target group"
    )
    source.add_argument(
        "--excluding-pattern",
        nargs="+",
        default=[],
        help="header pattern(s) selecting the excluding set (default: all other sequences)",
    )
    source.add_argument(
        "--reference-db", action="append", default=[], metavar="NAME=PATH",
        help="add a reference database for --database",
    )  # fmt: skip
    og.add_argument("-o", "--output", default="oligoN", help="output prefix (default: %(default)s)")
    og.add_argument(
        "-l", "--lengths", default="18-23",
        help="oligo lengths, e.g. 18,19,21-23 (default: %(default)s)",
    )  # fmt: skip
    og.add_argument(
        "-m", "--minimum", default="0.8",
        help="minimum presence in the target: fraction, or a whole number of sequences "
        "(default: %(default)s)",
    )  # fmt: skip
    og.add_argument(
        "-s", "--specificity", default="0.01",
        help="maximum presence in the excluding set: fraction, or a whole number of sequences "
        "(default: %(default)s)",
    )  # fmt: skip
    og.add_argument(
        "-c", "--gc", nargs="+", type=float, default=None, metavar="GC",
        help="minimum (and maximum) GC content, 0-1",
    )  # fmt: skip
    og.add_argument(
        "-n", "--best", type=int, default=4, help="number of best oligos (default: %(default)s)"
    )
    og.add_argument(
        "-g", "--gene", default="18S", choices=("18S", "16S", "18s", "16s"),
        help="accessibility map (default: %(default)s)",
    )  # fmt: skip
    og.add_argument(
        "-f", "--fast", action="store_true",
        help="count substitution mismatches in findOligo instead of testing indels",
    )  # fmt: skip
    og.add_argument("-a", "--no-access", action="store_true", help="skip the accessibility step")
    og.add_argument(
        "--thorough", action="store_true",
        help="run testThorough on the best filtered candidates and rank with its columns",
    )  # fmt: skip
    og.add_argument("--max-thorough", type=int, default=20, help="candidates for --thorough")
    og.add_argument(
        "--filter", nargs="+", default=[], metavar="KEY=VALUE",
        help="filterLog thresholds, e.g. class=IV gc_min=0.4 gc_max=0.6 min_target=0.85",
    )  # fmt: skip
    og.add_argument("--workers", type=int, default=0, help="processes (default: CPUs, max 8)")
    og.add_argument(
        "--no-mafft", action="store_true",
        help="place oligos without MAFFT (approximate accessibility)",
    )  # fmt: skip
    og.add_argument(
        "--self-test", action="store_true",
        help="run a small built-in example through MAFFT and exit (checks the installation)",
    )  # fmt: skip


def _add_rnafold_parser(commands: argparse._SubParsersAction[argparse.ArgumentParser]) -> None:
    from .rnafold import EnergyParams, FoldSettings

    d = FoldSettings()
    rf = commands.add_parser(
        "rnafold",
        help="secondary structure of one RNA/DNA sequence (ViennaRNA RNAfold)",
        description="Fold one sequence with ViennaRNA, printing RNAfold's output. "
        "Options follow RNAfold's.",
    )
    rf.add_argument("sequence", help="a sequence, a FASTA/text file, or '-' for standard input")
    rf.add_argument(
        "-p", "--partfunc", action="store_true", help="partition function, centroid and MEA"
    )
    rf.add_argument(
        "-P",
        "--params",
        choices=[p.value for p in EnergyParams],
        default=d.params.value,
        help="energy parameters (default: %(default)s)",
    )
    rf.add_argument(
        "-T", "--temp", type=float, default=d.temperature, help="temperature in C (default: 37)"
    )
    rf.add_argument(
        "--salt", type=float, default=d.salt_mm, help="Na+ in mM (default: %(default)s)"
    )
    rf.add_argument("-d", "--dangles", type=int, choices=(0, 2), default=d.dangles)
    rf.add_argument("--noLP", action="store_true", help="no lonely pairs")
    rf.add_argument("--noGU", action="store_true", help="no G-U pairs")
    rf.add_argument("--noClosingGU", action="store_true", help="no G-U pairs at helix ends")
    rf.add_argument("-c", "--circ", action="store_true", help="circular molecule")
    rf.add_argument("--MEA", type=float, default=d.mea_gamma, metavar="GAMMA", help="MEA gamma")
    rf.add_argument("-C", "--constraint", default="", help="hard constraint in dot-bracket")
    rf.add_argument("--enforceConstraint", action="store_true", help="enforce ( ) pairs")


def _rnafold(args: argparse.Namespace) -> int:
    from pathlib import Path

    from .rnafold import EnergyParams, FoldSettings, fold

    if args.sequence == "-":
        text = sys.stdin.read()
    elif Path(args.sequence).is_file():
        text = Path(args.sequence).read_text(encoding="utf-8", errors="replace")
    else:
        text = args.sequence
    settings = FoldSettings(
        params=EnergyParams(args.params),
        temperature=args.temp,
        salt_mm=args.salt,
        dangles=args.dangles,
        no_lonely_pairs=args.noLP,
        no_gu=args.noGU,
        no_closing_gu=args.noClosingGU,
        circular=args.circ,
        partition=args.partfunc,
        mea_gamma=args.MEA,
        constraint=args.constraint,
        enforce_constraint=args.enforceConstraint,
    )
    try:
        result = fold(text, settings)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    print(result.text, end="")
    return 0


def _analyse(forward: str, reverse: str | None) -> int:
    analysis = analyse_pair(forward, reverse)
    for error in analysis.errors:
        print(f"Error: {error}", file=sys.stderr)
    for name, primer in (("Forward", analysis.forward), ("Reverse", analysis.reverse)):
        if primer:
            print(
                f"{name}: {primer.seq}\n  Tm {primer.tm:.2f} °C, {primer.length} bases, "
                f"{primer.gc:.0f}% GC, dH {primer.dh:.2f} kcal/mol, dS {primer.ds:.2f} eu, "
                f"dG {primer.dg:.2f} kcal/mol"
            )
    print()
    print(analysis.dimer_text())
    return 1 if analysis.errors else 0


def _autodimer(args: argparse.Namespace) -> int:
    try:
        if args.file == "-":
            text = sys.stdin.read()
        else:
            with open(args.file, encoding="utf-8", errors="replace") as handle:
                text = handle.read()
        settings = AutoDimerSettings(args.na, args.ct, args.dg_temp, args.score, args.hairpin_score)
        oligos = parse_oligos(text)
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    if not oligos:
        print("Error: no sequences to screen", file=sys.stderr)
        return 1
    print(full_report(screen_dimers(oligos, settings), screen_hairpins(oligos, settings)), end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
