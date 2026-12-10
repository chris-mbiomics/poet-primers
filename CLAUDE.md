# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

POET (Primer & Oligo Evaluation Toolkit) started as a Python port of PerlPrimer 1.1.21 (Owen Marshall, GPL-2.0-or-later) — primer design for standard PCR, bisulphite PCR, real-time PCR and sequencing — with a Flask web UI replacing the original Perl/Tk GUI; it has since gained AutoDimer, DegePrime, OligoN-Design and degenerate-primer tools and a desktop app. Since 2.3.1 (OligoN-Design is GPL-3.0) the project is GPL-3.0-or-later. Naming: the distribution, CLI command and binaries are `poet-primers`, the import package is `poet_primers` (`src/poet_primers/`), the UI says "POET". The original Perl distribution sits in `perlprimer-1.1.21/` (git-ignored, reference only; `perlprimer.pl` is Latin-1 with CRLF line endings, so use `grep -a`).

## Commands

All tooling runs from the project virtualenv (`.venv`, Python 3.12; package installed editable with `pip install -e '.[dev]'`), or from a Miniforge install in `miniforge3/` at the checkout root (base environment from `environment.yml`: Python 3.14, MAFFT, the original OligoN-Design scripts; kept out of git via `.git/info/exclude`, never `conda init`). In a worktree under `.claude/worktrees/`, that is `../../../miniforge3`.

```bash
.venv/bin/poet-primers serve --port 8000       # web UI (binds 127.0.0.1 unless --host given; --debug for Flask reloader)
.venv/bin/poet-primers serve --window          # standalone desktop window (needs '.[desktop]' + a pywebview GUI backend); bare `poet-primers` does the same
.venv/bin/python packaging/build.py            # standalone binary for this OS into dist/ (needs '.[server,desktop,bundle]')
.venv/bin/poet-primers analyse FWD [REV]       # Tm + dimer report on the command line
.venv/bin/ruff check . && .venv/bin/ruff format --check .
.venv/bin/mypy                                 # strict mode, checks src/poet_primers
.venv/bin/pytest                               # parity tests auto-skip without PERLPRIMER_PL
.venv/bin/pytest tests/test_design.py::TestPCR::test_explicit_target # single test
PERLPRIMER_PL=perlprimer-1.1.21/perlprimer.pl .venv/bin/pytest tests/test_parity.py
miniforge3/bin/mamba env update -p miniforge3 -f environment.yml   # Miniforge env (MAFFT, OligoN-Design)
OLIGON_DESIGN_DIR=miniforge3/bin miniforge3/bin/pytest tests/test_oligon.py   # parity with OligoN-Design
.venv/bin/poet-primers oligon --database NAME --pattern Genus -g 16S   # OligoN-Design on the CLI
```

## Architecture

Library modules under `src/poet_primers/` are pure functions over frozen dataclasses; the web layer only adapts JSON to them.

- `thermo.py` → `dimer.py` → `design.py` is the core dependency chain. `Conditions` (frozen, hashable) is threaded through everything and is part of the `lru_cache` keys for Tm and dimer calculations, which is what keeps pair scoring fast.
- `design.py`: each mode scans candidate windows (`_scan_bounds` → `_windows` → `_pcr_candidates` / `_bisulphite_candidates`), then `_pair_primers` filters and scores pairs and sorts them by full dimer ΔG then extensible ΔG (both descending, stable). `_resolve_target` fills unset target fields from `default_target` (first/last quarter of the sequence, capped at `DEFAULT_REGION` = 300 bp); `_search` implements the "outwards/inwards" 10 bp auto-stepping. `TargetRange` semantics: forward primers start in `[outer_start, inner_start)`, reverse primers end in `(inner_end, outer_end]`; reverse primers carry both `reverse_pos` (on the reverse strand) and `reverse_end` (top-strand coordinate).
- Bisulphite reverse candidates are scanned on the *reversed (not complemented)* top strand, then converted and complemented — keep this in mind when touching CpG/degenerate logic (`_count_cpg`, `_degenerate_bisulphite`).
- `autodimer.py` is a port of NIST AutoDimer (multiplex primer-dimer/hairpin screening). It is independent of `thermo.py`/`Conditions`, because it has its own SantaLucia table and Na⁺-only salt correction. It is calibrated against the NIST web service: `tests/test_autodimer_nist.py` replays `tests/data/autodimer_nist.json` (regenerate with `tools/fetch_autodimer_nist.py`) and requires exact equality, so it calls `screen_dimers(..., self_dimers=False)` (NIST skips self-dimers). Kept NIST quirks and deliberate deviations are listed in README.md ("AutoDimer details").
- `oligon.py` (+ `oligon_access.py`, `oligon_thorough.py`, `oligon_cli.py`) ports OligoN-Design 1.1.0 (Python/Bash scripts, https://github.com/MiguelMSandin/oligoN-design): `find_oligos` (findOligo, k-mer occurrence counts), `count_approximate` (testOligo's `agrep -c -k`, reimplemented with a pigeonhole filter + Myers bit-vector), `rate_access` (alignOligo + rateAccess; runs MAFFT via `find_mafft()` — bundled copy, `POET_MAFFT`, repo `miniforge3`, `PATH` — else an approximate pure-Python placement), `filter_candidates` (filterLog), `oligon_thorough.thorough` (testThorough), `rank_candidates` (selectLog), `oligon_design` (oligoNdesign). Column names follow OligoN's logs. Parity tests in `tests/test_oligon.py` run the original scripts when `OLIGON_DESIGN_DIR` is set (a `Bio.Seq` shim is supplied if Biopython is missing) and patch the upstream bugs POET fixes; deviations are listed in README.md ("OligoN-Design details"). Accessibility maps live in `data/access_{16S,18S}.tsv` (regenerate with `tools/extract_oligon_access.py`).
- `refdb.py`: reference FASTA databases by name (`databases.ini` in the user config dir, `POET_REFERENCE_DBS`, `serve --reference-db`). `Registry.add`/`remove` edit `databases.ini` line by line (comments kept, atomic replace); the API's POST/DELETE `/oligon/databases` take a path only from loopback clients (403 otherwise), every other endpoint accepts names only. The desktop `js_api.choose_fasta` just returns a picked path for the Add database dialog. `create_app` puts a `Registry` in `app.config["REFERENCE_DBS"]`. The OligoN routes live in `web/oligon_api.py` on the shared `api` blueprint.
- `duplex.py` (Duplex Tm tab) delegates the nearest-neighbour Tm to Biopython's `Bio.SeqUtils.MeltingTemp.Tm_NN`; since that returns only Tm, ΔH/ΔS are recovered from two salt-free evaluations at different strand concentrations and the salt correction is applied afterwards. Pass Biopython a non-empty dummy table (`_NO_TABLE`) where no table applies: it silently substitutes its DNA tables for empty ones. Binding sites are `len(oligo) + 2` strings, 3'→5', with `-` for no base (the outer two are dangling positions). It is independent of PerlPrimer parity; `thermo.py` stays the hand-written port.
- `report.py` builds primer analysis, dimer text and the aligned sequence-map lines (`map_lines`) used both by the text report and by the browser's map renderer.
- `web/api.py`: every endpoint parses its body with `web/schema.build(RequestDataclass, json)`, which validates types strictly against the dataclass type hints and rejects unknown fields; responses use `schema.dump`. Error types map to status codes via blueprint error handlers (`SchemaError`/`DesignError`/`AlignmentError` → 400, `EnsemblError` → 502).
- `desktop.py` (`serve --window`) runs the same Flask app on 127.0.0.1 in a werkzeug thread and shows it in a pywebview window; localStorage is persisted to a per-user data dir, so the window uses a fixed port (8765) to keep its origin stable. Its `js_api` exposes `save_file`, which `app.js`'s `download()` uses when `window.pywebview` exists.
- `packaging/`: PyInstaller spec (one spec, per-OS branches; console build so the CLI works), `build.py` (Linux: onedir → AppDir → pinned appimagetool; Windows: onefile exe; macOS: .app → dmg; first runs `mafft.py`, which stages MAFFT into `build/mafft` — Linux from the conda env/system, macOS/Windows from the official 7.526 packages with pinned SHA-256 — bundled as `tools/mafft`; in conda builds the spec also drops conda's graphics/font/X libraries in favour of the host's, but swaps the system libssl/libcrypto that the Qt hook collects for conda's, which `_ssl`/`_hashlib` need, and drops conda's libsqlite3/ICU (need a newer libstdc++ than old hosts; the `sqlite3` module is excluded); `launcher.py` points `SSL_CERT_FILE` at the host's CA bundle, and `build.py` fails if a lib-dynload extension or top-level library has unresolved libraries), `linux/AppRun` (sets `QTWEBENGINE_CHROMIUM_FLAGS=--no-sandbox` because AppArmor blocks Chromium's userns sandbox in AppImages). The spec drops the bundled `libstdc++` and `libgbm` (`_HOST_LIBS`): copies from the build machine break the host's Mesa driver (GLX crash / GBM init failure → white window). `cli.main` with no arguments (double-click) runs `serve --window` and, on Windows, `_winconsole.hide_if_owned` hides the console it was given. CI: `.github/workflows/build.yml`.
- Front end (`web/templates/index.html`, `web/static/app.js`) is plain Jinja + vanilla JS, no build step. Form inputs declare `data-path="settings.min_tm"` etc.; `readForm` turns them into the nested JSON the API dataclasses expect. Global preferences (conditions, GC/repeat filters, CpG settings) live in localStorage and are merged into each request client-side.

## Faithfulness to PerlPrimer

Algorithms are deliberately literal ports, including Perl quirks (zero treated as "unset" in `_scan_bounds`, amplicon size off by one, ORF scan stopping before the last codon, dimer tie-breaking by last offset). Don't "fix" these without intent — `tests/test_parity.py` runs the original Perl subroutines (extracted headlessly by `tools/perl_harness.py`) on random inputs and requires exact equality. Intentional deviations are listed in README.md ("Differences from PerlPrimer"); if you add one, document it there and, if it breaks parity, monkeypatch the legacy behaviour in the parity test as `test_design_bisulphite` does.

## Data

`src/poet_primers/data/gcg.603` is the REBASE enzyme database (GCG format, read as Latin-1), shipped as package data.
