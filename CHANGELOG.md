# Changelog

All notable changes to POET are listed here. Versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [2.6.0] - 2026-12-22

### Added

- **Duplex Tm**: bulges in either strand of a DNA/DNA duplex: Tanaka et al.
  (2004) single-base bulges and SantaLucia & Hicks (2004) longer ones, with a
  warning. The binding site takes extra target bases (lower case in the API)
  and unpaired oligo bases inside the duplex.
- **Duplex Tm**: an editable binding strand (5'→3') in the form. It starts as
  the oligo's reverse complement and follows the oligo; when edited, or
  pasted as a longer target, the oligo is aligned to it (the most stable
  duplex with mismatches, loops, bulges and dangling ends) before the Tm is
  calculated. The API takes it as `binding_strand`.
- **Oligo search** tab: search a reference database (optionally only headers
  containing a text) for an oligo on both strands or only one, exact or
  within up to 4 edits. Matching sequences are listed best first; the chosen
  one is shown as a wrapped double-strand map with a ruler, site arrows
  carrying the oligo's bases, mismatches boxed and insertions marked, plus
  an alignment card for each site. *Duplex Tm →* on a site (or a click on
  its arrow) opens the oligo and that binding site in the Duplex Tm tab,
  insertions and deletions as bulges.
- OligoN-Design details list the matched sequences (*Matches*) by species
  and sequence ID (strain): target sequences bound and not bound, and
  excluded sequences matched exactly, with 1 edit, 2 edits and so on.
- **Duplex Tm**: adjacent DNA/DNA mismatches between two Watson-Crick pairs
  are no longer rejected but treated as an internal loop (SantaLucia & Hicks
  2004 loop initiation plus the closing pairs' single-mismatch terms, as in
  MELTING 5), with a warning that the model is untested against measured
  melting temperatures. G·T/G·T tandems keep their measured parameters; runs
  of three or more G·T pairs are now loops too.
- RNA/DNA parameters of Xiang et al. (2022, bioRxiv preprint, not
  peer-reviewed) in the Duplex Tm tab and OligoN-Design: Watson-Crick pairs
  and all twelve single internal mismatches in RNA/DNA hybrids, 1 M NaCl.
  Results computed with them carry a warning that the source is not
  peer-reviewed.

### Changed

- OligoN-Design tab: specificity settings regrouped into *Near matches* and
  *Substitution hits* (each up to 4), a separate *Accessibility* card whose
  filters are disabled without a map, and a leaner *Filter* card. The
  thorough test is on by default and tests and ranks 200 candidates; *In
  excluded, at most* defaults to 0 %. *Best* is replaced by the ranked
  candidates (*Ranked (TSV)*).

## [2.5.0] - 2026-12-16

### Added

- **RNAfold** tab: secondary structure of one RNA or DNA sequence with
  ViennaRNA, as `RNAfold -p --MEA`: MFE structure and, from the partition
  function, ensemble free energy, MFE frequency, ensemble diversity, centroid
  and MEA structures. Structure drawings coloured by pair probability or
  positional entropy (downloadable as SVG), a dot plot with base-pair
  probabilities, and RNAfold's text output. Options follow RNAfold's: RNA
  (Turner 2004/1999, Andronescu 2007, Langdon 2018) and DNA (Mathews
  2004/1999) parameters, temperature, salt, dangles, `--noLP`, `--noGU`,
  `--noClosingGU`, circular, MEA γ and hard constraints.
- `poet-primers rnafold`: the same on the command line, with RNAfold's
  options and output.

### Changed

- ViennaRNA (PyPI `ViennaRNA`) is a new dependency and is included in the
  downloadable apps, with its licence as `LICENSE-ViennaRNA`.

## [2.4.1] - 2026-12-14

### Fixed

- OligoN-Design: the desktop app no longer crashes when a large database is
  selected and a broad group (e.g. *Escherichia*) is typed. Taxon suggestions
  are now an in-page list, filtered on the entry under the cursor (so several
  comma-separated patterns work), at most 200 rows and scrollable.

### Changed

- OligoN-Design: `Tm_NN` is the Tm of the probe (the oligo's reverse
  complement) on the database strand, calculated as in the *Duplex Tm* tab: a
  DNA probe on rRNA with Banerjee et al. 2020's RNA/DNA parameters by default.
  An *Expert options* card has a collapsed *Melting temperature* section to
  switch probe or target to DNA or RNA, choose other parameter tables, and set
  concentrations and DMSO.
- OligoN-Design: the thorough test screens self-dimers and hairpins with
  AutoDimer (score = matches − mismatches, minimums 7 and 4 as in the
  AutoDimer tab). testThorough's checks flagged nearly every oligo.
  `self-dimer_count` and `hairpin_count` keep their names; the details show
  each hit's alignment, score and ΔG.
- OligoN-Design: oligo lengths default to `18-23` (was `18,20`). Saved forms
  that still hold the old default are updated; other values are kept.

## [2.4.0] - 2026-12-10

### Added

- OligoN-Design: *Add database…* below a separator in the *Database* list adds
  a FASTA file to `databases.ini`; *Preferences* lists the reference databases
  and adds or removes them (the file is kept, and comments and other lines in
  `databases.ini` are preserved). Only clients on the computer running POET
  may change the list.

### Changed

- OligoN-Design: the *Length (nt)* field takes lengths and ranges like page
  ranges (`18,19,21-23`; default `18,20`). Space-separated values saved by
  older versions are converted.
- OligoN-Design: the *Near matches*, *Substitutions* and *Wildcards* lists say
  "up to" and name the highest level (e.g. "2 edits" rather than "1 and 2
  edits"); each level from 1 up still gets its own column.
- OligoN-Design: the results summary no longer has an *Accessibility* tile.
- The desktop app's *Open…* button, which added a database for the current
  session only, is replaced by *Add database…* (with a *Browse…* file picker),
  which keeps it.

## [2.3.2] - 2026-12-10

### Fixed

- The Linux AppImage opens its window again. It has been built in the Miniforge
  environment since 2.3.0, and PyInstaller bundled the system's OpenSSL in
  place of conda's, which Python's `ssl` module needs; pywebview failed to
  load and POET reported "the desktop window needs pywebview". The AppImage
  now also uses the host's CA certificates for HTTPS (Ensembl), and the build
  fails if a bundled Python extension or library cannot load its libraries.
- The AppImage no longer bundles conda's SQLite and ICU, which need a newer
  C++ runtime than e.g. Ubuntu 22.04 has; the system's NSS (used by the
  window's web engine) loaded that SQLite. Python's `sqlite3` module, unused
  by POET, is left out of the AppImage.
- When pywebview is installed but fails to load, the error now names the
  real cause instead of asking to install it.

## [2.3.1] - 2026-12-10

### Fixed

- The Linux AppImage builds again: the 2.3.0 build failed, so 2.3.0 was
  not released. 2.3.1 is the first release with the OligoN-Design tab and
  the changes listed under 2.3.0.
- The MAFFT version shown by `oligon --self-test` on Windows.

## [2.3.0] - 2026-12-10

### Added

- OligoN-Design tab (`/api/oligon`): group-specific FISH probes and PCR
  primers from a target and an excluding set of unaligned sequences, ported
  from OligoN-Design 1.1.0 (Sandin et al. 2026). It covers the whole
  `oligoNdesign` pipeline and the thorough tests:
  - candidate k-mers present in most target and few excluding sequences;
  - near-matches with up to 1-2 substitutions, insertions or deletions;
  - accessibility on the *E. coli* 16S / *S. cerevisiae* 18S maps;
  - filters, self-dimers, hairpins and wildcard hits;
  - ranking.
  POET also reports the nearest-neighbour Tm and the self-dimer ΔG of each
  oligo. Parity tests compare it with the original scripts.
- Reference databases: FASTA files listed in `databases.ini` (or given with
  `serve --reference-db`, or picked with *Open database…* in the desktop
  app) are read from disk, and target groups are chosen by header text with
  taxon suggestions.
- `poet-primers oligon` runs the pipeline on the command line;
  `--self-test` checks the MAFFT installation.
- `environment.yml` for a Miniforge environment with MAFFT and the original
  OligoN-Design. `packaging/build.py` works from it.
- The downloadable apps include MAFFT (BSD licence), which OligoN-Design uses
  to place oligos on the accessibility maps.

### Changed

- POET is now licensed under the GNU GPL version 3 or later (OligoN-Design
  is GPL-3.0; PerlPrimer and DegePrime allow version 3).
- The request size limit is 64 MB (was 8 MB), for FASTA sets opened in the
  browser.
- The Linux build uses the Miniforge environment.
- Fractions are entered and shown as percentages (GC content, presence in
  the target and excluded sets, DegePrime occupancy and coverage), with a
  % / sequences switch where both make sense. Number fields have minimum and
  maximum values, and help texts are shorter.

## [2.2.0] - 2026-12-07

### Changed

- Duplex Tm now uses Biopython (`Bio.SeqUtils.MeltingTemp`) for the
  nearest-neighbour Tm, salt and DMSO corrections; Biopython is a new
  dependency. DNA/DNA results are unchanged (same SantaLucia 1998 table).
  RNA/RNA defaults to Chen et al. (2012) instead of Zuber et al. (2022);
  Xia et al. (1998) and Freier et al. (1986) are also available, as are
  SantaLucia & Hicks (2004), Sugimoto (1996) and Breslauer (1986) for
  DNA/DNA. Banerjee et al. (2020) and the RNA I·C pairs are kept.
- Duplex Tm: the oligo and target chemistry are chosen with DNA/RNA toggles,
  and DNA (blue, solid backbone) and RNA (amber, beaded backbone) strands
  are drawn distinctly throughout.

### Added

- Duplex Tm: editable binding site. Click a target base to introduce a
  mismatch or G·U wobble, leave the oligo's ends unpaired or add a dangling
  base; the Tm is compared with the perfect match and both melting curves
  are drawn. API: `target`, `dna_params` and `rna_params` request fields;
  `pairs`, `mismatches`, `complement`, `perfect`, `perfect_curve` and
  `params` in the response (replacing `rna_dna_params`).
- Duplex Tm: a binding site the parameters don't cover no longer clears the
  results. The site stays editable with a warning, the bases involved are
  outlined, the last valid results are shown greyed out, and the change can
  be undone or the outlined bases set back to the perfect match. The API
  error lists the offending target positions as `columns`.

## [2.1.1] - 2026-12-02

### Fixed

- Desktop window: text in the results can be selected and copied with
  Ctrl+C again (pywebview disabled text selection by default).
- Click a sequence in a results table to copy it: primers in the design
  tables, primer and reverse complement in DegePrime, and the oligos of a
  degenerate pool. A short message confirms the copy.
- Selecting text inside a table row no longer selects the row and loses the
  selection.
- Numeric column headers are right-aligned like their values in every
  results table.
- Dark mode: primer and CpG highlights in the sequence map are readable.
- Only sortable table headers look clickable; AutoDimer's primer-dimer and
  hairpin tables have consistent column widths.

## [2.1.0] - 2026-12-01

### Added

- Duplex Tm tab (`/api/duplex`): the Tm of an oligo on its complementary
  DNA or RNA target, with a two-state melting curve, DMSO correction and
  handling for self-complementary oligos. Parameters:
  - DNA/DNA: SantaLucia (1998), with internal, non-adjacent inosines from
    Watkins & SantaLucia (2005).
  - RNA/RNA: Zuber et al. (2022), with I·C pairs from Wright et al. (2018).
  - RNA/DNA: Banerjee et al. (2020, corrected 2021) or Sugimoto et al. (1995).
- Preferences: choose the salt correction. von Ahsen et al. (2001) stays the
  default, so PerlPrimer parity is unchanged. Owczarzy et al. (2004/2008,
  monovalent and Mg²⁺) applies to every Tm in POET. Primer-dimer ΔG keeps
  the von Ahsen Na⁺ equivalent.
- DegePrime: the results table has a sortable "Rev. comp. (5'→3')" column
  next to the primer, and the web TSV export adds a `PrimerRevComp` column
  after `PrimerSeq`. The Python `to_tsv` keeps DegePrime.pl's exact format.

### Fixed

- Desktop window: Copy buttons no longer crash the app (Linux AppImage,
  Qt/PyQt6). Clipboard permission requests are now granted, everything else
  is denied.

## [2.0.3] - 2026-11-29

### Fixed

- DegePrime works on Windows: large searches no longer fail with
  "cannot find context for 'forkserver'" (falls back to `spawn`).
- Tests run on Linux, Windows and macOS in CI.

## [2.0.2] - 2026-11-24

### Fixed

- AppImage uses the host's `libgbm` (fixes a white window).
- A second window falls back to a free port when 8765 is busy.

## [2.0.1] - 2026-11-24

### Fixed

- AppImage uses the host's `libstdc++` (fixes a GLX crash with Mesa 25).

## [2.0.0] - 2026-11-24

First release with standalone binaries (Linux AppImage, Windows exe,
macOS dmg) and the standalone desktop window.

[Unreleased]: https://github.com/chris-mbiomics/poet-primers/compare/v2.6.0...HEAD
[2.6.0]: https://github.com/chris-mbiomics/poet-primers/compare/v2.5.0...v2.6.0
[2.5.0]: https://github.com/chris-mbiomics/poet-primers/compare/v2.4.1...v2.5.0
[2.4.1]: https://github.com/chris-mbiomics/poet-primers/compare/v2.4.0...v2.4.1
[2.4.0]: https://github.com/chris-mbiomics/poet-primers/compare/v2.3.2...v2.4.0
[2.3.2]: https://github.com/chris-mbiomics/poet-primers/compare/v2.3.1...v2.3.2
[2.3.1]: https://github.com/chris-mbiomics/poet-primers/compare/v2.2.0...v2.3.1
[2.3.0]: https://github.com/chris-mbiomics/poet-primers/compare/v2.2.0...v2.3.0
[2.2.0]: https://github.com/chris-mbiomics/poet-primers/compare/v2.1.1...v2.2.0
[2.1.1]: https://github.com/chris-mbiomics/poet-primers/compare/v2.1.0...v2.1.1
[2.1.0]: https://github.com/chris-mbiomics/poet-primers/compare/v2.0.3...v2.1.0
[2.0.3]: https://github.com/chris-mbiomics/poet-primers/compare/v2.0.2...v2.0.3
[2.0.2]: https://github.com/chris-mbiomics/poet-primers/compare/v2.0.1...v2.0.2
[2.0.1]: https://github.com/chris-mbiomics/poet-primers/compare/v2.0.0...v2.0.1
[2.0.0]: https://github.com/chris-mbiomics/poet-primers/releases/tag/v2.0.0
