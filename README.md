# POET — Primer & Oligo Evaluation Toolkit

Design PCR primers on your desktop or in your browser: standard PCR, bisulphite PCR, real-time
PCR (qPCR) and sequencing, universal degenerate primers from an alignment,
group-specific FISH probes and primers from 16S/18S databases,
plus primer-dimer and hairpin screening of whole multiplex sets.

Paste a sequence (or fetch one from Ensembl), say where the amplicon should
be, and POET lists primer pairs that meet your Tm, length and GC
constraints, ranked by how little they dimerise. Click a pair to see its
thermodynamics, dimer alignments and where it sits on the sequence.

![Standard PCR: a designed primer pair with its thermodynamics and dimer analysis](docs/images/standard-pcr.webp)

POET started as a Python port of [PerlPrimer](http://perlprimer.sourceforge.net/)
1.1.21 by Owen Marshall. If you have used PerlPrimer, the design modes,
settings and results are the same: Tm, ΔH/ΔS, primer-dimers, ORF and CpG
prediction and all four design modes are tested against the original code
and give identical output. What changed is listed under
[Differences from PerlPrimer](#differences-from-perlprimer).

## Contents

- [Getting started](#getting-started)
- [Designing primers](#designing-primers)
- [Checking primers you already have](#checking-primers-you-already-have)
- [Duplex Tm: DNA, RNA, hybrids, mismatches and inosine](#duplex-tm-dna-rna-hybrids-mismatches-and-inosine)
- [Secondary structure (RNAfold)](#secondary-structure-rnafold)
- [Universal primers from an alignment (DegePrime)](#universal-primers-from-an-alignment-degeprime)
- [Probes and primers for one group (OligoN-Design)](#probes-and-primers-for-one-group-oligon-design)
- [Finding an oligo in a database (Oligo search)](#finding-an-oligo-in-a-database-oligo-search)
- [Degenerate (wobble) primers](#degenerate-wobble-primers)
- [Screening a multiplex set (AutoDimer)](#screening-a-multiplex-set-autodimer)
- [Preferences](#preferences)
- [Command line](#command-line)
- [Differences from PerlPrimer](#differences-from-perlprimer)
- [DegePrime details](#degeprime-details)
- [OligoN-Design details](#oligon-design-details)
- [For developers](#for-developers)
- [Licence and credits](#licence-and-credits)

## Getting started

### Download the app

The easiest way to run POET is to download the single file for your
system from the [Releases](https://github.com/chris-mbiomics/poet-primers/releases)
page. You don't need to install Python or anything else.

- **Linux:** `poet-primers-<version>-x86_64.AppImage`. Make it executable
  (`chmod +x poet-primers-*.AppImage`, or tick "Allow executing as program" in
  its file properties), then double-click it. It runs on Ubuntu 22.04,
  Debian 12, Fedora 36 and other distributions of that age or newer.
- **Windows:** `poet-primers-<version>-windows-x64.exe`. Double-click it. On the
  first run, SmartScreen may warn about an unrecognised app: choose
  *More info → Run anyway*.
- **macOS (Apple silicon):** `poet-primers-<version>-macos-arm64.dmg`. Open it
  and drag POET to Applications. The app isn't signed, so the first time,
  right-click it and choose *Open*.

Double-clicking opens POET in its own window. The same file also works as
the [command line](#command-line) tool when you give it a command, for example
`./poet-primers-2.6.0-x86_64.AppImage analyse GAGAATGTGGGCTCTCAAGC` or
`poet-primers-2.6.0-windows-x64.exe serve --open` to use your browser instead.

### Install with Python

You need Python 3.10 or later. Install POET into a virtual environment
and start the web interface:

```bash
git clone git@github.com:chris-mbiomics/poet-primers.git
cd poet-primers
python3 -m venv .venv
.venv/bin/pip install -e '.[server]'
.venv/bin/poet-primers serve --open
```

`--open` launches your browser at http://localhost:8000. Stop the server with
Ctrl+C. Use `--port` to pick another port.

### As a desktop app

POET can also run as a standalone application in its own window, with no
browser involved. Install the `desktop` extra and start it with `--window`
(or with no command at all, which does the same):

```bash
.venv/bin/pip install -e '.[server,desktop]'
.venv/bin/poet-primers serve --window
```

The window uses your system's web engine (via
[pywebview](https://pywebview.flowrl.com/)). Windows and macOS need nothing
else. On Linux, also install a GUI backend, either Qt
(`.venv/bin/pip install 'pywebview[qt]'`) or GTK (`pip install 'pywebview[gtk]'`,
which needs the WebKitGTK system libraries). Closing the window stops
POET. Exports open a normal save dialog, NCBI BLAST links open in your
browser, and preferences are kept between sessions (they are separate from
the ones in your browser).

POET runs entirely on your own machine. It only goes online when you ask
it to: fetching a sequence from Ensembl, or opening NCBI BLAST for a primer
pair. By default it is reachable only from your own computer. To share it on
a lab network, start it with `--host 0.0.0.0`, but only on a network you
trust: there is no login.

## Designing primers

The first four tabs each design primers for one kind of experiment. They all
work the same way:

1. **Load a sequence** into the box on the left: paste it (plain or FASTA),
   use *Open file…*, or click *Ensembl…* to fetch cDNA, CDS or genomic
   sequence by gene symbol or Ensembl ID.
2. **Set the target range**, i.e. where the primers may sit. Forward primers
   start between *Outer 5′* and *Inner 5′*; reverse primers end between
   *Inner 3′* and *Outer 3′*. Leave the fields blank to use the first and last
   quarter of the sequence (at most 300 bp each), or click *Find ORF* /
   *Find CpG islands* to target the longest ORF or CpG island.
3. **Set the primer constraints** (Tm range, maximum Tm difference, length)
   and click **Find primers**.
4. **Pick a pair** from the results table. Pairs are sorted by primer-dimer
   ΔG, least stable dimers first. The detail panel shows each primer's Tm,
   length, GC, ΔH/ΔS/ΔG, the predicted 3′-extensible and other stable dimers,
   and a sequence map with the primers, target range and ORF translation.

If no pair fits, POET can keep trying on its own: under
*If no pairs are found*, choose to widen the outer range or narrow the inner
range 10 bp at a time, or to stop.

From a result you can *Copy primers*, *Download report* (plain text),
*Export table (TSV)* for a spreadsheet, or *BLAST at NCBI* to check
specificity. Wide target ranges give many candidate pairs and take
correspondingly longer.

### Standard PCR

Primer pairs flanking your region of interest. Under *Cloning sites* you can
add a restriction site and a 5′ anchor to each primer. POET only offers
six-cutters that do not cut inside the amplicon (from REBASE), and can keep
the site in frame with a fusion in your vector.

### Bisulphite PCR

Primers for bisulphite-converted DNA. Primers are designed against the
converted strand, so they amplify only converted template. Paste the
unconverted genomic sequence; *Find CpG islands* highlights predicted islands
and sets the target range from them. Tick *Exclude CpGs* to reject primers
containing CpG sites; otherwise up to two are allowed and made degenerate
(Y in forward, R in reverse primers) so methylated and unmethylated
templates amplify alike.

### Real-time PCR

Primers for qPCR on cDNA that avoid amplifying genomic DNA, by making the
amplicon span an exon–exon junction or by placing a primer across one.
POET needs to know where the exon junctions are in your mRNA. Either:

- **Ensembl…** fetches the transcript and fills in the junctions for you;
- type the mRNA positions where each exon after the first begins
  (e.g. `182, 330, 517`); or
- paste the matching genomic sequence under *Map from a genomic sequence*
  and click *Map exon boundaries*.

Set the amplicon size range and whether the amplicon or a primer must span
a junction, then click *Find primers*.

### Sequencing

A tiled set of forward sequencing primers along the sequence, one every
500–700 bp by default (*Spacing min/max*). Set *Start* and *End* to cover
only part of the sequence, or click *Find ORF* to cover the longest ORF.
*Exclude self-dimers* drops primers that pair stably with themselves.

## Checking primers you already have

The **Primer analysis** tab takes one or two primers and reports Tm,
length, GC, ΔH/ΔS/ΔG and every predicted primer-dimer, using the reaction
conditions from *Preferences*. Use it to check primers from a paper or an
older design before ordering.

## Duplex Tm: DNA, RNA, hybrids, mismatches and inosine

The **Duplex Tm** tab gives the Tm, ΔG₃₇, ΔH and ΔS of one oligo bound to a
target strand, with a two-state melting curve. The nearest-neighbour
calculation is [Biopython](https://biopython.org)'s
`Bio.SeqUtils.MeltingTemp` (`Tm_NN`, `salt_correction`, `chem_correction`).

Pick each strand's chemistry with the **DNA**/**RNA** toggles; DNA is drawn
in blue with a solid backbone, RNA in amber with a beaded one, in the form
and in the results. T and U are read according to the oligo's chemistry.

The **binding strand** (5'→3', folded away under the oligo) starts as the
oligo's reverse complement and follows the oligo as you type it; its line
says whether it is the reverse complement, edited, or aligned. Edit it, or
paste a longer target, and the
oligo is aligned to it before the Tm is calculated: the alignment is the most
stable duplex under the same model (stacks, mismatches, internal loops and,
in DNA/DNA, bulges in either strand), found by dynamic programming at 1 M
Na⁺ with loops and bulges of up to 6 bases and no single pair standing
alone between two of them, then extended over further Watson-Crick pairs and
given whichever terminal mismatch or dangling base at each end is most
stable at the tab's conditions. *Reset* sets it back.

The **binding site** shows that alignment, or the perfect complement. Click a
target base to change it: introduce a mismatch (or a G·U wobble in RNA/RNA),
leave an oligo base unpaired (inside the duplex that is a bulge; at an end
the duplex gets shorter), or add a dangling target base past either end.
Extra target bases (a bulge in the target) come from the binding strand;
click one to change or remove it. Changes in the binding site are written
back to the binding strand. With a modified site the Tm tile shows the change
against the perfect match, and the melting curve overlays both. In the API,
send either `binding_strand` (5'→3', aligned as above) or the site as
`target`, read 3'→5': one base per oligo base, or two more for the dangling
positions past the oligo's 5' and 3' ends, `-` for no base, and extra target
bases in lower case between the two oligo bases they sit between (a site in
lower case only is read as upper case). Responses carry the site in that
form as `site`, the layout without extra bases as `target`, the extra bases
as `insertions` and the `bulges`.

| Duplex | Parameters (Biopython table) |
| --- | --- |
| DNA/DNA | SantaLucia (1998) unified (`DNA_NN3`, the default and the same as the rest of POET), SantaLucia & Hicks (2004), Sugimoto et al. (1996) or Breslauer et al. (1986) |
| DNA/DNA mismatches | Allawi & SantaLucia (1997-98) and Peyret et al. (1999) internal mismatches (`DNA_IMM1`), SantaLucia & Peyret (2001) terminal mismatches (`DNA_TMM1`), Bommarito et al. (2000) dangling ends (`DNA_DE1`); other adjacent mismatches as SantaLucia & Hicks (2004) internal loops |
| DNA/DNA bulges | Tanaka et al. (2004) single-base bulges (all 64, as in MELTING 5); SantaLucia & Hicks (2004) for two or more bases |
| RNA/RNA | Chen et al. (2012) (`RNA_NN3`, the default, the only one with G·U wobble pairs), Xia et al. (1998) or Freier et al. (1986); Turner & Mathews (2010) dangling ends (`RNA_DE1`) |
| DNA/RNA, RNA/DNA | Sugimoto et al. (1995) (`R_DNA_NN1`), 1 M NaCl; Banerjee et al. (2020) with its 2021 ΔS correction, 100 mM NaCl; or Xiang et al. (2022), 1 M NaCl, with single internal mismatches (a preprint, not peer-reviewed); all looked up on the RNA strand (a DNA oligo on RNA is not the same duplex as the same sequence in RNA on DNA) |
| Inosine in DNA/DNA | Watkins & SantaLucia (2005) (in `DNA_IMM1`): I·C, I·A, I·T and I·G, internal positions only |
| Inosine in RNA/RNA | Wright et al. (2018): I·C only, including terminal positions |

Biopython only returns Tm, so POET recovers ΔH and ΔS from two salt-free
`Tm_NN` evaluations at different strand concentrations, then applies the salt
correction itself. Three tables are not in Biopython and are passed to
`Tm_NN` as custom tables: Banerjee et al. (its end-dependent initiation does
not fit Biopython's table format and is added afterwards), Xiang et al. and
Wright et al.'s I·C pairs (with their terminal I·C term). Biopython applies the initiation terms
to the oligo's end bases even when they are mismatched or unpaired.

Mismatch parameters cover single internal or terminal mismatches and one
dangling base per end. Measured parameters for adjacent DNA mismatches only
exist for G·T/G·T tandems (Allawi & SantaLucia 1997, in `DNA_IMM1`), which are
used as nearest neighbours. Any other run of adjacent mismatches between two
Watson-Crick pairs is treated as a symmetric internal loop, following
SantaLucia & Hicks (2004) as MELTING 5 implements it ("san04"): the
single-mismatch steps of the two closing pairs (`DNA_IMM1`) plus the loop
initiation ΔG°37 for the loop's size in bases on both strands (3.6 kcal/mol
for a tandem, all entropy; sizes not in the table are extrapolated from the
next smaller one with 2.44 RT ln(n/m)). The steps between the mismatches are
left out, so a run of three or more G·T pairs is also a loop. The model has
not been tested against measured melting temperatures, and the tab says so
whenever it is used. Adjacent mismatches at a duplex end (or next to an
inosine) are rejected; mark them unpaired instead.

Bulges (unpaired bases of either strand inside a DNA/DNA duplex) need a
Watson-Crick pair on each side; unpaired bases of both strands facing each
other (an asymmetric internal loop) are rejected. Biopython is given the
duplex without the bulged bases, so the closing pairs stack on each other;
that stack is then replaced. A single-base bulge takes Tanaka et al.'s
(2004, Biochemistry 43:7143) measured ΔH and ΔS for the bulged base with its
two closing pairs, which stand for the whole region. A longer bulge follows
SantaLucia & Hicks (2004): initiation ΔG°37 by size (2.9 kcal/mol for two
bases, all entropy, extrapolated as for loops) plus the terminal A·T penalty
of the parameter set for each A·T closing pair, with no stacking across it.
(MELTING 5's code for this adds the penalty's entropy to the enthalpy; POET
adds its ΔH and ΔS separately.) The tab warns about bulges: single ones as
less accurate, longer ones as an untested model.

RNA/RNA takes G·U wobbles (with Chen 2012), I·C pairs and dangling ends but
no other mismatches; RNA/DNA hybrids take Watson-Crick pairs only, except
with Xiang et al. (below).

Pick the RNA/DNA set under *RNA/DNA parameters*. Banerjee et al. measured
their table near physiological salt, where it predicts their hybrids to
within about 1 °C while Sugimoto's 1 M table plus a salt correction is off by
about 5 °C. The salt correction is applied relative to 100 mM, so Banerjee is
best near that concentration and the tab warns when the Na⁺ equivalent is
outside 50–200 mM.

Xiang et al. (2022, [bioRxiv 10.1101/2022.11.25.517909](https://doi.org/10.1101/2022.11.25.517909))
is the only openly published RNA/DNA set covering all twelve single internal
mismatches (rG·dT, rU·dG, rA·dC, …); Watkins et al. (2011) published four of
them, and the rest of their set is only in DNA Software's commercial tools.
Xiang et al. measured 99 mismatched 11-mers in 1 M NaCl and fitted 113
parameters (16 Watson-Crick pairs, 96 mismatch neighbours and one
initiation term) together with the Watkins and Sugimoto data, so its
mismatches are used only with its own Watson-Crick pairs, never added to
Sugimoto or Banerjee. It is a preprint that has not been peer-reviewed, and
a few of its mismatch ΔH/ΔS values are very large (up to −44 kcal/mol for one
neighbour pair) with large errors, so Tm far from 37 °C is less certain than
ΔG°37. POET reproduces the preprint's own predictions for all 228 duplexes
in its Supplementary Table S4 (ΔH within 0.04 kcal/mol, Tm within 0.3 °C;
the published parameters are rounded), and like the paper predicts their
measured Tm to within 1.1 °C on average (0.9 °C for the 153 mismatched
ones). Those are the duplexes the parameters were fitted to, so this checks
the transcription, not independent accuracy. The Duplex Tm tab and
OligoN-Design show a warning whenever it is selected. It covers single internal mismatches only: terminal or adjacent
mismatches, unpaired ends and dangling bases are rejected.

Adjacent inosines and inosines in RNA/DNA hybrids have no parameters and are
rejected. For DNA/DNA the table shows the result with every inosine facing
C, A, T or G (keeping the rest of the binding site), and with two to six
inosines the Tm range over every combination of opposing bases. *Inosine
pairs with* sets the base facing every inosine; single ones can be changed
in the binding site. RNA inosines can only face C, because the I·U
parameters (Wright et al. 2007) are not openly available.

The tab has its own oligo, Na⁺/K⁺, Mg²⁺, dNTP and DMSO fields (start from
*Preferences*, or copy them again with *Use reaction conditions from
Preferences*). Salt is corrected with the method chosen in *Preferences*:
Biopython's method 5 (von Ahsen Na⁺ equivalent with SantaLucia's entropy
term) or method 7 (Owczarzy 2008, falling back to 2004); both were derived
for DNA and are only an approximation for RNA-containing duplexes. DMSO
lowers Tm by 0.6 °C per % (Primer3's default). Self-complementary DNA/DNA
and RNA/RNA oligos use the symmetry correction and C_T instead of C_T/4, so
their Tm can differ from *Primer analysis*, which keeps PerlPrimer's formula.

## Secondary structure (RNAfold)

The **RNAfold** tab folds one RNA or DNA sequence with
[ViennaRNA](https://www.tbi.univie.ac.at/RNA/)'s RNAfold, as
`RNAfold -p --MEA` does: the minimum free energy (MFE) structure and, with
*Partition function* on, the ensemble free energy, the frequency of the MFE
structure in the ensemble, the ensemble diversity, and the centroid and
maximum expected accuracy (MEA) structures. Each structure is drawn (naview
layout, or a circle for circular molecules), coloured by the probability of
each base's pair (or, for unpaired bases, of being unpaired) or by positional
entropy, and can be downloaded as SVG. The dot plot shows base-pair
probabilities above the diagonal and the MFE pairs below; hover over it to
read a pair's probability. The text output is RNAfold's own.

The options map to RNAfold's: energy parameters (`-P`: Turner 2004, the
default, Andronescu 2007, Langdon 2018, Turner 1999, or the DNA parameters
of Mathews 2004/1999, which fold the sequence as DNA), temperature (`-T`),
monovalent salt (`--salt`; 1021 mM is ViennaRNA's standard and applies no
correction), dangling ends (`-d2` or `-d0`), `--noLP`, `--noGU`,
`--noClosingGU`, circular (`-c`), the MEA γ (`--MEA`) and a hard structure
constraint in dot-bracket (`-C`, with `--enforceConstraint`). Sequences of
up to 3000 nt are accepted. ViennaRNA is installed with POET (the
`ViennaRNA` package from PyPI) and included in the downloadable apps; on the
command line, `poet-primers rnafold` does the same (see
[Command line](#command-line)). Please cite Lorenz R, Bernhart SH,
Höner zu Siederdissen C, et al. ViennaRNA Package 2.0. *Algorithms Mol Biol*
2011 6:26. [doi:10.1186/1748-7188-6-26](https://doi.org/10.1186/1748-7188-6-26)

## Universal primers from an alignment (DegePrime)

Primers meant for a whole group of organisms, such as 16S rRNA primers for
all bacteria, must bind a region that differs slightly between species. The
**DegePrime** tab takes an alignment of those sequences and finds,
at every position, the degenerate primer that matches as many of them as
possible.

![DegePrime: coverage along a 200-sequence alignment and the best primers found](docs/images/universal.webp)

1. Paste or open a multiple sequence alignment in FASTA format (from MAFFT,
   Clustal, SILVA, RDP, …).
2. **Trimming** removes columns that most sequences leave empty, such as
   insertions in only a few sequences. *Min. occupancy* 0.9 usually works
   well. To number positions along one sequence instead (for example
   *E. coli*), enter its name under *Or keep columns of*.
3. **Primer search**: set the *Primer length* and the *Max. degeneracy*, the
   number of different oligos the primer may stand for (Y = C or T counts 2,
   N counts 4). 12 is a common choice.
4. Click **Find universal primers**. The plot shows the coverage (the
   fraction of sequences matched) and the variability of every position;
   conserved regions show up as high coverage and low entropy. Click a bar or
   a table row to see that primer, its reverse complement for use as a
   reverse primer, and its Tm range.
5. Optionally, **Taxon coverage** shows how well each group is covered, for
   example per phylum. Taxonomy can come from SILVA-style FASTA headers
   (`>id Bacteria;Firmicutes;…`), a pasted `name<TAB>taxonomy` list or an RDP
   GenBank file.

Pick a high-coverage position near each end of the region you want to
amplify, use the second primer's reverse complement, and check the pair on
the **Primer analysis** and **AutoDimer** tabs. *Open in Degenerate analysis*
shows a primer's full oligo pool, and *Export DegePrime TSV* saves the
results table (DegePrime's columns plus `PrimerRevComp`). Searches of up
to about 1,000 sequences by 2,000 columns take seconds.

This is a port of DegePrime by Hugerth et al.; see
[DegePrime details](#degeprime-details) for how it works and where it
differs.

## Probes and primers for one group (OligoN-Design)

DegePrime finds primers that match as many organisms as possible. The
**OligoN-Design** tab does the opposite: it finds oligos that occur in most
sequences of one group (a genus, a family, a clade) and in almost none of
everything else, for FISH probes or group-specific PCR primers. The
sequences need not be aligned; typically they are SSU rRNA (16S or 18S)
from SILVA or PR2.

1. **Choose the sequences.** Either pick a *reference database*, a FASTA
   file on your computer listed in the configuration (see below), and type
   the target group: every sequence whose header contains that text (e.g.
   `Bifidobacterium`) is the target and all others the excluding set (or
   those matching *Excluding set*). Taxon names from SILVA-style headers
   are suggested as you type, and the tab shows how many sequences each set
   has. Or choose *Two FASTA sets* and paste or open a target and an
   excluding FASTA file.
2. **Candidate search**: every k-mer of the target sequences of the given
   *Lengths* (18 to 23 by default) is a candidate. It is kept if it occurs
   in at least *In target, at least* (80 %) of the target sequences and at
   most *In excluded, at most* (0 % in the web UI, i.e. in none;
   OligoN-Design's 1 % on the CLI) of the excluding ones. Switch % to
   *seqs* to give numbers of sequences instead.
3. **Specificity and accessibility**: for every candidate POET counts the
   excluding sequences it still matches with up to 1 or 2 substitutions,
   insertions or deletions (*Specificity → Near matches*), and rates its binding site on
   the rRNA accessibility map of *E. coli* 16S or *S. cerevisiae* 18S
   (Behrens et al. 2003): classes I (brightest) to VI. Accessibility uses
   MAFFT to place the oligos on the map, as OligoN-Design does; the
   downloadable app includes MAFFT.
4. Optionally **filter** the candidates (weakest class, brightness, GC,
   regions such as V2 or V4, …). The **thorough test** (on by default) runs
   on the best ones: self-dimers and hairpins (screened with AutoDimer, as in the
   AutoDimer tab), the longest run of one base and wildcard matches in the
   excluding set, with the matching taxa listed.
5. Click **Find specific oligos**. Candidates are ranked by the mean rank of
   their target coverage, excluding hits, near-matches and brightness
   (OligoN-Design's choice; set your own columns, orders and weights under
   *Ranking*). The plot shows the ranked oligos on the accessibility map.
   Click a row to see the oligo (target sense, i.e. a forward primer) and
   its reverse complement (the FISH probe or a reverse primer), both Tms,
   the formamide concentration for 35 °C hybridisation and the thorough
   test. *Primer analysis* and *Add to AutoDimer* take it to those tabs;
   *Log*, *Ranked* (the ranked candidates with their rank, like
   OligoN-Design's `_best.tsv`), *Oligos* and *Probes* export the tables and
   FASTA files.

   *Matches*, in the details, lists the sequences the oligo hits, grouped by
   species with their sequence IDs (strains): the target sequences it binds
   (exact match) and those it misses, and the excluded sequences it matches
   exactly, with 1 edit, with 2 edits and so on (edits are substitutions,
   insertions or deletions; up to the *Near matches* setting, at least 2).

For example, `Bifidobacterium` in a 1,572-sequence 16S database finds,
among others, the binding site of the published genus probe Bif164
(E. coli position 164) in about 10 s.

**Reference databases** are FASTA files on your computer that POET reads
directly from disk, so even large databases need no upload. Choose
*Add database…* at the bottom of the *Database* list (or in *Preferences*,
which also removes them; the files themselves are kept), give the file's path
(in the desktop app, *Browse…* picks it) and optionally a name. They are
stored in `databases.ini` in POET's configuration folder
(`~/.config/poet-primers/` on Linux, `%APPDATA%\poet-primers\` on Windows,
`~/Library/Application Support/poet-primers/` on macOS), which can also be
edited by hand:

```ini
[databases]
SILVA 138 SSU Ref NR99 = /data/silva/SILVA_138_SSURef_NR99_tax_silva.fasta
HSI 16S + Zymo mock = /path/to/refDB.fasta
```

They can also be given with `poet-primers serve --reference-db NAME=PATH`
or the `POET_REFERENCE_DBS` environment variable (these are listed but not
stored). Databases can be added or removed only from the computer running
POET: when `serve --host` lets other computers connect, they can only choose
among the listed names and never send a file path.

This is a port of OligoN-Design by Sandin et al. (2026); see
[OligoN-Design details](#oligon-design-details).

## Finding an oligo in a database (Oligo search)

The *Oligo search* tab finds where an oligo (a primer or probe you already
have) binds in a reference database (see *Reference databases* above).

1. Enter the oligo 5′→3′ (at least 8 bases; U is read as T), choose the
   database and, optionally, a text the headers must contain (e.g. a genus;
   separate several with commas).
2. Choose how many **edits** (substitutions, insertions or deletions, up to
   4) a match may have, and the **strand**: *both*, *+* (the oligo as given
   is in the database sequence) or *−* (its reverse complement is).
3. Click **Search**. The matching sequences are listed best first (fewest
   edits, then database order; the first 1,000 are listed), with the
   position of their best site and their number of sites.
4. Click a sequence to see it as a wrapped double-strand map: the database
   sequence over its complementary strand, a ruler, and an arrow for every
   site carrying the oligo's bases, with mismatches boxed and insertions
   marked. Arrows of + sites are drawn above the sequence, − sites below.
   Each site also gets a card with its alignment; clicking a card scrolls
   to its arrow. Sequences over 20 kb show only the lines near the sites.
5. **Duplex Tm →** on a site card, or a click on its arrow, opens the oligo
   and that binding site (with the neighbouring bases as dangling ends) in
   the *Duplex Tm* tab, which gives the Tm of the duplex with its
   mismatches. An insertion or deletion becomes a bulge there: an oligo
   base the database sequence lacks is left unpaired, and a database base
   the oligo lacks is an extra target base. The site is used as the search
   aligned it, not aligned again.

Matching uses the same edit distance as OligoN-Design's near matches.

## Degenerate (wobble) primers

Universal and family-specific primers often carry wobble positions written
as IUPAC codes, such as `AGAGTTTGATYMTGGCTCAG` (Y = C or T, M = A or C).
Such a primer is really an equimolar pool of every oligo the codes allow.
The **Degenerate analysis** tab describes that pool:

1. Enter the primer, 5′→3′, and click **Analyse**. All IUPAC codes are
   accepted (U is read as T); an *IUPAC nucleotide codes* table is under
   the form.
2. The **pool complexity** is the number of distinct oligos (4 in the
   example). Tm and %GC are given as minimum / average / maximum over the
   pool, using the reaction conditions from *Preferences*; the average
   assumes every oligo is equally abundant.
3. A **sequence logo** shows which bases each position carries and in what
   proportion.
4. **Disambiguate** lists every oligo with its own Tm and %GC, with the wobble
   positions highlighted. *Export table (TSV)* downloads the list.
5. **Inosine replacement** replaces every position that stands for at least
   *N* bases with inosine (I), which pairs with any base. With *N* = 2 every
   wobble position is replaced, and the example becomes
   `AGAGTTTGATIITGGCTCAG`, a single oligo. Higher values replace only the
   most degenerate codes (3: B, D, H, V and N; 4: N only).

Tm is only calculated for pools of up to 4,096 oligos; %GC is exact for any
pool size. The Tm of the inosine primer is not calculated here; paste it into
the *Duplex Tm* tab, which has inosine parameters for internal, non-adjacent
inosines.

## Screening a multiplex set (AutoDimer)

When several primer pairs go into one reaction, every primer can dimerise
with every other. The **AutoDimer** tab checks a whole set at once.

![AutoDimer: a six-oligo multiplex set screened for primer-dimers and hairpins](docs/images/autodimer.webp)

1. Paste the oligos, 5′→3′, one per line. Label them with FASTA-style
   `>name` lines so the results are readable. *Open file…* loads a text or
   FASTA file.
2. Click **Screen for dimers and hairpins**. Every pair of oligos, and each
   oligo with itself (self-dimers), is slid against each other, and each
   oligo is folded on itself to look for hairpins.
3. Primer-dimers and hairpins are listed in separate tables. Each hit shows
   the oligo(s), the alignment, its score (Watson–Crick matches minus
   mismatches), and rough Tm and ΔG estimates. *Save results (text)*
   downloads the full report.

*Min. dimer score* and *Min. hairpin score* set how strong an interaction
has to be before it is reported. For primer-dimers the default is 7; 7–8 is
a sensible cut-off for multiplex PCR primers, while a low value such as 3
lists nearly every weak interaction. Hairpin stems are short, so the hairpin
default is 4. If a screen finds nothing, *Try a lower score* reruns it with a
lower threshold. Na⁺, strand concentration and the ΔG temperature only
affect the Tm and ΔG estimates.

This is a port of AutoDimer by Vallone & Butler (NIST). Primer-dimer results
match the NIST web service exactly; see [AutoDimer details](#autodimer-details)
for how it works and where it differs.

## Preferences

The **Preferences** tab holds settings shared by all tabs:

- **Reaction conditions**: primer, Mg²⁺, Na⁺/K⁺ and dNTP concentrations, and
  the temperature for dimer ΔG. Tm uses SantaLucia (1998) nearest-neighbour
  parameters. Set these to match your PCR buffer.
- **Salt correction**: *von Ahsen 2001* (the default, as in PerlPrimer)
  converts Mg²⁺ to a Na⁺ equivalent (free Mg²⁺ taken as Mg²⁺ minus dNTPs)
  and applies SantaLucia's entropy correction. *Owczarzy 2004/2008* uses the
  empirical corrections of Owczarzy et al., fitted to melts in buffers with
  Mg²⁺, Na⁺/K⁺ and dNTPs. They depend on GC content and length, and work out
  how much Mg²⁺ the dNTPs bind. In typical PCR buffers it is usually the more
  accurate of the two. Tm and ΔG change everywhere POET reports them;
  primer-dimer ΔG always uses the von Ahsen Na⁺ equivalent, because the
  Owczarzy corrections are defined for whole duplexes, not for individual
  base-pair stacks. The original PerlPrimer only has von Ahsen, so results
  from *Owczarzy* won't match it.
- **Primer filters**: the %GC window used by *Exclude by %GC*, and rejection
  of runs (e.g. AAAAA) and repeats (e.g. ATATATAT), with separate settings
  for bisulphite primers.
- **CpG island prediction**: window size and thresholds for *Find CpG
  islands*.

Preferences are saved in your browser, so they persist between sessions but
are per browser and per computer. *Restore defaults* resets them.

## Command line

Check one or two primers without opening the browser:

```bash
.venv/bin/poet-primers analyse GAGAATGTGGGCTCTCAAGC GGCGTTAGTTTAAGTCACGG
```

Screen a file of oligos (FASTA-style `>label` lines) with AutoDimer:

```bash
.venv/bin/poet-primers autodimer primers.txt --score 7 --hairpin-score 4
```

Design group-specific probes with OligoN-Design, from two FASTA files or a
configured reference database (writes `PREFIX_log.tsv`,
`PREFIX_candidates.fasta` and `PREFIX_best.tsv`, as `oligoNdesign` does):

```bash
.venv/bin/poet-primers oligon -t target.fasta -e excluding.fasta -o mygroup -g 16S
.venv/bin/poet-primers oligon --database "HSI 16S + Zymo mock" --pattern Bifidobacterium -g 16S --thorough
```

`poet-primers oligon --self-test` runs a small example through MAFFT to
check the installation.

Fold one sequence with ViennaRNA (a sequence, a FASTA file or `-` for
standard input; the options follow RNAfold's, and so does the output):

```bash
.venv/bin/poet-primers rnafold CUACGGCGCGGCGCCCUUGGCGA -p
.venv/bin/poet-primers rnafold hairpin.fasta -P dna_mathews2004 --salt 50 -T 60
```

Run `poet-primers --help` or `poet-primers <command> --help` for all options.

## Differences from PerlPrimer

Intentional changes:

- **Bisulphite reverse primers**: PerlPrimer searched reverse primers for
  `CG` on the reversed (not complemented) top strand. That finds GpC sites,
  not CpG sites, so CpG exclusion and the degenerate `R` bases were applied
  to the wrong positions. POET checks the real CpG sites. The parity test
  disables this fix to confirm everything else matches.
- **CpG islands** that run to the end of the sequence are now reported
  (PerlPrimer silently dropped them).
- **Default target range**: with no range given, primers are placed in the
  first and last quarter of the sequence, each region at most 300 bp.
  PerlPrimer defaulted to the longest ORF (standard PCR) or CpG island
  (bisulphite); the *Find ORF* and *Find CpG islands* buttons still set the
  range that way. Wide ranges produce many pairs and take correspondingly
  longer.
- **Sequencing** uses its own *Exclude %GC* and *GC clamp* options.
  PerlPrimer showed these checkboxes but applied the Standard PCR settings.
- **Exon mapping**: NCBI Spidey is no longer distributed. POET aligns the
  mRNA to the genomic sequence itself (exact-match exons, junctions placed
  at GT…AG where the sequence is ambiguous), or takes exon structure from
  Ensembl.
- **Ensembl** is queried through its REST API instead of scraping web pages.
- **BLAST** opens NCBI web BLAST with the primers filled in, rather than
  polling and parsing results inside the application.

Not ported: the Contig Viewer TCP link, `.ppr` project files, local BLAST,
and the *Find primers with cloning* range search. Preferences are stored
per browser.

## AutoDimer details

PerlPrimer had no equivalent of the AutoDimer tab. It ports AutoDimer
(Vallone & Butler, *BioTechniques* 37:226–231, 2004), which screens sets of
multiplex primers for primer-dimers and hairpins. The original Visual
Basic program is distributed only as a compiled binary, so the algorithm was
reconstructed from the paper and calibrated against the web version NIST hosts
at [dnaanalysis.nist.gov](https://dnaanalysis.nist.gov/DNAAnalysis/primer-tools).

- Each pair of oligos, including each oligo with itself, is slid against each
  other, and each oligo is folded with 4- and 5-base loops and stems of at
  least 2 bp. Score = Watson–Crick matches − mismatches; alignments scoring at
  least the dimer or hairpin threshold are reported.
- Tm and ΔG use SantaLucia (1998) unified nearest-neighbour parameters with
  his empirical salt correction (Na⁺ only). Stacks are counted only between
  adjacent matched pairs, and each mismatch adds 0.438 kcal/mol to ΔH. These
  are rough estimates intended for ranking.

Primer-dimer results (alignments, matches, scores, Tm and ΔG) match the NIST
web service exactly, including some of its quirks:

- For oligos of different lengths, overlaps are tried from both ends of the
  shorter oligo. If the longer one is 4 or more bases longer, a few extra
  shifts follow. These compare bases offset by one from where they are drawn.
- Unknown bases (N, ambiguity codes) count as mismatches, and the mismatch
  penalty is not applied to the last position of an alignment.

Deliberate differences from the NIST service:

- **Self-dimers** are screened, as in the original program (the paper counts
  (n² + n)/2 comparisons for n oligos). The NIST web service skips them. A
  self-dimer's full overlap is listed once.
- Primer-dimers and hairpins are screened together, with separate score
  thresholds. NIST runs them separately with one threshold.

- If the longer oligo is at least 2n + 3 bases (n = shorter length), NIST
  reports an error. POET caps the extra shifts instead.
- Lower-case bases are read as upper case. NIST never pairs them. U is read as T.
- **Hairpin Tm and ΔG** follow the paper: stem duplex plus a 5.6 kcal/mol
  (entropic) loop penalty, Tm = ΔH/ΔS. The values NIST reports for hairpins
  could not be reproduced. Hairpin folds, matches and scores match NIST, except
  where NIST sizes a stem wrongly next to ambiguity codes.
- The paper's own example (Figure 3) gives Tm 7.5 °C and ΔG −2.42 kcal/mol for
  the VB program, versus 4.0 °C and −1.89 kcal/mol here and on the NIST site.

## DegePrime details

The DegePrime tab ports [DegePrime](https://github.com/EnvGen/DEGEPRIME)
(Hugerth et al., *Appl Environ Microbiol* 80:5116–5123, 2014) and its three
scripts:
`TrimAlignment.pl` (trimming), `DegePrime.pl` (the primer search, with
coverage per taxon) and `MakeSilvaTaxonomy.pl` / `MakeRdpTaxonomy.pl`
(taxonomy from SILVA headers and RDP GenBank files). The search uses
DegePrime's *Weighted Randomised Merging*: in each of *Iterations* rounds,
distinct oligos in the window are drawn at random, weighted by how many
sequences carry them, and merged into a degenerate primer while its
degeneracy stays within the limit; the round matching the most sequences
wins. The draw, including its slight bias towards the first-listed oligo
and the way drawn oligos are removed from the pool, is ported as written.

Trimming output and the search output are compared with the Perl scripts
in `tests/test_universal.py` (set `DEGEPRIME_DIR` to a DegePrime checkout).
Wherever the search has a single answer, the output is identical; elsewhere
both pick at random, and they find primers of the same coverage on average.

Differences:

- **Reproducible results**: DegePrime used Perl's unseeded random numbers
  and hash order, so every run could differ. Here every window has its own
  random generator, seeded from *Random seed* and the window position, so
  the same settings always give the same primers, and a search of part of
  the alignment gives the same primers as a full search. Large searches are
  split over several processes.
- **Speed**: rounds stop early once no further oligo can be merged, and
  windows where every oligo fits within the degeneracy limit skip the
  random search (it always returns all of them).
- **Duplicate sequence names** are rejected; DegePrime silently kept only
  the last sequence with a given name.
- **Taxa** are listed only if they occur in the alignment, and sequences
  without a taxonomy are counted as *(unassigned)* (DegePrime left them
  out). RDP records without a `Root;…` lineage are skipped (the Perl script
  reused the previous record's lineage).
- The output adds the alignment column of each window, before trimming.

## OligoN-Design details

The OligoN-Design tab ports
[OligoN-Design](https://github.com/MiguelMSandin/oligoN-design) 1.1.0
(Sandin et al., *Mol Ecol Resour* 26:e70140, 2026) and the scripts of its
`oligoNdesign` pipeline and thorough tests: `sequenceSelect` (target and
excluding sets by header pattern), `findOligo` (candidate k-mers, their
target and excluding hits, substitution mismatches, flank and centre
counts, GC filter, OligoN's Tm and formamide estimate), `testOligo`
(near-matches with insertions and deletions), `alignOligo` and `rateAccess`
(accessibility on the maps of Behrens et al. 2003, *Appl Environ Microbiol*
69:1748–1758), `filterLog`, `testThorough` and
`selectLog` (ranking). The tables keep OligoN-Design's column names, so
exported logs read like the originals'. POET adds three columns: the
Tm of the probe on the target strand (`Tm_NN`) and the most stable
self-dimer ΔG of the oligo and of the probe (`dimer_dG`, `probe_dimer_dG`).
`Tm_NN` is calculated as in the *Duplex Tm* tab: by default a DNA probe on
rRNA with the RNA/DNA parameters of Banerjee et al. 2020, at the oligo, salt
and dNTP concentrations from *Preferences*. *Expert options → Melting
temperature* (collapsed) switches the probe or target to DNA or RNA (e.g. DNA/DNA
for PCR primers), picks other parameter tables, and sets the concentrations
and DMSO. `Tm` keeps `findOligo`'s GC formula.

`findOligo`, `selectLog`, `rateAccess` and `testThorough` are compared with
the original scripts, and `testOligo` with `agrep`, in
`tests/test_oligon.py` (set `OLIGON_DESIGN_DIR`, see
[Testing](#testing)); the outputs are identical apart from the fixes below.

Differences:

- **No agrep**: `testOligo` counted near-matches with `agrep -c -k`. POET
  finds the same matches (edit distance up to *k* anywhere in a sequence)
  with a pigeonhole filter and Myers' bit-vector algorithm, and counts each
  sequence once. agrep also counted matching FASTA header lines, and on
  full-length 16S sequences `agrep -c` sometimes counts one more match than
  the lines it prints (e.g. 61 vs 60). On a Bifidobacterium run, 29 of 1,480
  counts were 1 higher in the original for that reason; all other columns of
  the log were identical. Its input
  is normalised like `findOligo`'s (upper case, gaps removed, U → T), and so
  is `testThorough`'s.
- **MAFFT optional**: accessibility runs `alignOligo`'s three MAFFT steps
  when MAFFT is available (bundled in the app, `POET_MAFFT`, the
  repository's Miniforge environment or `PATH`). Without it, each oligo is
  placed through a banded alignment of a target sequence containing it to
  the template, which is approximate, and the result says so.
- **Ranking is numeric**: `selectLog` sorted the columns as text, so 10
  hits ranked before 9.
- **GC filter applied**: the `oligoNdesign` wrapper passed the GC range to
  `findOligo` as `-c`, its centre option, so it had no effect.
- **Centre counts**: `findOligo` checked centred mismatches against the
  flank width; `testThorough` counted one-mismatch hits at position 2 under
  two mismatches. Both are fixed.
- **Regions** are listed along the oligo (rateAccess joined a set, so the
  order varied between runs), and the region filter matches whole region
  names (`filterLog`'s `C1` also matched `C10`). `filterLog`'s self-dimer and
  hairpin limits, which it accepted but ignored, are applied.
- **Defaults**: oligo lengths 18–23 (OligoN-Design: 18 and 20).
- **Self-dimers and hairpins by AutoDimer**: `testThorough`'s `selfDimer`
  and `hairPins` counted any alignment with at least *n* paired bases,
  however many mismatches lay between them, and any stem whose reverse
  complement occurs downstream; with their defaults (5 and 3) 99 % and 80 %
  of random 18–23-mers were flagged. The thorough test now screens each
  oligo with AutoDimer (score = matches − mismatches, hairpins with 4- or
  5-base loops) at the AutoDimer tab's default minimums, 7 and 4, which flag
  7 % and 5 % of random 18–23-mers. `self-dimer_count` and `hairpin_count`
  keep their names and count the AutoDimer hits; the details show each
  hit's alignment, score and ΔG.
- Kept as written: target and excluding hits count k-mer occurrences (a
  k-mer twice in one sequence counts twice), and IUPAC codes in the
  sequences are matched literally.

## For developers

### Using POET as a Python library

```python
from poet_primers.design import design_pcr, Search
from poet_primers.thermo import Conditions, melting_temperature

melting_temperature("ACGTACGTAGCTAGCTAGGA", Conditions(mg_mm=2.0))

result = design_pcr(open("gene.fa").read(), search=Search.OUTWARDS)
for pair in result.pairs[:5]:
    print(pair.forward, pair.reverse, pair.amplicon, pair.dimer_dg)
```

### Project layout

```
src/poet_primers/
  sequence.py    parsing, complementation, composition, genetic code
  thermo.py      nearest-neighbour tables, Tm, dG, reaction conditions
  dimer.py       primer-dimer prediction and diagrams
  features.py    ORF and CpG island detection
  design.py      PCR, bisulphite, qPCR and sequencing primer design
  cloning.py     REBASE parsing and cloning tails
  exons.py       mRNA-to-genome exon mapping (replaces Spidey)
  ensembl.py     Ensembl REST client
  report.py      primer analysis, sequence maps, text reports
  autodimer.py   AutoDimer primer-dimer and hairpin screening of oligo sets
  degenerate.py  degenerate (IUPAC) primer pools, sequence logo data, inosine
  duplex.py      duplex Tm via Biopython: DNA/RNA hybrids, mismatches, inosine pairs
  rnafold.py     secondary structure via ViennaRNA (`poet-primers rnafold`)
  universal.py   DegePrime port: alignment trimming, universal degenerate primers
  oligon.py      OligoN-Design port: candidate search, near-match counts, filter, ranking
  oligon_access.py   rRNA accessibility maps, MAFFT placement, consensus
  oligon_thorough.py self-dimers, hairpins and wildcard matches (testThorough)
  oligon_cli.py  `poet-primers oligon`
  oligo_search.py  an oligo's sites in a reference database (Oligo search tab)
  refdb.py       reference FASTA databases from databases.ini
  cli.py         command-line entry point (no command: desktop window)
  desktop.py     standalone desktop window (pywebview) for `serve --window`
  web/           Flask app factory, JSON API, template and static assets
  data/gcg.603   REBASE restriction enzyme database
  data/access_16S.tsv, access_18S.tsv   accessibility maps (Behrens et al. 2003)
tests/           unit, API, PerlPrimer, DegePrime, OligoN-Design and NIST AutoDimer parity tests
packaging/       PyInstaller spec, AppImage files, icons, build.py and mafft.py for the binaries
tools/           Perl harness generator, NIST AutoDimer fixture fetcher, icon generator,
                 accessibility map extractor
environment.yml  Miniforge environment (Python, MAFFT, original OligoN-Design, POET)
```

### Setup and checks

```bash
.venv/bin/pip install -e '.[dev]'
.venv/bin/ruff check . && .venv/bin/ruff format --check .
.venv/bin/mypy
.venv/bin/pytest
```

Or use a Miniforge environment, which also brings MAFFT and the original
OligoN-Design scripts. Install Miniforge into `miniforge3/` in the checkout
without letting it change your shell profile (no `conda init`; keep the
folder out of git with a `/miniforge3/` line in `.git/info/exclude`), then
install the project environment into its base environment and call the
tools by path:

```bash
bash Miniforge3-Linux-x86_64.sh -b -p miniforge3
miniforge3/bin/mamba env update -p miniforge3 -f environment.yml
miniforge3/bin/pytest
```

### Building the binaries

The downloadable files are built with [PyInstaller](https://pyinstaller.org/).
Each one has to be built on its own operating system:

```bash
.venv/bin/pip install -e '.[server,desktop,bundle]'
.venv/bin/python packaging/build.py
```

or, with the Miniforge environment, `miniforge3/bin/python packaging/build.py`.
The build bundles MAFFT for the OligoN-Design tab (`packaging/mafft.py`):
on Linux from the Miniforge environment (or `POET_MAFFT_PREFIX`, or the
system's), on macOS and Windows the official MAFFT 7.526 packages, downloaded
and checked against pinned checksums. Bioconda has no MAFFT for those two.
In a conda build the spec takes OpenSSL from the environment (its Python
needs it) but the graphics, font, X and SQLite libraries from the host, and the AppImage
reads the host's CA certificates at run time.

This writes `dist/poet-primers-<version>-x86_64.AppImage` on Linux (the AppImage
bundles Qt WebEngine, and appimagetool is downloaded on first use),
`dist/poet-primers-<version>-windows-x64.exe` on Windows and
`dist/poet-primers-<version>-macos-<arch>.dmg` on macOS. The *Build binaries*
GitHub Actions workflow builds all three on demand (Linux in the Miniforge
environment, macOS and Windows with python.org Python) and runs
`oligon --self-test` on each. Pushing a `v*` tag also
attaches them to a GitHub Release. To redraw the icons, run
`python tools/make_icons.py` (needs Pillow).

### Testing

The unit and API tests run anywhere. The parity tests compare this port
against the original Perl code on randomly generated inputs. They extract
PerlPrimer's algorithm subroutines into a headless harness
(`tools/perl_harness.py`), so they need Perl ≥ 5.14 and the original source:

```bash
PERLPRIMER_PL=perlprimer-1.1.21/perlprimer.pl .venv/bin/pytest tests/test_parity.py
```

The DegePrime tests compare trimming and searches with the original
scripts when `DEGEPRIME_DIR` points to a checkout of
[EnvGen/DEGEPRIME](https://github.com/EnvGen/DEGEPRIME):

```bash
DEGEPRIME_DIR=../DEGEPRIME .venv/bin/pytest tests/test_universal.py
```

The OligoN-Design tests run `findOligo`, `selectLog`, `rateAccess` and
`testThorough` (and `testOligo`, if `agrep` and `bc` are installed) when
`OLIGON_DESIGN_DIR` points to its scripts: a checkout's `scripts/` folder, or
the `bin/` of an environment with OligoN-Design installed. Without Biopython
the tests supply a stand-in for the one function the scripts use.

```bash
OLIGON_DESIGN_DIR=miniforge3/bin miniforge3/bin/pytest tests/test_oligon.py
```

`tests/test_autodimer_nist.py` replays results recorded from the NIST
AutoDimer web service (`tests/data/autodimer_nist.json`) offline. To record
them again (this sends only the script's synthetic test sequences to NIST):

```bash
.venv/bin/python tools/fetch_autodimer_nist.py > tests/data/autodimer_nist.json
```

## Licence and credits

POET is free software under the GNU General Public License, version 3
or (at your option) any later version. See [LICENSE](LICENSE). PerlPrimer
and DegePrime are licensed under the GPL version 2 or later and
OligoN-Design under GPL version 3, so POET as a whole is GPL-3.0-or-later
since version 2.3.1. The downloadable apps include MAFFT, which has its own
BSD licence (`LICENSE-MAFFT` next to it), and the ViennaRNA Package, which
has its own licence (`LICENSE-ViennaRNA`): free for research, educational
and commercial use and modification as long as it is not redistributed for
a fee and its authors are credited; including it in a commercial product
needs the authors' permission.

- Original PerlPrimer © 2003-2011 Owen Marshall.
- Restriction enzyme data from [REBASE](http://rebase.neb.com/).
- AutoDimer: P. M. Vallone and J. M. Butler, National Institute of Standards
  and Technology (NIST).
- DegePrime © 2008-2013 Anders Andersson.
- OligoN-Design: Miguel M. Sandin and co-authors (GPL-3.0).
- rRNA accessibility maps: Behrens et al. 2003.
- MAFFT © 2006 Kazutaka Katoh (BSD licence).
- ViennaRNA Package © Ivo L. Hofacker, Ronny Lorenz and co-authors,
  Institute for Theoretical Chemistry, University of Vienna (own licence,
  see above).
- Lorenz R, Bernhart SH, Höner zu Siederdissen C, et al. ViennaRNA Package
  2.0. *Algorithms Mol Biol* 2011 6:26.
  [doi:10.1186/1748-7188-6-26](https://doi.org/10.1186/1748-7188-6-26)
- Marshall OJ. PerlPrimer: cross-platform, graphical primer design for
  standard, bisulphite and real-time PCR. *Bioinformatics* 2004
  20(15):2471-2472. [doi:10.1093/bioinformatics/bth254](https://doi.org/10.1093/bioinformatics/bth254)
- Vallone PM, Butler JM. AutoDimer: a screening tool for primer-dimer and
  hairpin structures. *BioTechniques* 2004 37(2):226-231.
  [doi:10.2144/04372ST03](https://doi.org/10.2144/04372ST03)
- Hugerth LW, Wefer HA, Lundin S, et al. DegePrime, a program for degenerate
  primer design for broad-taxonomic-range PCR in microbial ecology studies.
  *Appl Environ Microbiol* 2014 80(16):5116-5123.
  [doi:10.1128/AEM.01403-14](https://doi.org/10.1128/AEM.01403-14)
- Sandin MM, Walde M, Henry N, Berney C, Simon N, Forn I, Massana R,
  Richter DJ. OligoN-design: A simple and versatile tool to design specific
  probes and primers from large heterogeneous datasets. *Mol Ecol Resour*
  2026 26(3):e70140. [doi:10.1111/1755-0998.70140](https://doi.org/10.1111/1755-0998.70140)
- Behrens S, Rühland C, Inácio J, et al. In situ accessibility of
  small-subunit rRNA of members of the domains *Bacteria*, *Archaea*, and
  *Eucarya* to Cy3-labeled oligonucleotide probes. *Appl Environ Microbiol*
  2003 69(3):1748-1758. [doi:10.1128/AEM.69.3.1748-1758.2003](https://doi.org/10.1128/AEM.69.3.1748-1758.2003)
- Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7:
  improvements in performance and usability. *Mol Biol Evol* 2013
  30(4):772-780. [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
- Roberts RJ, Vincze T, Posfai J, Macelis D. REBASE: a database for DNA
  restriction and modification: enzymes, genes and genomes. *Nucleic Acids
  Res* 2023 51(D1):D629-D630. [doi:10.1093/nar/gkac975](https://doi.org/10.1093/nar/gkac975)
