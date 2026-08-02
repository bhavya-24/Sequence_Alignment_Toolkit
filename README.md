# Blast101: CLI and test suite

A command-line interface and automated test suite built on top of **Blast101**, a
teaching implementation of BLAST-style heuristic protein search and full
Smith-Waterman alignment.

The underlying Blast101 codebase is course material from the *Bioinformatics
Algorithms* class at the University of Edinburgh. See
[ORIGINAL_README.md](ORIGINAL_README.md) for the original documentation and
attribution. This repository adds three things on top of it:

1. `blast101_cli.py`, a single validated entry point replacing the "right-click, Run in PyCharm" workflow
2. `test_blast101.py`, 32 automated tests across 9 test classes
3. `part3_extra_questions.py`, written analysis of BLAST search behaviour with reproducible supporting code

> **On provenance:** the original course files (`blast_101_search.py`,
> `smith_waterman_p.py`, `smith_waterman_search.py`, `build_expect_scores.py`,
> `calc_bit_and_evalues.py`, `create_seq_word_dict.py`, `process_fasta_file.py`,
> `print_logger.py`, `programme_settings.py`, `biopython_eg.py`) are unmodified.
> All added work sits in the three files listed above. That separation is
> deliberate, for reasons explained in
> [Bugs found in the original code](#bugs-found-in-the-original-code).

---

## Contents

- [Quick start](#quick-start)
- [Usage](#usage)
- [Databases](#databases)
- [Configuration](#configuration)
- [Testing](#testing)
- [Bugs found in the original code](#bugs-found-in-the-original-code)
- [Project layout](#project-layout)
- [Design notes](#design-notes)
- [Licence and attribution](#licence-and-attribution)

---

## Quick start

```bash
git clone https://github.com/<your-username>/blast101.git
```

```bash
cd blast101 && pip install -r requirements.txt
```

Run a BLAST search against the small bundled test database:

```bash
python blast101_cli.py blast -q PWNAAPLHNFGEDFLQPYVQLQQNFSASDLEVNLEATRESHAHFSTPQALELFLNYSVTP -d uniprot_bit2.fasta
```

Verify the install:

```bash
python blast101_cli.py test
```

Python 3.9 or later (developed on 3.14). Dependencies are `blosum`, `numpy`,
`scipy`, `pandas`, `matplotlib`, and `seaborn`. `biopython` is optional and only
needed for `biopython_eg.py`.

---

## Usage

Running with no arguments prints the full help and examples:

```bash
python blast101_cli.py
```

### Modes

| Mode | Description |
|------|-------------|
| `blast` | BLAST-style heuristic search: word matching, then diagonal extension, then Smith-Waterman on the top hits |
| `sw` | Full Smith-Waterman search. Exhaustive and correct, but slow on large databases |
| `stats` | Random-sequence simulation for Gumbel and E-value calibration |
| `test` | Run the 32-test suite. Exits non-zero on failure |
| `interactive` | Guided step-by-step prompts for users unfamiliar with the flags |

### Search options (`blast` and `sw`)

| Flag | Description |
|------|-------------|
| `-q`, `--query` | Protein query sequence typed directly |
| `-f`, `--fasta-query` | Read the query from a FASTA file (first record). Mutually exclusive with `-q` |
| `-d`, `--database` | FASTA database to search |
| `-g`, `--gap` | Gap penalty. Must be negative |
| `-b`, `--blosum` | Substitution matrix: `45`, `50`, `62`, `80`, or `90` |
| `--max-scores` | Maximum top-scoring hits to retain |
| `--max-alignments` | Maximum alignments to display (`blast` only) |

### Examples

Search from a FASTA file with a stricter gap penalty and BLOSUM80:

```bash
python blast101_cli.py blast -f query.fasta -d uniprot_bit2.fasta -g -11 -b 80
```

Exhaustive Smith-Waterman, top 50 hits only:

```bash
python blast101_cli.py sw -q MVLSPADKTNVK -d uniprot_bit2.fasta --max-scores 50
```

Run the calibration simulation and plot the Gumbel fit:

```bash
python blast101_cli.py stats --loops 10000 --show-fit
```

Guided mode:

```bash
python blast101_cli.py interactive
```

### Input validation

The CLI validates everything before any search code is imported, so bad input
fails immediately with a readable message instead of a traceback from deep inside
the alignment loop.

- Every character in the query must be one of the standard 20 residues (`ACDEFGHIKLMNPQRSTVWY`). Invalid characters are listed back to you.
- Sequences longer than 10 residues that are more than 85% `A/T/C/G/N` are rejected as nucleotide input, since Blast101 only searches protein.
- The database file must exist, be non-empty, and begin with a FASTA header (`>`).
- The gap penalty must be negative.
- `argparse` restricts the matrix choice to the five supported BLOSUM tables.
- Queries below 3 residues are rejected, as are empty ones.

Every run prints its resolved configuration before starting, so the parameters
actually in effect are always visible:

```
---------------------------------------------------------------
  Run Configuration
---------------------------------------------------------------
  Mode              : BLAST
  Database          : uniprot_bit2.fasta
  Query sequence    : PWNAAPLHNFGEDFLQPYVQLQQNFSASDLEVNLEATRESHAHFSTPQAL...
  Query length      : 60 residues
  BLOSUM matrix     : BLOSUM62
  Gap penalty       : -8
  Word size         : 4
  T-score threshold : 15
  Max extension     : 40
  Max scores        : 200
  Max alignments    : 100
---------------------------------------------------------------
```

---

## Databases

`uniprot_bit2.fasta` (16 KB) is bundled. It is a small SwissProt subset, and it is
what the regression tests run against. Use it for development and for anything you
want to finish in under a second.

`uniprot_sprot.fasta` (about 274 MB) is not in this repository. It exceeds
GitHub's 100 MB per-file limit and is freely available upstream. To fetch it:

```bash
curl -O https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz && gunzip uniprot_sprot.fasta.gz
```

Place the result in the repository root. `settings.ini` already points at it by
default. A full `sw` search against SwissProt takes hours, so use `blast` mode or
pass `-d uniprot_bit2.fasta` instead.

The E-value constants in `settings.ini` (`current_library_size`,
`current_library_seq_count`, `k`, `lam`) are calibrated for the SwissProt release
used during development. Searching a different database without recalibrating via
`stats` gives E-values that are numerically off, though the ranking of hits stays
correct.

---

## Configuration

`settings.ini` holds all tunable parameters and persists between runs. The CLI
deliberately exposes only the parameters a typical user changes per search (query,
database, gap penalty, matrix, result limits), mirroring how the NCBI BLAST web
form works. Everything else (`word_size`, `tscore`, `max_extension_length`,
`min_extension_score`) stays in the file.

| Section | Key settings |
|---------|--------------|
| `[DEFAULT]` | `database`, `query_sequence`, `seq_gap`, `blosum`, `current_library_size`, `k`, `lam` |
| `[BLAST]` | `word_size`, `tscore`, `tscore_sim`, `max_extension_length`, `max_scores`, `max_alignments` |
| `[SWSEARCH]` | `max_sw_scores` |
| `[BUILD_EXPECT]` | `random_loops`, `alphabet`, `random_file`, `show_fit`, `update_settings` |

### How CLI overrides work

The original search modules call `programme_settings.read()` at module import
time, which re-reads `settings.ini` from disk and discards any in-memory changes.
To override settings without modifying those modules, the CLI:

1. Reads and stashes the original `settings.ini` content
2. Writes the CLI overrides to disk
3. Imports the search module, which picks them up
4. Restores the original file in a `finally` block

This is the least invasive option given module-level imports, and it keeps
`settings.ini` byte-identical after every run, including on failure. The trade-off
is real, though: a hard kill (`SIGKILL`, power loss) between steps 2 and 4 leaves
the file modified. The sturdier alternative is refactoring the search modules to
accept parameters directly, which would mean rewriting the course code rather than
building on it.

---

## Testing

```bash
python blast101_cli.py test
```

or equivalently:

```bash
python test_blast101.py
```

Both print a per-test result, a pass/fail summary, and the specific assertion
message for anything that fails. Both exit non-zero on failure, so the suite drops
straight into CI or a pre-commit hook.

```
---------------------------------------------------------------
  Test Summary
---------------------------------------------------------------
  Tests run : 32
  Passed    : 32
  Failed    : 0
  Errors    : 0
  Skipped   : 0
---------------------------------------------------------------
  RESULT: ALL TESTS PASSED
---------------------------------------------------------------
```

### Coverage

| Test class | Tests | What it covers |
|------------|-------|----------------|
| `TestSmithWaterman` | 5 | Hand-calculated scores (`WW`=22, `A`=4, `MVLS`=17), symmetry, gap penalty reduces score |
| `TestBlosumMatrix` | 3 | Matrix loads, `W:W`=11 is the highest diagonal, known off-diagonals (`D:E`=2, `W:G`=-2) |
| `TestWordDictionary` | 3 | Dictionary non-empty, neighbour expansion adds words, every expanded word scores at or above T against the *original* query word |
| `TestFastaProcessing` | 3 | Single-record parsing, multi-line sequence concatenation, global-state persistence |
| `TestStatistics` | 3 | E-value monotonicity, known strong hit (score 300 gives E≈4e-5, bit≈51), known weak hit (score 40 gives E≈0.24, bit≈38) |
| `TestSequenceValidation` | 4 | Valid protein accepted, empty rejected, DNA detected, gap score sign enforced |
| `TestIntegration` | 3 | Full SW pipeline over a 3-sequence database: returns results, Nanog is top hit, scores descend |
| `TestRegression` | 3 | SW over `uniprot_bit2.fasta` reproduces lecture values: `NANOG_MOUSE`=320, `NANG2`=103, top 3 = [320, 103, 94] |
| `TestBugDetection` | 5 | Asserts the five known defects still exist in the original sources |
| **Total** | **32** | |

Three complementary levels are used. Unit tests pin individual functions to
hand-calculated values. Property tests assert invariants that must hold for any
input: symmetry, monotonicity, threshold guarantees. Integration tests exercise the
whole pipeline against sequences with known answers.

The `TestWordDictionary` threshold test is worth singling out. Neighbourhood words
must score at or above T when compared against the *original query word*, not
against themselves. It is an easy detail to get backwards, and getting it backwards
silently destroys search sensitivity. The test checks it explicitly for every
generated word.

---

## Bugs found in the original code

Five defects were found in the course codebase during testing and code review. The
original files are left unmodified. Instead, `TestBugDetection` asserts each bug is
present. These tests pass *because the bugs exist*. If someone fixes one, the
corresponding test fails, which is the signal that the fix landed.

| Location | Bug | Impact |
|----------|-----|--------|
| `smith_waterman_search.py:61` | `len = len(query_sequence)` shadows the built-in | Any later `len()` call raises `TypeError: 'int' object is not callable` |
| `blast_101_search.py:293` | Uses leftover loop variable `i[4]` instead of `val[4]` | Every result prints the same bit score and E-value. Visible in the output as an identical `Bit Score: 37 Expect: 0.52565` on every hit |
| `smith_waterman_search.py:65`, `blast_101_search.py:262` | Hardcoded `"logs\SWsearch.csv"` | Invalid escape sequence, and breaks on Linux and macOS |
| `build_expect_scores.py:68` | `sum = 0` shadows the built-in | `sum()` unavailable for the rest of the module |
| `process_fasta_file.py:12-15` | Module-level `bestscore` and `res` globals never reset | Calling the function twice mixes results from the previous call into the next |

### Known limitations

- `blast_101_search.py` calls `blast101_run()` at module level (line 342) with no
  `if __name__ == "__main__"` guard, so importing it starts a full search. The
  BLAST diagonal-extension logic therefore cannot be unit-tested directly. It is
  covered indirectly via `create_seq_word_dict` and by code review. Adding a main
  guard would make `extend_diagonal` and `process_blast` testable.
- `build_expect_scores.py` has the same problem. It runs a full simulation on
  import.
- The integration database is only 3 sequences. A larger fixture, say 50 to 100
  across several protein families, would cover multi-domain proteins, very short
  sequences, and non-standard residues.
- The tests have not been run on Linux or macOS. Given the hardcoded backslash
  paths above, cross-platform verification is needed.

---

## Project layout

```
.
├── blast101_cli.py            # CLI entry point: argument parsing, validation, dispatch
├── test_blast101.py           # 32-test suite + run_tests() programmatic entry point
├── part3_extra_questions.py   # Written analysis + reproducible supporting code
├── settings.ini               # Persistent parameters for all modules
├── requirements.txt
│
│   # --- unmodified course code ---
├── blast_101_search.py        # BLAST heuristic search pipeline
├── smith_waterman_search.py   # Exhaustive SW database search
├── smith_waterman_p.py        # Core SW dynamic programming + traceback
├── create_seq_word_dict.py    # Query word dictionary + neighbourhood expansion
├── process_fasta_file.py      # FASTA iteration and top-score bookkeeping
├── calc_bit_and_evalues.py    # Gumbel fit, bit scores, E-values
├── build_expect_scores.py     # Random-sequence simulation for calibration
├── programme_settings.py      # settings.ini read/write
├── print_logger.py            # Tee terminal output to a log file
├── biopython_eg.py            # Example: submit a search to NCBI BLAST
│
├── uniprot_bit2.fasta         # Small test database (16 KB)
└── logs/
    ├── randomSW_100k.txt      # Simulation output, 100k trials
    ├── randomSW_1M.txt        # Simulation output, 1M trials
    └── toyfasta.fasta         # Minimal FASTA fixture
```

---

## Design notes

### Why subcommands

`argparse` subcommands (`blast`, `sw`, `stats`, `test`, `interactive`) follow the
pattern used by `git` and NCBI BLAST+. Each mode gets only the flags that apply to
it, so `--max-alignments` never appears under `sw` where it would be meaningless,
and `--help` stays readable instead of listing every flag for every mode.

### Why validate before importing

The search modules do work at import time. Validating first means a typo in a
filename or a pasted DNA sequence produces a one-line error in milliseconds,
rather than a traceback after the database has already been read. That is the
gatekeeper idea: catch bad input at the boundary, so the code behind it can assume
its inputs are sane.

### Why the bug tests assert bugs rather than fix them

The brief was to build on top of the course code without rewriting it. Asserting
the defect is present turns each bug into executable documentation. The fault is
recorded precisely, with a line reference, and the moment anyone repairs it the
suite says so. It is the difference between a comment claiming a bug exists and a
test proving it.

---

## Licence and attribution

The Blast101 teaching codebase is course material for *Bioinformatics Algorithms*
at the University of Edinburgh, authored by Simon Tomlinson (March 2026), and is
included here for context. It is not licensed for redistribution by me. If you
intend to publish this repository publicly, confirm with the course organiser that
redistributing the course code is acceptable, or replace those files with a
download step.

The CLI (`blast101_cli.py`), test suite (`test_blast101.py`), and analysis
(`part3_extra_questions.py`) are my own work.

`uniprot_bit2.fasta` is derived from UniProt/SwissProt, distributed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

### References

- Altschul, S.F. et al. (1990) *Basic local alignment search tool.* J Mol Biol 215(3):403-410
- Smith, T.F. & Waterman, M.S. (1981) *Identification of common molecular subsequences.* J Mol Biol 147(1):195-197
- Henikoff, S. & Henikoff, J.G. (1992) *Amino acid substitution matrices from protein blocks.* PNAS 89(22):10915-10919
- [NCBI BLAST statistics tutorial](https://www.ncbi.nlm.nih.gov/BLAST/tutorial/Altschul-1.html)
