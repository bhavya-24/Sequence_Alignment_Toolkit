# Changelog

## [1.1.0] Post-submission fixes

Three defects in my own code (`blast101_cli.py`, `test_blast101.py`), found during
a review after the coursework was submitted and graded. The original course files
remain unmodified.

### Fixed

- **`test` mode crashed with `AttributeError`.** `blast101_cli.py` called
  `test_blast101.run_tests()`, but that function did not exist. `test_blast101.py`
  only had `unittest.main()` under a `__main__` guard. Both
  `python blast101_cli.py test` and interactive-menu option 3 raised
  `AttributeError: module 'test_blast101' has no attribute 'run_tests'`.

  Added `run_tests()`, which loads every test in the module, runs it, and prints a
  pass/fail/error/skip summary plus the specific assertion message for anything
  that did not pass. It returns a boolean so callers can set an exit code. Both
  entry points now share this one code path and exit non-zero on failure.

- **`stats --loops` was silently ignored.** The CLI set `random_loops` in memory,
  then imported `build_expect_scores`, which calls `programme_settings.read()` at
  module level. That re-read `settings.ini` from disk and discarded the override,
  so the simulation always ran with the file's value.

  `stats` now writes overrides to disk before the import and restores the original
  file in a `finally` block, the same pattern `blast` and `sw` already used. Also
  added a guard rejecting `--loops` below 1.

- **`stats --show-fit` did nothing.** `show_fit` is only read inside
  `calc_bit_and_evalues.build_fit()`, which `build_expect_scores` never calls, so
  the flag had no effect anywhere. `stats --show-fit` now invokes `build_fit()`
  explicitly after the simulation.

### Changed

- Corrected the `stats` subcommand help text, which described the mode as "Gumbel
  distribution fitting" when it only ran the random simulation.

### Added

- `README.md`, `requirements.txt`, `.gitignore`, and this changelog.
- `ORIGINAL_README.md`, preserving the course README for attribution.

### Known behaviour, not a bug

`--loops` only affects the actual trial loop when `update_settings = True` in
`settings.ini`. With it set to `False` (the default),
`build_expect_scores.run_trial()` returns after residue counting and never reaches
the loop. This is pre-existing course-code behaviour and was left alone.

---

## [1.0.0] Coursework submission

Initial version, as submitted and graded.

- `blast101_cli.py`: argparse CLI with `blast`, `sw`, `stats`, `test`, and
  `interactive` modes. Input validation for residue alphabet, DNA misuse, database
  format, gap sign, and BLOSUM matrix choice. Run-configuration summary.
  Write-then-restore settings override strategy.
- `test_blast101.py`: 32 tests across 9 classes covering Smith-Waterman scoring,
  BLOSUM lookups, word-dictionary neighbourhood expansion, FASTA parsing,
  E-value and bit-score statistics, CLI validation, integration, regression against
  lecture values, and detection of five defects in the original course code.
- `part3_extra_questions.py`: written analysis of non-standard residues, internal
  repeat structures, and database clustering, with reproducible supporting code.
