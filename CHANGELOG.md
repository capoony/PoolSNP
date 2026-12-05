# Changelog

## 1.1.0 (unreleased)

Development version. The changes below cover the GitHub issues reviewed for
PoolSNP v1.1 (section 10 of `prompts/1_1.txt`). Issues were not closed on GitHub
and nothing was published; closing them is left to the maintainer.

### GitHub issue resolutions

- **#7 Error executing max-cov.py script.** An absolute maximum coverage given as a
  whole number (for example `max-cov=10`) failed with `TypeError: can't multiply
  sequence by non-int of type 'float'`. An absolute threshold is now parsed as a
  whole number (`parse_absolute_threshold` in `scripts/maxcov.py`). Regression
  tests: `tests/test_maxcov.py` and `tests/test_github_issues.py`.

- **#12 Wrong `parallel` on Ubuntu by default.** The pipeline no longer calls
  GNU parallel, so the dependency is removed. The shell script runs one Python
  driver (`scripts/PoolSnp.py`) with `jobs=` worker processes. The pipeline runs
  with `parallel` absent from `PATH` (regression test
  `test_issue12_pipeline_does_not_need_gnu_parallel`). The shell tests no longer
  skip when `parallel` is missing.

- **#13 Chromosome names with more than two characters.** The reported reading of
  `substr($1,2)` is incorrect: it removes the leading `>` and does not limit the
  name to two characters. The shell script no longer builds file names from contig
  names, and no per-contig intermediate files are created. Contig names of any
  length are supported (regression tests in `tests/test_github_issues.py`).

- **#14 Malformed `test.mpileup`.** Line 3 of `TestData/test.mpileup` (contig `X`,
  position 13) had a depth that did not match its bases and qualities. The data is
  corrected, and the MPILEUP parser now rejects inconsistent lengths with the contig,
  position and library in the error message (regression tests in
  `tests/test_mpileup.py`, `tests/test_consumers.py` and `tests/test_github_issues.py`).

- **#15 Unclear details of max-cov.py.** The old percentile checked the cumulative
  count before adding the current depth, so it returned one depth too high at bin
  boundaries. For coverage 5, 5, 5, 9 at cutoff 0.5 it returned 9; the nearest-rank
  rule returns 5. The default is now nearest-rank. The old behaviour is available
  as `legacy-percentile=1` for reproducing PoolSNP v1.05 output. Regression tests in
  `tests/test_maxcov.py`, `tests/test_calling_modes.py` and `tests/test_github_issues.py`.

- **#16 Minimum coverage parameter.** `min-cov` is applied to each library
  separately, not to the sum of all libraries. The README said "across all
  libraries", which was wrong and is corrected. The threshold is a lower limit: a
  library with exactly `min-cov` reads passes. Regression tests in
  `tests/test_github_issues.py`.

### Other changes in 1.1.0 development

- Streaming maximum-coverage calculation (`scripts/maxcov.py`).
- Shared MPILEUP parser (`scripts/mpileup.py`).
- Corrected SNP calling, with `calling-mode=legacy` for v1.05 comparison.
- Two-pass workflow and combined bad-site output.
- Parallel processing without GNU parallel (`--jobs`).
- VCF output: `vcf-format=legacy` (default) or `standard` (AD:DP:AF).
- BGZF compression for the VCF, bad-site and sync outputs.
- Optional unfiltered allele counts (`write-sync=1`, `--sync-out`).
- Command-line interface: `--version` and `--help`; unknown options are rejected (exit 11) instead of
  being ignored; `all-sites=` is accepted as an alias of `allsites=`; numeric and range checks run before
  any output is written (exit 6); `max-cov=0` is rejected by the shell (exit 4).
- Relative `output=`, `mpileup=` and `reference=` paths are resolved from the calling directory.
- A lock directory (`PREFIX.lock`) prevents two runs from writing the same output prefix (exit 12).
- Strict shell mode (`set -euo pipefail`); every option is initialised before use.
- Failed runs leave no final output and no empty output directory.
- Quality-control report `PREFIX_qc.tsv`, written only when the run succeeds (section 12 of the specification).
- Parser fast path for plain MPILEUP columns. Output is identical (checked against the general loop on all
  benchmark library-positions and on random columns); about 2.3 times faster in the parser and about 1.6 times
  faster for the whole pipeline on the benchmark dataset.
- Test suite: 343 tests (plus one skipped without bcftools). New: outlier and REF/ALT tests, population-specific
  allele tests, a SAMtools end-to-end test, tabix indexing, a 1/2/4/8-CPU invariance test with an independent
  anchor, a benchmark generator test, a benchmark runner test, and scientific-comparison tests.
- `pytest.ini` added.
- Benchmarks (`benchmarks/`): a seeded synthetic MPILEUP generator with truth output, a `/usr/bin/time -v` wrapper,
  and a runner that writes one TSV row per run. Results are in `benchmarks/results.tsv`.
- Scientific comparison (`benchmarks/scientific/`): set and truth metrics against the original on a simulated dataset.
- Documentation: README rewritten (all section 16 topics), `docs/ALGORITHM.md`, `docs/MIGRATION.md`,
  `docs/BENCHMARKS.md`.

### Known gaps in 1.1.0

- Duplicate names in `names=` are accepted (the specification asks for them to be rejected).
- A stale lock after a killed run must be removed by hand.
- Benchmarks: medium and large datasets, sample-size and chunk-size sweeps, and pigz against gzip are not measured.
  The 5–10 times runtime target is not demonstrated.
- bcftools and pysam compatibility are not tested (not installed).
- Coverage percentage is not measured.
- The continuous-integration workflow (section 17) is not yet written.
