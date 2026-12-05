# PoolSNP 1.1 algorithm

This document describes the calling algorithm, the maximum-coverage calculation and the coverage
definitions. The user-level summary is in the [README](../README.md). The source of truth is the code:
`scripts/snpcalling.py` (calling), `scripts/maxcov.py` (maximum coverage), `scripts/mpileup.py` (parsing),
`scripts/poolsnp_core.py` (per-position output).

## Input

One MPILEUP line per position. For each library the triplet DEPTH, BASES and QUALITY is parsed by
`mpileup.parse_library`. The parser handles reference matches (`.` `,`), canonical bases (`ACGT`, `acgt`),
ambiguous bases (`N`, `n`), deletion placeholders (`*` `#`), reference skips (`<` `>`), read-start markers
(`^` with its mapping-quality character), read-end markers (`$`), insertions and deletions (`+N...`, `-N...`).
An observation is kept for the allele counts only when its base quality is at or above `base-quality`.
A DEPTH that does not match the number of observations is an error.

## Coverage definitions

- **raw**: the DEPTH column reported by SAMtools (`raw_depth`). Every read at the position.
- **hq**: canonical A/C/G/T observations with base quality at or above the threshold (`hq_depth`).
  Ambiguous bases, deletions, reference skips and low-quality bases are excluded.

Coverage is used for two decisions only: whether a library is missing, and the maximum-coverage threshold.

## Maximum coverage

`maxcov.py` reads the MPILEUP once. For each contig it keeps one histogram of raw depths per library
(zero-depth positions included). When the contig ends, the threshold of each library is the **nearest-rank**
quantile of its histogram: for a cutoff `p` over `n` positions, the threshold is the value at rank
`ceil(p × n)` in the sorted depths. The computation uses exact fractions, so the rank does not suffer from
floating-point error.

The legacy v1.05 quantile (`--legacy-percentile`, `calling-mode`-independent) is kept for reproduction. It can
return a threshold one unit different from nearest-rank. Observed: on the test data for contig X, 9 (legacy)
against 5 (nearest-rank).

Absolute thresholds (whole numbers) and threshold files bypass the calculation.

## Corrected calling (default)

Per position, in this order (`snpcalling.call_corrected`):

1. Compute each library's coverage (raw or hq).
2. A library is **missing** if its raw depth is zero, or its coverage is below `min-cov` or above its maximum
   threshold. Missing libraries contribute no alleles to discovery.
3. The **missing fraction** is the number of missing libraries divided by all libraries. A site with a
   missing fraction above `miss-frac` is not reported (unless `allsites=1`).
4. The allele counts of the valid libraries are summed.
5. **Global filter with a fixed denominator.** The total depth is computed once, before any filter. An allele is
   kept when its count is at least `min-count` and its count divided by that total is at least `min-freq`. Because
   the denominator is fixed, the result does not depend on the order of the alleles or on which alleles were
   already removed.
6. The site is **polymorphic** when a non-reference allele is kept. Monomorphic sites are not reported unless
   `allsites=1`.

Because coverage is decided in step 2, before any allele is removed, a library's missing status cannot depend on
the alleles that the filter later keeps.

## Legacy calling (`calling-mode=legacy`)

Reproduces v1.05. All libraries are pooled first. The allele filter deletes an allele and then recalculates the
total before it tests the next one, so the result depends on the order of the alleles. Coverage is then
evaluated on the retained alleles of each library. Use it only to reproduce earlier results.

## Per-position output

`poolsnp_core.process_line` writes, for each position, a VCF record, a bad-site row and, when enabled, a sync row.
The bad-site row has one flag per library (1 when the library fails coverage). A position is written as a bad site
when its flags are mixed, or when every library fails.

## Verification

- Corrected calling is tested for order independence, the missing-fraction and count and frequency boundaries, and
  the issue regression (a library above its maximum coverage cannot make a site polymorphic): `tests/test_snpcalling.py`.
- The fast path of the parser is checked against the general loop on random and real columns:
  `tests/test_parser_fast_path.py`.
- Legacy mode reproduces the v1.05 records on the simulated dataset in `benchmarks/scientific/`.
