# PoolSNP

## Heuristic SNP caller for pooled sequencing data

PoolSNP 1.1 calls SNPs from pooled-sequencing MPILEUP files. Version 1.1 changes the calling
logic in ways that can change which sites are reported. The differences are described in
[Scientific differences](#scientific-differences-from-previous-poolsnp-versions) and in
[docs/MIGRATION.md](docs/MIGRATION.md). The legacy behaviour is still available.

## Contents

- [Requirements and installation](#requirements-and-installation)
- [Quick start](#quick-start)
- [Input format](#input-format)
- [Command-line arguments](#command-line-arguments)
- [Existing command-line compatibility](#existing-command-line-compatibility)
- [Corrected SNP-calling algorithm](#corrected-snp-calling-algorithm)
- [Maximum coverage calculation](#maximum-coverage-calculation)
- [Coverage definitions](#coverage-definitions)
- [Missing-data handling](#missing-data-handling)
- [Legacy compatibility](#legacy-compatibility)
- [Output files and VCF fields](#output-files-and-vcf-fields)
- [Optional sync output](#optional-sync-output)
- [Parallelization](#parallelization)
- [Recommended settings](#recommended-settings)
- [Quality-control report](#quality-control-report)
- [Troubleshooting](#troubleshooting)
- [Performance benchmarks](#performance-benchmarks)
- [Scientific differences from previous PoolSNP versions](#scientific-differences-from-previous-poolsnp-versions)
- [Documentation](#documentation)
- [Authors, citation and license](#authors-citation-and-license)

## Requirements and installation

**Requirements**

- Python 3 (standard library only; developed and tested with Python 3.12)
- bash (the shell script uses bash syntax)
- `bgzip` and `tabix` from [htslib](https://www.htslib.org/) on `PATH` for the compressed outputs
- Optional: `pigz` (faster decompression of gzip input), `samtools` (building a reference index
  and the SAMtools-based tests), `/usr/bin/time` (benchmarks only)

GNU parallel is **not** required. PoolSNP 1.0.5 needed it; version 1.1 runs its own worker processes.

**Installation**

PoolSNP can be installed with conda from bioconda:
https://bioconda.github.io/recipes/poolsnp/README.html#package-poolsnp

To run from a checkout, keep the `scripts/` directory next to `PoolSNP.sh`:

```bash
git clone https://github.com/capoony/PoolSNP.git
cd PoolSNP
bash PoolSNP.sh --version     # prints PoolSNP 1.1.0
bash PoolSNP.sh --help        # lists every option
```

**Testing**

```bash
python -m pytest -v
```

The tests that need `samtools`, `tabix` or `bcftools` are skipped with a stated reason when the
tool is missing. Use `-rs` to list them.

## Quick start

A four-library example with recommended-style settings:

```bash
bash PoolSNP.sh \
  mpileup=input.mpileup.gz \
  reference=reference.fasta.gz \
  names=Sample1,Sample2,Sample3,Sample4 \
  max-cov=0.98 \
  min-cov=10 \
  min-count=10 \
  min-freq=0.01 \
  miss-frac=0.2 \
  jobs=8 \
  badsites=1 \
  allsites=0 \
  output=output-file
```

This writes `output-file.vcf.gz`, `output-file_BS.txt.gz` (bad sites) and
`output-file_qc.tsv` (quality-control report), plus the coverage file `output-file-cov-0.98.txt`.
The coverage file is kept on purpose: pass it back as `max-cov=output-file-cov-0.98.txt` to
skip the coverage calculation on a later run.

## Input format

**MPILEUP.** A SAMtools MPILEUP file (`samtools mpileup` output), plain text or gzip, with one
line per position. Each line has, in order: contig, position (1-based), reference base, then a
DEPTH, BASES and QUALITY triplet for each library. Reading from stdin is not supported by the
shell script (`mpileup=-` is rejected as a missing file).

- The number of triplets must equal the number of entries in `names=`.
- DEPTH must equal the number of observations in the BASES column. A mismatch, a quality string
  of the wrong length, or an unexpected character stops the run with exit status 7 and writes no
  final output. The error names the contig, position and library.
- Zero coverage is `0`, `*` (or an empty string) in the other two columns.
- Read-start (`^X`), read-end (`$`), insertion (`+N...`) and deletion (`-N...`) markers are
  supported, as are reference-skip (`<`, `>`) and deletion placeholders (`*`, `#`).

**Reference.** A FASTA file, plain or gzip. FASTA headers should not contain special characters
(`/ \ | , :`), because they are read as contig names and matched against the MPILEUP. If a
`.fai` index is missing and `samtools` is installed, PoolSNP creates it. Without an index the
VCF header has no contig lines, and a warning is printed.

**Library names.** `names=` is a comma-separated list, one name per library, in the same order as
the triplets in the MPILEUP. Duplicate names are **not currently rejected** (`names=S1,S1` runs);
this is a known gap, listed under [Troubleshooting](#troubleshooting). Use distinct names.

**Contig names.** Contig names in the MPILEUP should match those in the reference. A contig that
has no maximum-coverage threshold is not reported (unless `write-sync=1`).


# PoolSNP

## Heuristic SNP caller for pooled sequencing data

### Requirements

-   Python 3 (standard library only)
-   bgzip and tabix from [htslib](https://www.htslib.org/) for the compressed outputs

### Installation

see also https://bioconda.github.io/recipes/poolsnp/README.html#package-poolsnp for installation with CONDA

### Description

PoolSNP is a heuristic SNP caller, which uses an MPILEUP file and a reference genome in FASTA format as inputs. NOTE, that the FASTA headers may NOT contain any special characters, such as "/\|,:", or else they will be ignored. Heuristic parameters to be passed to the shell script are:

-   **Minimum coverage** is applied to each sequencing library separately, not to the sum of all libraries; e.g. _min-cov=10_ marks a library as missing when its own coverage is below 10, so ten libraries with two reads each all fail (see _miss-frac_ below for how many missing libraries a site can tolerate)

-   **Maximum coverage** is calculated for every library and chromosomal arm as the percentile of a coverage distribution; e.g. _max-cov=0.98_ will only consider positions within the 98% coverage percentile for a given sample and chromosomal arm; This cutoff can either be newly calculated by providing the threshold percentile or by providing the full path to a max-coverage file. This needs to be tab-delimited with two columns, where the first contains the chromosome name and the second a comma-separated list of coverage-thresholds corresponding in length to the number of samples in the mpileup file. For example, if a max-cov threshold of 100 and 200 should be set for the first three and the last two samples in the mpileup file for chromosome 2L, a typical line in the max-cov file should look like this: _2L 100,100,100,200,200_

-   **Minimum allele count** of a minor allele across all libraries combined; e.g. _min-count=10_ will only consider a position as polymorphic if the cumulative count of a minor allele across all samples in the input mpileup is equal or larger than the threshold

-   **Minimum allele frequency** of a minor allele across all libraries combined; e.g. _min-freq=10_ will only consider a position as polymorphic if the relative frequency of a minor allele calculated from cummulative counts across all samples in the input mpileup is equal or larger than the threshold

-   **Missing fraction**, is the maximum percentage of libraries that are allowed to NOT full-fill all above criteria; e.g. if _miss-frac=0.2_ is set, the script will report sites even if 20% of all samples (e.g. 2 out of 10) do not fulfill the coverage criteria

-   **All Sites**, if all sites should be reported irrespective of whether they are polymorphic or not, you can set the parameter allsites=1. Note, that this will disable the miss-frac parameter

PoolSNP creates multiple output files:

-   A gzipped **VCF file** (v.4.2) containing  allele counts and frequencies for every position and library
-   A **Max-coverage file** containing the maximum coverage thresholds for all chromosomal arms and libraries in the mpileup file (separated by a column)
-   Optionally a **Bad-sites file** (by setting the parameter BS=1), which contains a list of (variable and invariable) sites that did not pass the SNP calling criteria. This file can be used to weight windows for the calculation of population genetic estimators with [PoolGEN_var](https://github.com/capoony/DrosEU_pipeline#d-calculation-of-unbiased-population-genetics-estimators-tajimas-pi-wattersons-theta-and-tajimas-d)

PoolSNP is a shell script that runs its Python driver with multiple worker processes (`jobs=`). GNU parallel is not required. Parameters need to be passed to the shell script and all necessary steps will be processed serially (or in parallel, whenever possible). Note, that in order to work properly, the folder _/scripts_ needs to be placed in the same directory as the shell script. The three python scripts being part of the PoolSNP pipeline require python3 and can also be used as standalone scripts. To obtain additional information, please see the documentation within each of these scripts by typing:

```bash
python3 script.py -h
```

PoolSNP has been tested on Mac OSX (10.11) and Linux Ubuntu (16.10). The shell script only works with a BASH shell and requires Python 3 and bgzip/tabix to be in PATH.

To get more help on the different parameters, execute the shell script without parameters

### A typical command-line for an mpileup file with four samples looks like this:

```bash
bash PoolSNP.sh   \
mpileup=input.mpileup.gz \
reference=reference.fasta.gz \
names=Sample1,Sample2,Sample3,Sample4 \
max-cov=0.98 \
min-cov=10 \
min-count=10 \
min-freq=0.01 \
miss-frac=0.2 \
jobs=22 \
badsites=1 \
allsites=0 \
output=output-file
```
## Command-line arguments

All arguments are `key=value`. Unknown keys are rejected with exit status 11.

| Argument | Default | Meaning |
|---|---|---|
| `mpileup=FILE` | required | MPILEUP input (plain or gzip) |
| `reference=FILE` | required | reference FASTA (plain or gzip) |
| `names=A,B,...` | required | library names, in MPILEUP order |
| `output=PREFIX` | required | output prefix (relative paths are resolved from the calling directory) |
| `max-cov=VALUE` | required | a percentile in (0,1], a whole number ≥ 1 (absolute threshold), or a threshold file |
| `min-cov=INT` | 10 | minimum coverage per library (zero depth always counts as missing) |
| `min-count=INT` | 20 | minimum count of a non-reference allele across all libraries |
| `min-freq=FLOAT` | 0.01 | minimum frequency of a non-reference allele across all libraries |
| `miss-frac=FLOAT` | 0.1 | maximum fraction of missing libraries a site may have |
| `base-quality=INT` | 15 | minimum base quality for an observation to count |
| `jobs=INT` | 1 | worker processes (output does not depend on this) |
| `allsites=0\|1` | 0 | report non-polymorphic sites too (`all-sites=` is an alias) |
| `badsites=0\|1` | 1 | write the bad-sites file (`BS=` is an alias) |
| `write-sync=0\|1` | 0 | also write the unfiltered allele-count file |
| `calling-mode=corrected\|legacy` | corrected | see [Corrected SNP-calling algorithm](#corrected-snp-calling-algorithm) |
| `coverage-mode=raw\|hq` | raw | see [Coverage definitions](#coverage-definitions) |
| `legacy-percentile=0\|1` | 0 | reproduce the v1.05 percentile (see [Legacy compatibility](#legacy-compatibility)) |
| `vcf-format=legacy\|standard` | legacy | VCF sample fields (see [Output files and VCF fields](#output-files-and-vcf-fields)) |

`--help` and `--version` print the usage and the version (1.1.0) and exit.

The defaults above are the shell's own defaults. Set every threshold explicitly in a published
analysis rather than relying on them.

## Existing command-line compatibility

Every option of PoolSNP 1.0.5 is still accepted with the same meaning, so existing invocations
keep working. Three things differ, and each is deliberate:

- **Parallelism.** `jobs=` now uses PoolSNP's own worker processes. GNU parallel is no longer
  called, so a system without it works.
- **Unknown options are rejected** (exit 11). Earlier versions silently ignored a misspelt option,
  so a misspelt `min-cov` made the run use the default threshold.
- **Some outputs differ** (for example the VCF header and the sample-field layout), and the
  calling defaults differ. Use `calling-mode=legacy legacy-percentile=1` for the 1.0.5 results;
  see [docs/MIGRATION.md](docs/MIGRATION.md).

## Corrected SNP-calling algorithm

The corrected algorithm (`calling-mode=corrected`, the default) makes one decision order per
position. The steps below are the implemented order in `scripts/snpcalling.py`.

1. Parse every library's bases and qualities with the shared parser. Only observations at or
   above `base-quality` count.
2. Compute each library's coverage with the chosen coverage definition (`raw` or `hq`).
3. Mark a library **missing** when its coverage is below `min-cov`, above its maximum coverage
   threshold, or when its raw depth is zero. A missing library contributes no alleles to discovery.
4. Compute the **missing fraction** over all libraries. If it is above `miss-frac`, the site is not
   reported (unless `allsites=1`).
5. Add the allele counts of the valid libraries only.
6. Apply the global filters with a **fixed denominator** computed once, before any filter is
   applied: an allele passes when its count is at least `min-count` and its share of the total is at
   least `min-freq`. The result does not depend on the order of the alleles.
7. A site is **polymorphic** when a non-reference allele passes step 6. Non-polymorphic sites are not
   reported unless `allsites=1`.

A library with excessive coverage cannot make a site polymorphic on its own. The regression example
in the tests has three libraries with A=30 and one library with T=500; when the T library is above
its maximum threshold, the site is monomorphic (`test_issue_regression_high_coverage_library_does_not_make_site_polymorphic`).

`calling-mode=legacy` keeps the 1.0.5 order: all libraries are pooled first, the allele filter
removes alleles while recalculating the denominator (so the result depends on order), and coverage is
evaluated on the retained alleles. Use it only to reproduce older results.

## Maximum coverage calculation

`max-cov` sets the maximum coverage per library and per contig.

- **A percentile** (for example `0.98`) is computed in one streaming pass over the MPILEUP
  (`scripts/maxcov.py`). For every contig, one histogram of raw depths is kept per library. The
  threshold of a library is the **nearest-rank** quantile of that histogram: the smallest depth d such
  that at least the given fraction of positions have depth ≤ d. Zero-depth positions are counted.
- **An absolute threshold** (a whole number ≥ 1) is applied to every library and contig. The
  calculation is skipped.
- **A threshold file** (a path) is read as-is. It has one line per contig: the contig name, a tab, and
  one comma-separated threshold per library, in `names=` order.

Positions whose coverage equals the threshold are retained. The threshold file written by a percentile
run is named `PREFIX-cov-VALUE.txt` and can be reused.

## Coverage definitions

- **`coverage-mode=raw`** (default): the DEPTH column reported by SAMtools. It counts every read at the
  position, including reads with low base quality.
- **`coverage-mode=hq`**: canonical A/C/G/T observations with base quality at or above `base-quality`.
  Deletions, reference skips, N and low-quality bases are not counted.

Both modes use the same missing-data rules. Only the coverage value that is compared with the thresholds
changes. In corrected mode, coverage is decided **before** allele filtering, so the retained-allele depth
is never used to decide whether a library is missing.

## Missing-data handling

A **library is missing** at a position when any of these holds:

- its DEPTH is zero (a library with no reads at the position is always missing);
- its coverage (raw or hq, see [Coverage definitions](#coverage-definitions)) is below `min-cov`;
- its coverage is above the maximum-coverage threshold for that library and contig.

A missing library contributes **no alleles** to the allele counts used for discovery. Its data remain in the
VCF as a missing sample (`./.:.:.:.:.` in legacy format; a single `.` in standard format), so a missing library is
never written as a zero count.

The **missing fraction** of a position is the number of missing libraries divided by the number of libraries.

- With `allsites=0` (the default), a position is not reported when its missing fraction is **above** `miss-frac`.
  A fraction equal to `miss-frac` is still reported. Tested with four libraries: one missing library (fraction 0.25)
  is reported with `miss-frac=0.25` and dropped with `miss-frac=0.2`.
- With `allsites=1`, the missing-fraction filter is disabled: every position is written, and the missing
  libraries appear as missing samples.

The QC report counts the positions that fail the missing-data rule (`positions_failing_missing_data`) and the
missing fraction of each library (`missing_fraction`). The bad-sites file records, for each position, which libraries
failed the coverage rule.

**Legacy mode.** In `calling-mode=legacy` the coverage of a library is evaluated on its retained alleles after the
allele filter, which makes the missing status depend on that filter (see [Legacy compatibility](#legacy-compatibility)).

## Legacy compatibility

`calling-mode=legacy legacy-percentile=1` reproduces the PoolSNP 1.0.5 results. On the simulated
dataset in `benchmarks/scientific/`, this mode gives the original's VCF records exactly
(every shared record identical; checked at 1, 2, 4, 8 and 16 workers on the benchmark dataset).

`legacy-percentile=1` alone changes only the threshold: it uses the v1.05 quantile (which can give
a threshold one unit higher than nearest-rank). `calling-mode=legacy` alone changes the calling
order. Both are needed for an exact reproduction.

Known defects of the legacy modes (issues #14 and #15) are kept only so that old results can be
reproduced. Do not use them for new analyses.

## Output files and VCF fields

With `output=PREFIX`:

| File | Content |
|---|---|
| `PREFIX.vcf.gz` | BGZF-compressed VCF 4.2 (tabix-indexable) |
| `PREFIX_BS.txt.gz` | bad sites, when `badsites=1` |
| `PREFIX_sync.txt.gz` | unfiltered allele counts, when `write-sync=1` |
| `PREFIX_qc.tsv` | quality-control report (see below) |
| `PREFIX-cov-VALUE.txt` | maximum-coverage thresholds (kept for reuse) |

**Header.** The header records the run settings in `##PoolSNP_*` lines: calling mode, coverage mode,
percentile method, minimum coverage, the maximum coverage value as given (a percentile or an absolute
threshold), minimum count, minimum frequency, maximum missing fraction and base quality. The
**threshold values themselves** are in `PREFIX-cov-VALUE.txt` and in the QC report, not in the header.

**Site fields.** `CHROM`, `POS`, `ID` (`.`), `REF`, `ALT` (the non-reference alleles that passed the
global filters, in the order A, T, C, G; `.` when none), `QUAL` (`.`), `FILTER` (`.`), and `INFO`:

- `ADP`: average depth over the retained observations. In legacy format it divides by all libraries;
  in standard format it divides by the libraries that are not missing (see the note below).
- `NC`: number of libraries that are not called (empty after filtering).

**Sample fields, legacy (`vcf-format=legacy`, the default).** `GT:RD:AD:DP:FREQ` as in 1.0.5:
`GT` is a pseudo-genotype (`0/1`, `1/2`, …), `RD` the reference count, `AD` the alternative counts,
`DP` the total, and `FREQ` the alternative frequencies rounded to two decimals. A missing library is
`./.:.:.:.:.`. `AD` and `FREQ` hold one value per alternative allele the library carries, so their
number is `Number=.` in the header.

**Sample fields, standard (`vcf-format=standard`).** `AD:DP:AF`, with no genotype (a pool is not a
diploid individual):

- `AD` (`Number=R`): the reference count, then one count per ALT allele, with zeros kept.
- `DP` (`Number=1`): the sum of `AD` for the library.
- `AF` (`Number=A`): ALT count divided by `DP`, six decimals.
- A missing library is a single `.`, which is distinct from a valid library with zero counts
  (`0,0,0`).

A standard run has `ADP` as the mean over libraries that are not missing. The legacy `ADP` divides by
all libraries and is kept unchanged for compatibility. Use `scripts/check_vcf.py` to validate a VCF
against these declarations.

## Optional sync output

`write-sync=1` writes `PREFIX_sync.txt.gz`: one line per position, with the unfiltered allele counts of
every library in the PoPoolation2 sync layout, `A:T:C:G:N:DEL` (six values per library). It is written in
the same pass as the VCF, and it covers positions on contigs without a threshold, so it is not affected
by `max-cov`. Enabling it does not change the VCF.

## Parallelization

`jobs=N` runs N worker processes. The MPILEUP is read in chunks, the chunks are processed in parallel,
and their results are written in genomic order. The VCF, bad-site and sync outputs and the QC report
are **identical for any number of workers** (checked for 1, 2, 4, 8 and 16 on the benchmark dataset).

Speed does not improve beyond about four workers on a 20,000-position dataset; the per-chunk overhead of
the process pool outweighs the work at higher counts. Larger datasets have not been measured in this
release (see [Performance benchmarks](#performance-benchmarks)).

Memory: each worker holds one chunk of lines and its own counts. Peak RAM rises with `jobs`, from about
28 MB at one worker to about 52 MB at two or more on the benchmark dataset.

## Recommended settings

These are starting points, not validated defaults for every dataset. Choose thresholds from your own
coverage distribution and check the bad-sites and QC outputs.

- `max-cov=0.98` (or 0.95): excludes the highest-coverage positions, which are often repeats or
  collapsed regions. Lower values exclude more.
- `min-cov`: set it per library from the expected coverage; a library below it counts as missing.
- `min-count` and `min-freq`: the minimum evidence for a non-reference allele across all libraries.
  Single-read sequencing errors can pass `min-count` when they are summed over many libraries; raise
  `min-count` if the QC report or the bad-sites file shows many low-count sites.
- `miss-frac`: the fraction of libraries that may be missing. Lower values are stricter.
- `allsites=0` for SNP calls; `allsites=1` writes every position (no missing-fraction filter).
- `badsites=1` when you need the bad-sites file for window weighting.
- `jobs`: up to the number of physical cores you can use; see the benchmarks.

## Quality-control report

`PREFIX_qc.tsv` is a tab-separated file with the columns `section, metric, value, scope, note, library`.
The `scope` column says what each value refers to:

- `site`: one row per position. The outcome counts (`outcome_*`) are mutually exclusive: each position
  has exactly one outcome.
- `filter`: overlapping counts. One position can fail coverage, the missing-data rule and an allele
  filter at once, so these counts do **not** sum to the number of positions.
- `library`: values for one library (`missing_fraction`, `positions_missing`, `mean_raw_depth`, …). The
  denominator is the number of positions on contigs that have a threshold (`positions_evaluated`).
- `run`: parameters, software version and runtime.

`malformed_positions` is always 0 in a written report, because a malformed position stops the run and no
report is written.

The report counts are taken from the same decisions that write the VCF, so they agree with it. They do
not depend on `jobs`.

## Troubleshooting

| Symptom | Cause and fix |
|---|---|
| exit 1: `mpileup file not found` | the path is wrong. Reading from stdin (`mpileup=-`) is not supported. |
| exit 2: `output ... missing` | `output=` was not given. |
| exit 3: `names` or reference missing or empty | `names=` was not given, or the reference file does not exist or is empty. |
| exit 4: `max-cov must be ...` | `max-cov` is not a percentile in (0,1], a whole number ≥ 1, or an existing file. |
| exit 5: `maximum coverage calculation failed` | the MPILEUP is unreadable or malformed while thresholds were computed; the message above it names the cause. |
| exit 6: `... must be ...` | a value is out of range or not a number (for example `min-cov=abc`, `jobs=0`). |
| exit 7: `PoolSNP failed` | the SNP-calling pass stopped (malformed input). No final output is written; the message above names the contig, position and library. |
| exit 8 | `write-sync` is not 0 or 1, or the VCF header could not be written. |
| exit 9 | `bgzip` failed while writing an output (the partial outputs are removed). |
| exit 10: `bgzip is missing` | install htslib and put `bgzip` and `tabix` on `PATH`. |
| exit 11: `unknown option` | a misspelt option name. Check `--help`. |
| exit 12: `another PoolSNP run is writing to ...` | a run with the same `output=` is active, or a previous run was killed. The lock is the directory `PREFIX.lock`. Remove it only when no run is active. |
| the VCF has no records | check the contig names match the reference, and that the thresholds are not empty (`PREFIX-cov-VALUE.txt`). |

**Known gaps (not fixed in this release).** Duplicate names in `names=` are accepted. A stale lock after a
killed run must be removed by hand. The QC report times only the SNP-calling pass.

## Performance benchmarks

Benchmarks are in `benchmarks/` and are reproducible (see [docs/BENCHMARKS.md](docs/BENCHMARKS.md)).

On a synthetic dataset of 20,000 positions and 10 libraries (median of three runs, shared machine):

- 1.1 legacy mode is about three times faster than PoolSNP 1.0.5 at one worker (2.8 s against 8.6 s),
  with identical records.
- The corrected mode is about as fast as legacy mode (2.97 s at one worker).
- Speed stops improving beyond four workers on this size.
- A fast path in the parser makes the whole pipeline about 1.6 times faster than before that change, with
  identical output.

Medium and large datasets, chunk-size sweeps and the sample-size sweep (25 to 200 libraries) have **not**
been run. The 5–10 times target for maximum-coverage runtime on large datasets is **not demonstrated**.

## Scientific differences from previous PoolSNP versions

Version 1.1 changes which sites are reported, so results from 1.0.5 and 1.1 will not always agree. These
are methodological changes, not optimisations:

1. **Coverage is decided before allele filtering** (corrected mode). In 1.0.5 a library's coverage was
   measured on the alleles that survived filtering, which made the decision depend on the filter.
2. **The allele-frequency denominator is fixed** before filtering. In 1.0.5 it was recalculated while
   alleles were removed, so the result depended on order.
3. **The maximum-coverage percentile is nearest-rank** (issue #15). The 1.0.5 rule could return a threshold
   one unit different (on the test data, 9 instead of 5 for one contig).
4. **N and `>`/`<` are no longer alleles.** They are counted as observations for depth in raw mode, but never
   reported as alternative alleles.
5. **Raw depth is the default coverage** (`coverage-mode=raw`), the DEPTH value reported by SAMtools.

On a simulated dataset with planted variants (see `benchmarks/scientific/`), 1.1 reported 464 sites against
497 for 1.0.5. All 464 were also reported by 1.0.5. The 33 extra sites of 1.0.5 were unplanted, and the
corrected rule removes them because they are monomorphic after the global allele filter. Precision was 0.85
against 0.79, and sensitivity for detectable planted variants was 1.0 in both. This is one simulated dataset
with one error model; it does not show how the two versions compare on real data.

**Why datasets can give different calls under 1.1.** The corrected order can remove a site that 1.0.5
reported, because the allele that supports it does not pass the fixed-denominator filter, or because a
library is missing on the corrected basis. It can also report a site that 1.0.5 did not, because a
library's coverage is no longer decided after filtering. Neither kind of difference means the other version
is right. Compare the bad-sites and QC outputs of both runs to see which rule changed each call.

## Documentation

- [docs/ALGORITHM.md](docs/ALGORITHM.md): the calling algorithm, the maximum-coverage calculation and the
  coverage definitions, in more detail.
- [docs/MIGRATION.md](docs/MIGRATION.md): moving from 1.0.5, with the exact commands for legacy output.
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): the benchmark design, the measured results and what is not measured.
- [CHANGELOG.md](CHANGELOG.md): every change by version, with the GitHub issues it resolves.
- [DEVELOPMENT.md](DEVELOPMENT.md): the development record, stage by stage, with the verification of each change.

## Authors, citation and license

PoolSNP was written by Martin Kapun (`# Author: Martin Kapun` in the scripts). scripts/PoolSnp.py contains edits by Siyuan Feng. The original PoolSNP 1.0.5 script, its README and its licence are
preserved in the git history (commit 0197a5c).

**Citation.** Kapun, M., Barrón, M. G., Staubach, F., Obbard, D. J., Wiberg, R. A. W., Vieira, J., Goubert, C., Rota-Stabelli, O., Kankare, M., Bogaerts-Márquez, M., Haudry, A., Waidele, L., Kozeretska, I., Pasyukova, E. G., Loeschcke, V., Pascual, M., Vieira, C. P., Serga, S., Montchamp-Moreau, C., … González, J. (2020). Genomic Analysis of European Drosophila melanogaster Populations Reveals Longitudinal Structure, Continent-Wide Selection, and Previously Unknown DNA Viruses. Molecular Biology and Evolution, 37(9), 2661–2678. https://doi.org/10.1093/molbev/msaa120

**License.** Apache License, Version 2.0 (see `LICENSE`).
