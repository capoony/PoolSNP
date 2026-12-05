# PoolSNP 1.1 development checklist

Branch: `development/v1.1` (created from `master`)
Baseline commit: `0197a5cbfcb14712a0a5523274b679ac352cbaba` (`master`, "Update README.md")
Status of the working tree at start: clean, except the untracked `prompts/` folder, which was left untouched.

Legend: `[x]` done, `[ ]` open

## Stage 1: Initial repository assessment (prompt section 2)

- [x] Inspect the repository structure (`PoolSNP.sh`, `scripts/max-cov.py`, `scripts/bad-sites.py`, `scripts/PoolSnp.py`, `TestData/`, `README.md`)
- [x] Read all Python and shell scripts
- [x] Review README and test dataset
- [x] Review GitHub issues #7, #12, #13, #14, #15, #16
- [x] Establish the current SNP-calling behaviour (see findings below)
- [x] Identify dependencies between scripts and intermediate files
- [x] Record Git commit and repository status
- [x] Preserve existing uncommitted user changes (none tracked; `prompts/` left untouched)
- [x] Create development branch `development/v1.1`
- [x] Run the existing test dataset and keep the outputs as regression reference (`TestResult/baseline_v1.05/`, ignored by Git)
- [x] Keep an unmodified copy of the original sources for comparison (`TestResult/original_src/`, ignored by Git)
- [x] Create this checklist

## Verified findings (Stage 1)

Each finding was checked against the source code or by running the original code.

| ID | Finding | Verification | Status |
|----|---------|--------------|--------|
| F1 | `max-cov.py` crashes for absolute thresholds: `[int(cutoff)] * libl` with `libl` a float (`len/3 - 1`). Issue #7. | Running the original with `--cutoff 10` and `10.0` gives `TypeError: can't multiply sequence by non-int of type 'float'`. | Confirmed |
| F2 | Empirical percentile is wrong. `max-cov.py` checks the cumulative count before adding the current bin. Issue #15. | Coverage values `5,5,5,9` with cutoff 0.5: the nearest-rank quantile is 5, but the original returns 9 for contig X. | Confirmed |
| F3 | The shell script's argument parser ignores `all-sites=` and `BS=`, the names used in `TestData/test.sh`. It only recognises `allsites=` and `badsites=`. | `case` matching in `PoolSNP.sh` and the bash trace show these arguments are unmatched. | Confirmed |
| F4 | `AS` is not reset when the environment already defines it. In this environment `AS` was inherited, the `[ -z "$AS" ]` default did not apply, and `--allsites` received a path, so all sites were reported. The baseline VCF therefore contains 7 records, while the same run with `AS` unset gives 3. | `bash -x` trace; rerun with `env -u AS` gives 3 records. | Confirmed (environment-dependent) |
| F5 | Dependency check for GNU parallel only tests that a `parallel` binary exists. Issue #12. The installed binary here is GNU parallel 20211222, so the issue is not reproduced in this environment. | `parallel --version` reports GNU parallel. Code inspection confirms there is no version check. | Confirmed in code, not reproduced here |
| F6 | Contig names are derived with `substr($1,2)`, which removes the leading `>` only. The awk call does not limit the name to 2 characters. Issue #13 describes a misreading of this. | Code inspection of `PoolSNP.sh` (the `grep '^>' | awk` lines). | Confirmed as a misreading. Hardcoded temp file names remain a problem. |
| F7 | `TestData/test.mpileup` line 3 (`X 13 T`) is malformed for library 1: depth 5 but only 4 non-indel base characters for 5 quality characters. Issue #14. | Python check of depth, base string and quality string lengths. | Confirmed |
| F8 | README says `min-cov` applies "across all libraries". The code (`PoolSnp.py`, `DP < minimumcov` per library) applies it per library. Issue #16. | Code inspection. | Confirmed (documentation error; the code is per library) |
| F9 | `PoolSnp.py` writes allele frequencies rounded to two decimals, and the header declares `Number=1` for AD/FREQ, which does not match the multi-allelic records. | Baseline VCF contents (for example the sample field `FREQ` value `0.5,0.5` and `AD` value `10,10` at `Y 13`). | Confirmed. Scheduled for the VCF stage. |
| F10 | The max-coverage step and the SNP-calling step each read the full MPILEUP. The MPILEUP is split into per-contig gzip files first. | Code inspection of `PoolSNP.sh` (lines 178-233). | Confirmed. Scheduled for the streaming max-coverage stage. |

## Baseline (original v1.05 behaviour)

Command used on the original `master` code, with the parameters from `TestData/test.sh` plus `BS=1 all-sites=1`:

```bash
bash PoolSNP.sh mpileup=TestData/test.mpileup reference=TestData/test.fa \
  names=Sample1,Sample2 max-cov=0.7 min-cov=4 min-count=4 min-freq=0.01 \
  miss-frac=0.5 jobs=4 BS=1 all-sites=1 output=TestResult/baseline_v1.05/test
```

Result: 7 VCF records (this includes the monomorphic sites, because of F3 and F4) and the bad-sites file `test_BS.txt.gz`. With `AS` unset and `allsites=0`, the original code reports 3 records.

## Known Stage 1 limitations

- Only the small `TestData` dataset is available locally. No larger or realistic regression set exists yet.
- `bcftools` and `pysam` are not installed. VCF validation is therefore not yet possible. `samtools 1.25` and `tabix` are available.
- `TestData/test.sh` runs `mkdir TestResult/`, which fails if the directory already exists.
- Baseline timing on the test dataset is not meaningful for performance comparisons (0.79 s wall-clock).

## Stage checklist (from the prompt)

- [x] Stage 1: Initial repository assessment (section 2)
- [x] Stage 2: Streaming maximum coverage algorithm (sections 3.1-3.5)

## Stage 2 results

Implemented: `scripts/maxcov.py` (one streaming pass, per-contig per-library histograms, exact nearest-rank quantile with `Fraction`, validation, plain/gzip/BGZF/stdin input, optional `--decompressor`). `max-cov.py` was removed. `PoolSNP.sh` no longer splits the MPILEUP, no longer uses GNU parallel for this step, and skips the calculation for absolute thresholds. `PoolSnp.py` and `bad-sites.py` accept an absolute threshold directly.

Tests: `python3 -m pytest -v` in `tests/` gives 80 passed (`tests/test_maxcov.py`).

Measured (30,000 positions x 10 libraries x 3 contigs, synthetic, `/tmp`): original split + `max-cov.py` 1.82 s; new streaming pass 0.17 s (plain), 0.17 s (pigz -p 4), 0.24 s (Python gzip). Single run, small input: treat as indicative only.

Behaviour changes (scientific): issue #15 fix lowers the threshold for contig X from 9 to 5 on `TestData`, so position X:14 (depth 9) is no longer called in the corrected percentile output. Positions with depth equal to the threshold are retained.

Still open in this stage: the Python gzip vs pigz benchmark is a single small run, not a formal benchmark (Stage 13).
- [x] Stage 3: Shared MPILEUP parser (section 4)

## Stage 3 results

Implemented: `scripts/mpileup.py`. One shared character-by-character parser (`parse_library`) returns, per library and position: `raw_depth`, `counts` (high-quality A/C/G/T, reference matches resolved to REF), `other` (high-quality N, and reference matches when REF is not A/C/G/T), `deletions` (`*` and `#`), `refskip` (`<` and `>`), `lowq`, and `hq_depth` (= sum of `counts`, i.e. HQ_DP in prompt section 5.3). Errors raise `MpileupError` naming contig, position and library.

Both `PoolSnp.py` and `bad-sites.py` now use this parser. Their duplicate indel, read-marker and quality code was removed. The `re` import was removed from both scripts. Allele-frequency logic and VCF output code are unchanged.

Validated against real SAMtools output: `tests/data/synthetic_mpileup.txt` is generated by `samtools mpileup -a -Q0 -q0 -B` from `tests/data/synthetic_reads.sam` and covers indels (single and multi-digit), read start/end markers, reverse-strand `#` placeholders, reference skips, N, zero-coverage positions, and low-quality bases.

Tests: `python3 -m pytest -q tests/` gives 120 passed (`test_maxcov.py` 80, `test_mpileup.py` 37, `test_consumers.py` 3).

### Behaviour changes (methodological, not optimisations)

Verified against the legacy code (`/tmp` checks, same counting logic as the original `PoolSnp.py`):

1. **N is no longer an allele.** Legacy counted `N` as an allele named `N`. It is now excluded from allele counts and from HQ_DP.
2. **Reference skips (`<`, `>`) are no longer alleles.** Legacy counted `>` as an allele named `>`.
3. **Reverse-strand deletion placeholder `#` is no longer an allele.** Legacy counted `#` as an allele named `#`. It is now counted as a deletion.
4. **Malformed positions now fail the run** with the contig, position and library (Issue #14). Legacy processed the line without error.
5. **HQ_DP** used by `bad-sites.py` is now the canonical A/C/G/T high-quality count. Legacy coverage included `N` and `>` in the filtered string.

Checked and found to give the same result in the cases tested (not claimed as fixes): repeated identical indels at one position, and a low-quality base following an insertion. An earlier note in this document claimed quality misalignment in the legacy code. The tested example did not show it, so that claim is withdrawn; the shared parser still pairs each observation with its own quality character by construction.

### Data correction (Issue #14)

`TestData/test.mpileup` line 3 (`X 13`) had DEPTH 5 for library 1 but only four bases (`TTTT`) and five quality characters. The depth was corrected to 4 (`X 13 T 4 TTTT BBBB 5 TTGGG BBBBB`). Only that one line changed; see `git diff TestData/test.mpileup`. The original file is in git history.

### Verification on TestData

- `PoolSnp.py`: new vs original (same corrected input and coverage file, `--allsites 1`). Records are identical except X:14, where the original called depth 9 against a threshold of 9 and the corrected Stage 2 threshold is 5. This is the Issue #15 percentile effect, not a parser effect.
- `bad-sites.py`: new vs original on the same input: identical output.

### Limitations

- The regression set is still only the small `TestData`. The `N` and `>` changes are not exercised on a realistic dataset.
- `bad-sites.py` output is identical on `TestData` because none of its positions contain `N` or `>`. That agreement says little about the changed behaviour; the synthetic fixture tests cover it.
- Benchmarks of the parser are not part of this stage (Stage 13).
- [x] Stage 4: Corrected SNP-calling algorithm and calling modes (section 5)

## Stage 4 results

Implemented: `scripts/snpcalling.py`, wired into `PoolSnp.py`, `bad-sites.py`, `maxcov.py` and `PoolSNP.sh`.

Options (`PoolSNP.sh`, and the matching Python flags):
- `calling-mode=corrected|legacy` (default `corrected`); passed to `PoolSnp.py` as `--calling-mode`.
- `coverage-mode=raw|hq` (default `raw`); passed to `PoolSnp.py` and `bad-sites.py` as `--coverage-mode`. Both scripts use the same definition.
- `legacy-percentile=0|1` (default `0`); passed to `maxcov.py` as `--legacy-percentile`. It reproduces the v1.05 check-before-add percentile (issue #15) and is for comparison only.
- Invalid values exit with status 6.

The VCF header records `CallingMode`, `CoverageMode` and `PercentileMethod`, and `##Source` is `PoolSnp-1.1.0`.

### Corrected mode (section 5.2 steps 1–10)

Library coverage (raw or hq) is compared with the min/max thresholds first. Libraries failing the test, and libraries with zero raw depth, are marked missing and contribute no alleles. Allele counts are summed over the valid libraries and filtered with a denominator fixed before filtering. Polymorphism is decided on the global alleles. RETAINED_DP is never used for library inclusion.

### Legacy mode

Pools all libraries, applies the order-dependent v1.05 filter (`filter_alleles_legacy`), then tests coverage on retained-allele depth, as v1.05 did.

### Verification

- **Tests:** `python3 -m pytest -q tests/` gives 157 passed. New files: `tests/test_snpcalling.py` (29 tests) and `tests/test_calling_modes.py`.
- **Order independence:** the corrected filter gives the same result for every insertion order (permutation tests). The legacy filter is shown to be order dependent on `{A:2, C:3, G:5, T:1}` at min count 2, min freq 0.2. The order dependence is therefore demonstrated, not assumed.
- **Issue example (section 10):** library 4 (`T=500`) above the maximum coverage is missing, and the site is not polymorphic.
- **Legacy reproduction:** through the full shell pipeline, `calling-mode=legacy legacy-percentile=1` gives VCF data rows byte-identical to the original v1.05 `PoolSnp.py` output on the same input.
- **Corrected default vs original (TestData):** the differences at X:3 (sample 2), X:13 and X:14 come from which libraries count as valid for discovery and genotyping. They are methodological effects of the corrected coverage rule, not VCF formatting:
  - X:3 sample 2 is `1/1:0:3:3:1.0` in corrected mode instead of missing. Its raw depth 5 passes min-cov 4 under raw mode, and its three high-quality G observations are counted. Legacy classed it as missing because it re-tested the retained-allele depth.
  - X:13 sample 2 is `0/0:2:0:2:0.0` instead of missing for the same reason.
  - X:14 is no longer called. Its threshold drops from 9 to 5 (issue #15, Stage 2), so both libraries (depth 9) are missing.
- **raw vs hq:** a library with raw depth 12 and high-quality depth 6 passes raw min-cov 10 and is missing under hq, as the test asserts.

### Behaviour changes (methodological)

1. Library coverage is decided before allele filtering (corrected mode). The legacy circularity (RETAINED_DP filtering) is removed.
2. The global allele filter has a fixed denominator and no order dependence.
3. `hq` coverage mode is available; `raw` is the default.
4. The percentile default is nearest-rank (Stage 2); the legacy percentile is opt-in.

### Limitations

- Corrected-mode output on TestData differs from v1.05 at X:3, X:13 and X:14. These differences are expected, but TestData is a single small dataset, so they are not a validation of the corrected method.
- `bad-sites.py` has no `--calling-mode` option. It always uses the corrected library-coverage rule (`library_missing`) with the chosen `--coverage-mode`. So in `calling-mode=legacy` the bad-sites file still uses the corrected rule, and it does not reproduce v1.05 bad-site output in legacy mode. This should be stated in the migration documentation (Stage 15).
- Sync output, VCF field definitions (AD/AF/Number) and the `ALT`/`AD` cardinality rules are not changed here; they belong to Stages 7 and 8.
- The corrected results should be compared with the original on a realistic dataset before publication (Stage 14).
- [x] Stage 5: Two-pass workflow and combined bad-site output (section 6)

## Stage 5 results

### Workflow

- Pass 1 (only when a percentile is requested): `scripts/maxcov.py`, one streaming pass.
- Pass 2: one `PoolSnp.py` run per chunk writes the VCF body and, when `BS=1`, its bad-site rows (`--bad-sites`). The separate `bad-sites.py` pass is no longer called by `PoolSNP.sh`. Each chunk writes its bad-site rows to `$out/temp/bs.{#}`; the files are concatenated in chunk order into `$out_BS.txt.gz`.
- An absolute `max-cov` integer or a coverage file needs no pass 1, so only one MPILEUP pass runs.

The bad-site row rule is in `snpcalling.bad_site_row`: a position is reported when its per-library flags are mixed, or when every library fails. This is the rule of `bad-sites.py` in v1.05.

### Verification

- Combined pass in `hq` mode with legacy calling reproduces the v1.05 bad-site baseline byte for byte (`X 3 01`, `Y 5 11`) and the v1.05 VCF body.
- Gzip and plain input give identical VCF and bad-site output.
- Chunked output: concatenating per-chunk bad-site files in chunk order equals one run over the whole file (tests).
- Tests: `python3 -m pytest -q tests/` gives 172 passed (`test_bad_sites.py` 9, `test_shell_pipeline.py` 6, plus earlier files).

### Fixes made in this stage

1. **Malformed input no longer produces a successful-looking run.** Before this stage, a malformed MPILEUP printed an error for one job, but the shell still exited 0 and wrote a truncated VCF and bad-site file. The cause was that GNU parallel with `--cat` returns 0 even when a job fails (verified). Now:
   - each job runs through `scripts/run-chunk.sh`, which writes `temp/failed.N` when `PoolSnp.py` exits non-zero;
   - `--halt now,fail=1` stops the other jobs on the first failure;
   - any failure exits with status 7 and removes the final `.vcf.gz` and `_BS.txt.gz` files.
2. **`BS=` was silently ignored.** The argument parser only recognised `badsites=`, so `BS=0` (used in `TestData/test.sh`) did not disable bad sites. `BS=` is now accepted as an alias of `badsites=`.
3. **The bad-sites block had `echo` lines before `then`** (a shell syntax problem that was not caught by `bash -n`). It is now a normal `if` block.

### Scientific note (methodological change)

The v1.05 bad-site file corresponds to the **hq** definition (canonical high-quality counts), which is why `hq` reproduces v1.05 bad sites. The default in corrected mode is **raw** (decision made with the user). With raw, the position X:3 (library 2 has 3 high-quality bases, but raw depth 5) is no longer flagged, so bad-site rows differ from v1.05 on TestData. This is documented as a methodological change, not an optimisation.

Corrected/raw on TestData: `X 14 11`, `Y 5 11` (v1.05: `X 3 01`, `Y 5 11`).

### Limitations and open items

- `all-sites=` (used by `TestData/test.sh`) is still not recognised; only `allsites=` is. This is a CLI naming issue for Stage 10. **[Superseded in Stage 10: `all-sites=` is now accepted.]**
- The gzip branch uses `gunzip -c | parallel`, and the pipeline status is that of `parallel`. A `gunzip` failure is not detected until `set -o pipefail` is added (Stage 10). **[Superseded: GNU parallel was removed in Stage 6; see Stage 10.]**
- The `--cat` option is still used with the wrapper. Replacing it with a parallelization design that avoids `--cat` is part of Stage 6.
- `run-cov-<cutoff>.txt` is kept after a failed run. It is a valid reusable intermediate, not a final output.
- `scripts/bad-sites.py` is kept for standalone use; it is no longer called by the workflow.
- Parallel scaling and chunk-size choices are not benchmarked (Stages 6 and 13).
- [x] Stage 6: Parallelization (section 7)

## Stage 6 results

### Design

- `scripts/poolsnp_core.py`: `process_line(line, cfg)` processes one MPILEUP line and returns the VCF record and the bad-site row. It has no side effects. `run(handle, cfg, vcf_out, bs_out, jobs, chunk_lines)` reads the input in chunks of `chunk_lines` lines, processes chunks in a `multiprocessing.Pool` (or in-process for `jobs=1`), and writes results in genomic order.
- The configuration is sent once per worker (pool initializer), not with every chunk.
- Outstanding chunks are bounded to `2 × jobs` (sliding window).
- A worker error (for example malformed input, `MpileupError`) propagates to the caller and ends the run. Nothing is written after the error.
- `scripts/PoolSnp.py` is now a driver: it parses options and calls `run`. The per-position code was moved, not changed.
- `PoolSNP.sh` calls `PoolSnp.py` once, with `--jobs`. The two GNU parallel blocks, the per-chunk temporary files and the `run-chunk.sh` wrapper were removed. GNU parallel is no longer required (issue #12: the dependency is removed, not version-checked).

### Equivalence (identical output)

- Core vs Stage 5 `PoolSnp.py`: identical VCF and bad-site rows on TestData and on the 100k benchmark, for corrected and legacy modes and for `allsites` 0 and 1.
- Driver vs Stage 5 shell pipeline on the 100k benchmark: 100,000 VCF records and 95,606 bad-site rows identical, at jobs 1, 2, 4, 8 and 16.
- Shell: `jobs=1`, `4` and `8` give the same VCF checksum.
- Legacy/hq still reproduces the v1.05 VCF body and bad-site baseline byte for byte.

### Benchmark

Synthetic MPILEUP, 100,000 positions × 10 libraries × 4 contigs (65 MB), `/tmp`, one machine (256 cores, 2 TB RAM). Each job count was run once; no repetition, so treat the numbers as indicative. Wall time in seconds; peak RAM from `/usr/bin/time`.

| jobs | Stage 5 shell pipeline | Stage 6 driver | speed-up | Stage 6 peak RAM |
|---|---|---|---|---|
| 1 | 28.6 | 20.2 | 1.4× | 26 MB |
| 2 | 14.8 | 10.5 | 1.4× | 39 MB |
| 4 | 8.9 | 5.4 | 1.6× | 56 MB |
| 8 | 6.0 | 3.2 | 1.9× | 90 MB |
| 16 | 4.7 | 2.2 | 2.2× | 86 MB |

User CPU time stays about 20–21 s at every job count for the driver, and rises from 25.5 s to 30.5 s for the Stage 5 pipeline. The Stage 5 system time rose to 5.4 s at 16 jobs; the driver's stayed under 0.5 s.

Scaling is close to linear to 4 jobs and flattens beyond that. A single-process run is about 20 s for this dataset. Stage 6 therefore uses multiprocessing as the default for `--jobs` > 1, and `--jobs 1` (the default) runs in the calling process, which is the single-process path the prompt asks to keep if multiprocessing is not beneficial.

### Not done in this stage (deliberate)

- Chunk size was not tuned. `--chunk-lines` defaults to 5000; a sweep is part of the Stage 13 benchmark.
- The `.gz` input is decompressed in the driver process (single-threaded). External decompression (`pigz`) is not used in this stage; the Stage 2 `--decompressor` option remains available to `maxcov.py` only.
- Pass 1 (`maxcov.py`) is still single-process.

### Tests

`python3 -m pytest -q tests/` gives 216 passed (after the pass-1 addendum below; 187 before it). New in Stage 6: `tests/test_parallel.py` (17), covering identical output for any job count and any chunk size, genomic order, empty and single-line input, error propagation from workers, and the CLI `--jobs` path. Removed: the two `run-chunk.sh` wrapper tests, because that wrapper no longer exists.

### Addendum: parallel pass 1 (`maxcov.py`)

Requested before Stage 7. Pass 1 counts depths per contig and library, then computes thresholds.

**Threads vs processes (prototype, 1,000,000 positions × 10 libraries, 654 MB, `/tmp`, one run each):**

| variant | wall (s) |
|---|---|
| serial | 4.67 |
| 4 threads | 4.57 (no gain) |
| 8 threads | 4.59 (no gain) |
| 4 processes | 1.81 |
| 8 processes | 1.85 |
| 16 processes | 1.89 |

Threads do not help because each line is parsed in pure Python and the GIL serialises the work. Processes give about 2.6× at 4 workers and no further gain beyond that on this data. So the implementation uses **processes**.

**Implementation** (`scripts/maxcov.py`):
- `count_chunk(first_lineno, lines)` counts one chunk and returns per-contig runs, the library count and the first malformed line with its global line number. It has no shared state, so it runs in a worker process.
- `merge_chunks(results, cutoff, quantile)` merges chunk results in file order. It adds histograms for a contig that continues across chunks, rejects a contig that reappears after another contig (within or across chunks), rejects a change in library count, and reports the first malformed line in file order.
- `compute_thresholds(lines, cutoff, jobs, chunk_lines)` reads in chunks, submits them to a `ProcessPoolExecutor` with a window of `2 × jobs`, and stops at the first error. `jobs=1` runs the same counting in-process.
- `--jobs` and `--chunk-lines` options; `PoolSNP.sh` passes `--jobs $jobs`. The default chunk is 20,000 lines.

**Chunk size and memory** (1,000,000 positions, 4 workers, two runs each):

| chunk lines | wall (s) | peak RAM |
|---|---|---|
| 5,000 | ~1.73 | 55 MB |
| 20,000 | ~1.60 | 150 MB |
| 100,000 | ~2.2 | 470 MB |

Large chunks are slower and use much more memory, because each worker returns large histograms to the parent. 20,000 was chosen as the default: the fastest setting, at a moderate memory cost.

**End-to-end** (`maxcov.py` standalone, gzip input, 1,000,000 positions): serial 7.4 s, 4 workers 3.8 s (about 1.9×). Peak RAM 44 MB serial, 80 MB with 4 workers.

**Full pipeline** (`PoolSNP.sh`, gzip input, 1,000,000 positions, BS=0): `jobs=1` 242.3 s; `jobs=4` 78.7 s (about 3.1×). Pass 1 is a small part of the full run, so the overall gain comes mainly from the `PoolSnp.py` driver (Stage 6).

**Output identity:** threshold files are identical for `jobs` 1 and 4 (standalone and in the pipeline); the VCFs of the two pipeline runs are identical (1,000,000 records). Tests in `tests/test_maxcov_parallel.py` (29) check identical thresholds for jobs 1, 2, 4 and chunk sizes 1 to 100,000, contigs spanning chunk boundaries, contigs reappearing within and across chunks, the global line number of malformed input for any chunking, the earliest error winning, and that a failed parallel run writes no output.

**Known limitations of this addendum**
- Process workers add memory: histograms are returned by value, so memory grows with the number of contigs and libraries held in one chunk.
- The speed-up was measured on one machine and one synthetic dataset, one run per condition apart from the chunk-size sweep.
- The 1,000,000-line benchmark was generated with a uniform depth model; real depth distributions may give different histogram sizes.
- Decompression of `.gz` input is still in one process (external `pigz` is used when installed).

### Limitations

- One machine, one synthetic dataset, one run per configuration. Real HPC runs on network filesystems may scale differently.
- The shell's exit-status handling depends on `PoolSnp.py`'s exit code; `set -o pipefail` is still not enabled (Stage 10). **[Superseded in Stage 10: `set -euo pipefail` is now enabled.]**
- The reported failure message shows the `PoolSnp.py` exit status (1), not the shell's own code (7); the exit is still non-zero and no final output is written.
- [x] Stage 7: VCF output (section 8)
- [x] Stage 8: Optional sync output (section 9)
- [x] Stage 9: GitHub issue resolutions (section 10)
- [x] Stage 10: CLI and robustness (section 11)
- [x] Stage 11: QC report (section 12)
- [x] Stage 12: Automated tests (section 13)
- [ ] Stage 13: Benchmarks (section 14) — in progress: small set measured; medium, large, sample-size and chunk sweeps not yet run
- [x] Stage 14: Scientific comparison (section 15)
- [x] Stage 15: Documentation (section 16)
- [ ] Stage 16: Continuous integration (section 17)
- [ ] Stage 17: Final report and deliverables (section 19)

## Stage 7 plan (VCF output, section 8) — started

Confirmed defects in the current VCF (from TestResult/v1.1_stage6 and the stage-4 TestData output):
- `Y 13` is multi-allelic (ALT=A,T) but writes `AD=10,10` and `FREQ=0.5,0.5` under a header that declares `Number=1`.
- `AD` holds only ALT counts; the reference count is in RD, not in AD, and absent alleles are omitted.
- `GT` is written as 0/1, 1/1 for pooled libraries, which implies diploid individuals.
- `FREQ` is rounded to two decimals (prompt asks for at least six).
- No `##contig` lines; `Parameters` headers use the parameter value as `Number`.
- `fileDate` is dd/mm/yy.

Decisions:
- Default output stays byte-compatible for existing downstream users. The standards-compliant form is selected with `--vcf-format standard` (`vcf-format=standard` in PoolSNP.sh).
- Standard form: AD = reference then one count per ALT (zeros kept, Number=R); AF per ALT at six decimals (Number=A); DP Number=1; GT omitted for pooled libraries; missing libraries written as `.` fields.
- Header fixes (contig lines from the reference index, valid Number values, yyyymmdd date) apply to both formats.
- bcftools and pysam are not installed; validation uses a built-in checker plus tabix/bgzip.

## Stage 7 results (VCF output, section 8)

### Implemented
- `--vcf-format legacy|standard` (`vcf-format=` in PoolSNP.sh). Default `legacy`.
- **Legacy** records are byte-identical to the Stage 6 output (checked through the shell).
- **Standard** sample field is `AD:DP:AF` (no `GT`, since a pool is not a diploid individual):
  - `AD` Number=R: reference count, then one count per ALT, zeros kept;
  - `DP` Number=1: sum of AD;
  - `AF` Number=A: ALT count / DP per ALT, six decimals; omitted when there is no ALT;
  - a missing library is `.` (whole sample), distinct from a valid library with zero counts (`0,0:0:...`).
- `ADP` in standard form is the mean DP over libraries that are not missing (the legacy `ADP` divides by all libraries and is kept unchanged).
- `scripts/write_vcf_header.py` replaces the `echo -e` header: valid `Number` values, `##contig` lines from the reference `.fai` (created with samtools when missing), plain `##PoolSNP_*` run-setting lines, `##source` in the reserved lower-case form, `fileDate` as yyyymmdd.
- `scripts/check_vcf.py`: built-in checker (bcftools/pysam not installed). Checks declared INFO/FORMAT keys, sample field counts, Number cardinalities R/A/1, duplicate or REF-equal ALT, column counts and integer POS.

### Defects found and fixed during the stage
1. A no-ALT site wrote an extra AD value for the placeholder ALT `.` (found by the checker). Fixed: AD has one value (reference) and no AF.
2. The FORMAT column still declared `AF` for a no-ALT site. Fixed: `AD:DP` when there is no ALT.
3. A trailing empty AF field was written for no-ALT sites. Fixed.
4. The checker itself initially rejected whole-sample `.` (valid per the VCF spec). Fixed in the checker.

### Verification
- `tests/test_vcf_standard.py` (12): AD cardinality and zeros, AF precision, missing vs zero, no GT, multi-allelic R/A cardinality, whole-sample missing, header Number values, contig lines, unknown option rejected, legacy default unchanged, checker negative cases (wrong R count, duplicate ALT, undeclared key) and the whole-sample `.` case.
- Full suite: 228 passed.
- Shell end to end on TestData input (jobs=4): both formats run; the standard VCF passes `check_vcf.py`; `bgzip` + `tabix -p vcf` index it and a region query returns the expected records.
- Legacy records through the shell: byte-identical to Stage 6.

### Known limitations (not fixed here)
- `bcftools` and `pysam` were not run (not installed). Validation used the built-in checker, `bgzip` and `tabix`.
- The standard format is not yet compared with a downstream tool that reads AF/AD (for example a population-genetics reader); that needs a real consumer.
- `##Source` was renamed to `##source` (the spec's reserved key). Tools that grepped the old capitalisation would need updating.
- The VCF is still written uncompressed by PoolSNP.sh into `$out.vcf.gz` via gzip (BGZF is not used, so tabix needs `bgzip`; the earlier test used bgzip on a copy). Switching the final compression to BGZF is a small follow-up.

### Background Dmer restart (coverage_contamination.sh)
- Dependency fix applied: a coverage job depends on its mapping job only while PBS still knows that job. Backup of the original script: `logs/coverage/backup_before_dependency_fix/coverage_contamination.sh.orig`.
- Restart submitted 34 Dmer samples (Dmel had nothing to submit). Since the restart, PBS accepted every new job and recorded zero dependency rejections. The run was still submitting when this section was written; its completion has not been verified.

## Stage 8 results (optional sync output, section 9)

### BGZF (requested before Stage 8)
- `PoolSNP.sh` now writes the VCF and the bad-site file with `bgzip` instead of `gzip`. Both are BGZF.
- `tabix -p vcf` indexes the BGZF VCF, and a region query returns the expected records.
- Negative control: `tabix` refuses a plain-gzip copy (`the compression ... is not BGZF`), so the check can fail.
- The bad-site file is not a VCF, so it is not indexed with tabix (its rows are not valid BED intervals). BGZF is verified for it by header and round-trip only.

### Format
- One line per MPILEUP position, no header, PoPoolation2 sync layout: `CHROM POS REF lib1 lib2 ...`.
- Each library is `A:T:C:G:N:DEL`, the order the prompt names. The ABBA-BABA README uses the same layout (see the sources below).
- Sources (opened with the fetch tool, Dec 2026):
  - PoPoolation2 tutorial, https://sourceforge.net/p/popoolation2/wiki/Tutorial/ : states that the synchronized file contains allele frequencies after filtering for base quality.
  - ABBABABA-4AF README, https://github.com/capoony/ABBABABA-4AF : tab-delimited, first three columns chromosome, position, reference allele, then counts in the form A:T:C:G:N:Del; worked example 10:0:0:10:0:0 for a 50/50 A/G site at depth 20.
- Not verified (removed from the notes): the PoPoolation2 manual's sync section (the fetched text was truncated before it) and the poolgen column order. The column order used here, A:T:C:G:N:DEL, is the one both verified sources give.
- Not taken from a source (local choices): `0:0:0:0:0:0` for an uncovered library, and no header line.

### What the counts are (precisely)
| Field | Counted from | Quality-filtered? |
|---|---|---|
| A, T, C, G | high-quality canonical bases (incl. reference matches) | yes, base quality >= `base-quality-threshold` |
| N | high-quality `N`/`n` plus reference matches when the reference is not A/C/G/T | yes |
| DEL | deletion placeholders `*` and `#` | **no**: counted before the quality check |

- Indel bodies (`+1A`, `-2AC`) are not counted as bases.
- Reference-skip symbols `<` `>` (introns) are not counted.
- Read-start `^` with its mapping-quality character, and read-end `$`, are skipped.
- A library with no reads is `0:0:0:0:0:0`.

### Filters
**Already applied to the sync output:**
- base quality (`base-quality-threshold`): low-quality bases are excluded from A/T/C/G/N.

**Not applied (the purpose of the file):**
- minimum coverage, maximum coverage, minimum count, minimum frequency, missing-data fraction;
- the `allsites` setting (non-polymorphic sites are kept);
- contigs without a max-cov threshold are kept (the VCF skips them).

Apply these downstream to the sync file. The sync counts are not the VCF's inputs in the default raw coverage mode: the VCF's raw coverage (DEPTH) includes low-quality bases, while the sync counts exclude them. A threshold applied to sync counts therefore does not reproduce the VCF filter exactly; any comparison between the two must account for this.

### Implementation
- `scripts/sync_output.py` (new): `population_field()` and `sync_row()`.
- `poolsnp_core.process_line()` returns `(vcf_record, badsite_row, sync_row)`. Sync is computed for every position. Positions on contigs without a max-cov threshold are parsed only when sync is on, so the default path is unchanged.
- `poolsnp_core.run(..., sync_out=None)` writes sync rows in the same ordered pass as the VCF.
- `PoolSnp.py --sync-out FILE`.
- `PoolSNP.sh write-sync=0|1` (default 0; any other value exits 8). Output is `$out_sync.txt.gz` (BGZF), written to a temporary name and renamed only after success.

### Verification
- `tests/test_sync_output.py` (15): field order, zero coverage, low-quality exclusion, `*` and `#` as DEL, reference-N handling, row layout, hand counts on TestData, one row per position, sync keeps sites the VCF drops (`allsites=0`), sync keeps contigs without a threshold, `--jobs` invariance, sync does not change the VCF, CLI.
- `tests/test_shell_pipeline.py` (+4): off by default, BGZF one row per position, invalid value exits 8, failed run leaves no sync output.
- Full suite: 247 passed. pyflakes: clean on the new and changed Python files.
- End to end (`PoolSNP.sh write-sync=1`): the shell sync file is byte-identical to a direct `PoolSnp.py --sync-out` run. The VCF records are identical with and without sync.
- Independent recount: a separate script that reads the MPILEUP text directly (no shared parser code) reproduces the sync file exactly.
- Hand checks: `X 3` (`AAGGG`, `BBBBB`) gives `2:0:0:3:0:0` and `0:0:0:3:0:0`; `A*AA*` gives `3:0:0:0:0:2`; `AT#A` gives `2:1:0:0:0:1`; `^.A` gives `1:0:0:0:0:0`.

### Limits
- The sync file holds counts, not calls, so it is identical for `legacy` and `corrected` calling modes.
- Sync rows are as large as the MPILEUP (one per position). That is why it is optional.
- The DEL column is not base-quality filtered (see the table). This is deliberate: a deletion placeholder carries no base quality, and the parser counts it before the check.
- The format has no header, so the column meaning is documented here and in `sync_output.py`, not in the file.
- Not checked against the PoPoolation2 program itself (not installed); the layout follows its documentation.

## Stage 9 results (GitHub issues, section 10)

Issues were read from the GitHub web pages (no `gh` CLI is installed here). Nothing was closed, pushed, or published. Closing the issues is left to the maintainer.

| Issue | Resolution | Evidence |
|---|---|---|
| #7 `max-cov.py` TypeError (absolute threshold) | Fixed in Stage 2: absolute threshold parsed as an integer. The issue's reporter asked which value was used; the maintainer replied that values above 1 must be integers. | `test_issue7_*` end to end; `test_maxcov.py` |
| #12 wrong `parallel` on Ubuntu | **GNU parallel removed.** The pipeline runs with `parallel` absent from PATH. The shell tests no longer skip on its absence. README updated. | `test_issue12_*`; manual run with restricted PATH (rc 0) |
| #13 contig names with more than two characters | The reported reading of `substr($1,2)` is incorrect (it removes the leading `>`). No contig-derived file names remain in the shell, so the issue's temp-file concern is removed. | `test_issue13_*` (20-character name, end to end) |
| #14 malformed `test.mpileup` | Data corrected in Stage 1/2 (line 3 now consistent). Parser rejects inconsistent lengths with contig, position and library. | `test_issue14_*`; parser run over the whole file |
| #15 max-cov percentile | Nearest-rank default. The original v1.05 script was run directly: it returns `X 9`; corrected returns `X 5`; `legacy-percentile=1` returns `X 9`, reproducing the original. | `test_issue15_*`; original run recorded above |
| #16 min-cov across libraries | Code applies `min-cov` per library. README corrected. Lower-limit boundary and per-library rule tested. | `test_issue16_*` |

### Verification of the regression tests (negative controls)
A test is only useful if it fails when the bug returns. Each control broke the fix on purpose and checked that the tests fail; each file was restored and confirmed byte-identical afterwards.
- Issue #15: using the legacy percentile as the default makes 2 `issue15` tests fail.
- Issue #14: removing the MPILEUP length checks makes the depth-mismatch case and the end-to-end pipeline test fail. The two other parametrised cases (4 bases with 3 qualities, 5 bases with 4 qualities) still fail to parse, but through the quality-count check, not the one removed.
- Issue #16: summing libraries (a deliberately wrong scaling) makes 2 `issue16` tests fail.
- Issue #12: a static check was verified to catch an injected `parallel` call.

### Changelog
`CHANGELOG.md` (new) records the resolution of each issue, as section 10 requires.

### Notes and limits
- **#14 data:** the data correction was made earlier (Stage 1/2, depth 5→4 for library 1 at X:13). Stage 9 only verified it.
- **#16 README wording:** the README sentence "will only consider positions with a minimum coverage >10" was also inconsistent with the code, which treats exactly 10 reads as passing. Both are corrected: the lower-limit boundary is documented.
- **#12 scope:** the shell tests use the real pipeline with the normal PATH (the restricted-PATH test is a separate check). If `bgzip` is missing, the pipeline now stops at a startup check (exit 10) before any work starts. `tabix` is needed only to index the outputs; the pipeline does not call it.
- **#7 version:** the issue does not state which PoolSNP version the reporter used, so this was not reproduced on their version. The current code path was checked directly.
- The GitHub issue pages were read through the web fetch tool. Their text was summarised here, not copied.

### Corrections made during Stage 9 (found while verifying)
- **A regression I introduced and then fixed.** While adding the bgzip failure cleanup, I placed the `fail_final` function definition between the `PoolSnp.py` call and `RUN_STATUS=$?`. A function definition resets `$?` to 0, so a malformed input exited 0 instead of 7. The existing test `test_pipeline_failure_exits_nonzero` caught it. The status is now read first, and the function is defined after the check. A comment in the script records the rule.
- **Cleanup on late bgzip failure.** A `bgzip` error after the VCF was written used to leave a partial file. All three `bgzip` call sites now go through `fail_final`, which removes the partial final files, the temp files and the empty run directory. The coverage file `$out-cov-*.txt` is kept on purpose: it is a reusable input (`max-cov=FILE`).
- **Early bgzip check.** A missing `bgzip` now stops the run before any work starts (exit 10).
- **`check_vcf.py`.** The `##fileformat` variable was assigned but never checked. The first line must now be `##fileformat=`, and a misplaced line is reported. Verified: a misplaced line is rejected; the pipeline VCF passes.
- **Lint.** pyflakes is clean across `scripts/` and `tests/` (six unused names removed).
- **Shell tests.** Two new tests: missing `bgzip` (exit 10, no files) and late `bgzip` failure (exit 9, no partial outputs). `run_pipeline()` gained an optional `path` argument for them.

### Test count
Full suite: 266 passed (Stage 8: 247; Stage 9 adds 17 issue tests and 2 bgzip tests).

### Defects found and fixed while finishing Stage 9
1. **A regression I introduced and then caught.** A shell function was defined between the `PoolSnp.py` call and the `RUN_STATUS=$?` check. In bash, a function definition resets `$?` to 0, so a malformed input exited 0 and looked like success. The status is now read first and the function is defined afterwards, with a comment explaining why. The existing exit-7 test caught it.
2. **Late bgzip failure left partial output.** A `bgzip` error after the VCF was written left files behind. All three `bgzip` call sites now use one `fail_final` helper that removes the partial final files and temp outputs. The empty run directory is removed with `rmdir`, so user data is never deleted. The threshold file `$out-cov-*.txt` is kept on purpose, as a reusable input.
3. **Missing bgzip stopped after work had started.** A startup check now exits 10 before any output is created.
4. **`check_vcf.py` did not check what its docstring says.** The `##fileformat` line must be first, and the variable meant to check it was never used. Now it is checked, and a misplaced line is rejected (verified both ways).
5. **Test helper imports.** A new test needed `shutil`, which an earlier cleanup had removed. Restored. Lint (`pyflakes`) is clean across `scripts/` and `tests/`.

### Final state for Stage 9
- Full suite: 266 passed. Shell tests: 10 (including the bgzip startup check, the late bgzip cleanup and the malformed-input exit 7).
- Negative controls (issues #12, #14, #15, #16) were run earlier; the shell fixes above were checked by reproducing the failure first and then the fix.


## VCF header correction (before Stage 10)
- **Problem:** the legacy header declared `AD` and `FREQ` as `Number=1`. At `Y 13` (`ALT=A,T`) sample 1 has two values per field, so the header was wrong.
- **Decision:** `Number=.` for legacy `AD` and `FREQ`. Legacy writes only the ALT alleles a sample carries, so the count varies by sample. `Number=A` was tried first and rejected: sample 2 (`2/2`) carries one value, so the checker failed. `Number=R` does not fit either, because legacy has no REF count. The checker already skips `Number=.`.
- **Standard format is unchanged:** `AD` stays `Number=R`, `AF` `Number=A`, `DP` `Number=1`.
- **Verification:** the default-flag shell run gives data records identical to the Stage 7 reference. The only header differences are the two FORMAT lines and the `##reference` path, which is the absolute path used in this run. The legacy output passes `check_vcf.py`.
- **Tests:** `tests/test_vcf_standard.py` adds `test_legacy_header_declares_variable_ad_and_freq` and `test_legacy_multiallelic_output_passes_built_in_checker`. The second fails with the earlier `Number=1` header.
- Suite: 268 passed. Lint clean.

## Stage 10 results (CLI and robustness, section 11)

Audit first: each defect was reproduced before it was fixed.

| Defect (reproduced) | Fix | Test |
|---|---|---|
| A relative `output=` was written into the repository, because the script changes directory before resolving paths | paths are resolved against the caller's directory before the `cd` (`abspath`) | `test_relative_output_is_written_where_the_user_runs` |
| A misspelt option (`min_cov=999`) was silently ignored (exit 0) | unknown keys are rejected with exit 11 | `test_misspelt_option_is_rejected_not_ignored` |
| `min-cov=abc`, `jobs=0`, `miss-frac=2` etc. failed late with a generic message | numeric and range checks before any output (exit 6) | the `numeric validation` tests |
| `max-cov=0` failed inside Python with a generic shell message | checked in the shell with the same rule as Python (exit 4) | `test_max_cov_zero_is_rejected_by_shell_not_python` |
| Two runs with the same `output=` deleted each other's outputs; the survivor still reported success | an atomic `mkdir` lock (`output.lock`), released on exit (exit 12 when refused) | `test_second_run...refused`, `test_lock_is_released...` |
| Validation and error messages went to stdout | all error exits write to stderr | `test_non_numeric_min_cov...` |
| A failed run left an empty output directory | `rmdir` on the failure path | `test_failed_run_leaves_no_output_directory` |
| `set -u` aborted every run that omitted `base-quality=` | every option is initialised before use; `set -euo pipefail` enabled | `test_strict_mode_is_enabled_and_default_run_completes` |
| `all-sites=` (used by `TestData/test.sh`) was not recognised | accepted as an alias of `allsites=` | `test_all_sites_is_accepted_as_alias_of_allsites` | **[Superseded in Stage 10: `all-sites=` is now accepted.]**

Added: `--version` (prints `PoolSNP 1.1.0`) and `--help` (lists every option).

### Decisions and details
- **Strict mode:** the PoolSnp.py call now uses `|| RUN_STATUS=$?`, so `set -e` does not stop before the exit-7 handler. The lock release uses `|| true`, so a cleanup failure cannot turn a success into a failure. The first version of the lock release broke this; the test caught it.
- **Errors to stderr:** 24 error exits moved from stdout to stderr. Success messages are unchanged.
- **Lock:** a leftover lock after a killed run must be removed by hand; the message says so. Validation runs before the lock is taken, so a rejected command never creates or removes a lock.
- **Restricted-PATH test:** it now includes `rmdir`, which the pipeline genuinely uses. Without it, the release of the lock failed with 127 under the restricted PATH.
- **Not changed:** `set -o pipefail` is active, but the pipeline has no pipe whose failure would now matter, since the GNU parallel branch was removed in Stage 6. The VCF `cat | bgzip` is checked by the `bgzip` status.

### Verification
- Suite: **288 passed** (268 before Stage 10, plus 20 new tests in `tests/test_cli_robustness.py`). Lint clean.
- Mutation check: each fix was removed in a copy of the script, and the test for it failed (M1 unknown keys, M2 lock, M3 strict mode, M4 abspath, M5 jobs check, M6 empty-dir cleanup, M7 lock release, M8 stderr). The first M4 attempt mutated the wrong line and passed silently; it was rerun against the correct line.
- Race: three simultaneous runs on one prefix gave one success (rc 0) and two refusals (rc 12); outputs intact; no lock left.
- Legacy records remain identical to the Stage 7 reference; the standard output passes `check_vcf.py`.

### Not done (left for the user)
- Atomic writes for the final files: the shell already writes temporary names and renames at the end, and `maxcov.py` uses `os.replace`. A full `rename` for every final file was not added.
- `TestData/test.sh` was run as written, from the repository root (relative paths, `BS=1`, `all-sites=1`): exit 0, 7 records, matching the Stage 1 baseline. Its output is in `TestResult/` (git-ignored).

## Stage 11 results (QC report, section 12)

Output: `PREFIX_qc.tsv`, written automatically by `PoolSNP.sh` next to the VCF. Columns:
`section, metric, value, scope, note, library`. Sections are labelled by scope so that
site-level, filter-level, library-level and run-level values cannot be confused.

### Design
- **One source of truth.** Counts are taken at the decisions that write the VCF and the
  bad-site rows (`poolsnp_core.process_line`). A second classifier could drift from the
  output, so none was written.
- **Counting never changes output.** `process_line` takes an optional `qc` argument; with
  `qc=None` nothing changes. Verified byte-identical VCF, bad-sites and sync output.
- **Independent of `--jobs`.** Each worker chunk returns its own counts; the driver merges
  them in submission order, as it does for rows. Verified for `jobs` 1, 2 and 4 and several
  chunk sizes.
- **Written only on success.** `PoolSnp.py` writes `PREFIX.qc.tmp`; the shell moves it to
  `PREFIX_qc.tsv` only after the final outputs are complete. A malformed run exits 7 and
  writes no report. The failure paths remove the temporary file.

### Definitions (site-level outcomes are mutually exclusive; each position has exactly one)
- `failed_missing_data`: the missing fraction is above `miss-frac`. Checked first, so a site
  with allsites=1 is still counted here and not as monomorphic.
- `monomorphic`: no ALT allele passes the global filters.
- `biallelic_snp` / `multiallelic_snp`: one or two or more ALT alleles.
- `not_reported`: on a contig with no threshold (and not a sync-only run).
- `malformed_positions`: always 0 in a written report, because a malformed position stops the
  run (exit 7). This is stated in the report.
- `reported_snps` = biallelic + multiallelic.

### Filter-level counts overlap
A position can fail coverage and missing-data and min-count at once. These are counted
separately and are labelled `scope=filter`, so they do not sum to anything. They are not
mutually exclusive by design.

### Deletions
The spec asks for a deletion-filter count. The code has no separate deletion filter:
deletions affect a library only through its depth. The report therefore gives
`positions_with_deletion_placeholders` as an informational count, labelled "not a rejection
rule", rather than inventing a filter the pipeline does not apply.

### Library-level denominators
Per-library missing fractions and mean depths are divided by `positions_evaluated`
(positions on contigs with a threshold), not by all input positions. A test covers a
contig with no threshold; a mutant that counts those positions as evaluated fails it.

### Verification
- Ground truth on `TestData/test.mpileup` (hand-counted, then checked against the VCF and
  bad-sites file): 7 positions; 3 biallelic, 1 multiallelic, 1 monomorphic, 2
  failed_missing_data; 2 coverage failures; 1 min-count failure; per-library missing
  fraction 2/7 for both libraries. Mean raw depth Sample1 = 51/7 = 7.2857 (51 checked by hand).
- A hand-made two-position case (both monomorphic, no filter failures) was written before it
  was run.
- Four mutants were run, each caught by the intended test: counting changes the VCF (M1), the
  denominator uses all positions (M2), worker counts are not merged (M3), the report is not
  moved into place on success (M4).
- Suite: 300 passed. Lint clean.

### Found and fixed during the stage
- A counting bug: a site that failed missing-data but was written (allsites=1) was counted as
  monomorphic. Fixed; the outcome order now follows the decision order.
- The per-library denominator used all positions. Fixed with `lib_evaluated`.
- The shell's first version passed the internal threshold-file path and the internal
  `PoolSnp.py` command line into the report. It now records the user's `max-cov` value and
  the command the user typed.
- The first `PoolSnp.py` edit put the report between `except` and `finally`, which is a
  syntax error. Moved after the `finally`.

### Limitations (documented, not hidden)
- **Runtime per stage:** the report times only the SNP-calling pass (`runtime_seconds_pass`).
  The maximum-coverage calculation, header and bgzip steps are not timed. The spec asks for
  runtime per stage; this is partially met.
- **Contigs** are counted, not listed per contig. Per-contig coverage is in the coverage file
  and `maxcov` output; the report does not duplicate it.
- The report is TSV only, as chosen. JSON was not produced.

## Stage 12 results (automated tests, section 13)

Starting point: 232 test functions across 14 files (no pytest config, no coverage tool).
Result: **310 passed, 1 skipped** (about 9 s). Lint clean.

### Audit against the spec
Most named areas already had tests. The audit found these gaps and they were closed:
- **Very high coverage outlier.** Added: a single extreme value does not move a 0.9 threshold;
  a 0.95 cutoff selects it, asserted so the nearest-rank behaviour is explicit; an outlier in
  one library does not change another library's threshold (expected `[9, 5]`, derived by hand).
- **REF/ALT ordering.** Added: REF C with A and T gives ALT `A,T`, never containing REF.
- **1/2/4/8 CPUs, records and QC counts.** Added. A hand-counted anchor is compared as well as
  run-to-run equality (see the lesson below).
- **Population-specific alleles.** Added two tests: an allele present in two of four libraries
  and passing the global filters is kept; a single-read artefact is removed.
- **SAMtools end to end.** Added: the BAM is built from `tests/data/synthetic_reads.sam`
  (sorted first, as the SAM is not in position order), run through `samtools mpileup -a`, the
  shared parser and the calling code. The result must match the committed fixture exactly; a
  conservation check and the zero-depth split (6 missing, 14 monomorphic) are asserted.
- **Tabix indexing.** Added: the pipeline's VCF is BGZF (checked from the gzip header) and
  indexable; a region query returns records.
- **Configuration.** `pytest.ini` added (testpaths, `-ra` to list skip reasons). No plugins.

### Found during the stage
- **The fixture is not stale.** Regenerating it with SAMtools reproduces it exactly, once `-a`
  is used. I first saw a mismatch because I had left out `-a`; that was my command, not the data.
- **A parallel test that could not fail.** The first 1/2/4/8 test compared runs with each
  other. A mutant that merged only the first chunk's QC counts passed, because every run in the
  test was wrong in the same way. Fixed by adding a hand-counted anchor. Lesson: an invariance
  test needs an independent expected value, not only agreement between its own runs.
- **A placeholder test.** One test asserted `True` to show bcftools status. It was removed; the
  skip reason on the bcftools test already reports the status.
- **Two mistakes of mine in drafts:** a dead placeholder line, and a `NameError` for a
  constant used only in the new helper. Both were caught by pyflakes or the first run.

### Mutation checks (each run in a copy; each caught by the intended test)
- Only the first chunk's QC counts merged → caught by the 1/2/4/8 test.
- Plain gzip instead of BGZF → caught by the tabix/BGZF test.
- A shared-only allele rule (drops population-specific alleles) → caught by the population test.
- Earlier, in Stage 11: counting changes the VCF, unthresholded contigs counted as evaluated,
  worker counts not merged, report not moved on success.

### Not met (stated, not hidden)
- **bcftools compatibility: not tested.** bcftools is not installed. A test exists and is
  skipped with the reason "compatibility with bcftools was NOT tested". bioconda provides it;
  installing it changes the shared environment, so it was not installed without approval.
- **pysam compatibility: not tested.** pysam is not installed. No test was written for it yet.
  PyPI provides it; same approval question.
- **Coverage percentage: not measured.** `pytest-cov` is not installed. No percentage is claimed.
- **Real BAM datasets / "known empirical distributions":** the tests use synthetic data and
  hand-built histograms. No empirical dataset was added.
- **Parallel tests use 1, 2, 4 and 8 workers on a 7-position file.** This checks ordering and
  merging, not performance; the spec's performance questions are Stage 13.

## Stage 13 results (performance benchmarking, section 14) — partial

### What was built
- `benchmarks/make_mpileup.py`: seeded generator with the spec's parameters. Validated by the
  shared parser. Checked: same seed gives identical bytes; constant coverage gives exact depth;
  missing rate, SNP density and mean depth match their targets within sampling error. Some of
  these checks were first run with awk, which gave wrong answers; the parser-based check is
  the one that stands.
- `benchmarks/timing.py`: `/usr/bin/time -v` wrapper. Failed runs are `ok = False`. A transient
  20 MB file was seen by the sampler after it had been deleted, so temporary-disk peaks are
  not missed.
- `benchmarks/run_benchmarks.py`: runner with per-dataset reference, TSV output, and
  same-output labels.

### Measured (small dataset: 20,000 positions, 10 libraries; 60 runs, 0 failed; repeats 3)
Median wall time in seconds (min–max over repeats in `benchmarks/results_baseline_small.tsv`):

| configuration | jobs 1 | jobs 2 | jobs 4 | jobs 8 | jobs 16 | records |
|---|---|---|---|---|---|---|
| original v1.05 | 8.58 | 5.08 | 3.73 | 3.15 | 2.90 | 278 |
| 1.1 legacy | 2.82 | 1.66 | 1.06 | 1.08 | 1.08 | 278 |
| 1.1 corrected | 2.97 | 1.77 | 1.10 | 1.11 | 1.14 | 254 |
| 1.1 HQ | 2.99 | 1.74 | 1.11 | 1.12 | 1.14 | 254 |

Peak RAM: original about 18 MB; 1.1 about 28 MB at 1 job and about 52 MB at 2 or more jobs.
Load average during the runs: 5 to 7 (the machine is shared).

### Equivalence, checked on the same data
- Legacy vs original: 0 differing VCF record lines at every worker count tested.
- Corrected output: one identical checksum across jobs 1, 2, 4, 8 and 16.

### Scaling limit
Speed does not improve beyond 4 workers on this 20,000-position set; the per-chunk overhead of
the process pool outweighs the work at 8 and 16. This is a measured limit for this size, not
a general one. The medium and large datasets have not been measured.

### Profiling and the one optimisation
- cProfile on the driver: `parse_library` is about 60% of the single-process time. Timed
  directly, it takes 2.00 s of a 2.97 s run (about 67%).
- Optimisation: a fast path in `parse_library` for plain columns (reference matches and
  canonical bases, all qualities passing). Every other column goes to the general loop, which
  is unchanged. The fast path applies to 99.0% of the benchmark's library-positions.
- Parser alone: 1.99 s → 0.87 s (2.29×), interleaved runs with tight spreads.
- Whole pipeline, jobs=1, same window: baseline 2.98, 3.01, 3.01 s; optimised 1.88, 1.86, 1.84 s
  wall (about 1.6×).
- Output identical: corrected records and bad-sites checksum unchanged (`5771173b94d1`).
- Verification: a differential check against a saved copy of the general-loop parser, on all
  200,000 library-positions of the benchmark (0 mismatches) and on 60,000 random columns
  (0 mismatches; 51,375 of them are invalid input that both raise on). A mutant that skipped the
  quality check was caught by the random-column tests. The regression test is
  `tests/test_parser_fast_path.py`.
- Suite: 332 passed, 1 skipped (bcftools). Lint clean.

### Not yet measured (the spec asks for these; they are not claimed)
- Medium (200,000) and large (1,000,000) datasets; the chromosome-scale vs fragmented comparison.
- Sample sizes 25, 50, 100 and 200 libraries.
- Chunk-size sweep (`--chunk-lines` has not been varied).
- Decompression: plain only; pigz vs gzip has not been compared in the runner.
- Maximum-coverage stage timed on its own at scale, and peak RAM for large inputs.
- The 5–10× target for maximum-coverage runtime on large multisample datasets: NOT demonstrated.
  The measured gain is on the whole pipeline on the small set, and it is about 1.6×.

## Stage 14 results (scientific consequences, section 15)

Scope: ONE simulated dataset (20,000 positions, 2 contigs, 10 libraries, seed 21, error rate
0.005). The truth is 393 planted variants. These results do not show how the corrected
algorithm behaves on real pooled data. Files: `benchmarks/scientific/`.

### Set comparison (original v1.05 vs PoolSNP 1.1, corrected)
- Original: 497 calls. PoolSNP 1.1: 464 calls.
- Shared: 464. Unique to the original: 33. Unique to 1.1: 0.
- Jaccard similarity: 0.9336.
- Shared positions with identical ALT sets: 464 of 464.

### Attribution (each change isolated, not inferred from totals)
- Thresholds: the original gives 47 on both contigs. 1.1 nearest-rank gives 46. With
  `legacy-percentile=1`, 1.1 gives 47 and 48 (the original's values), so the threshold
  difference is the nearest-rank percentile (issue #15).
- Records: with legacy calling and the legacy percentile, 1.1 reproduces the original's
  497 records exactly (every shared record identical).
- The 33 positions unique to the original are removed by the corrected rule because the site is
  monomorphic after the global allele filter. None is removed by the missing-data rule.
  All 33 are unplanted. Changing the percentile removes 2 more records (466 → 464).
- Measured record counts, each run separately (not a chain): original 497; 1.1 corrected with
  nearest-rank 464; 1.1 corrected with the v1.05 percentile 466; 1.1 legacy calling with the
  v1.05 percentile 497. The legacy-calling result is the only one that reproduces the original.

### Truth metrics (detectable = alt reads >= 4 summed over carrier libraries)
- Detectable planted variants: 393 of 393. Sensitivity: 1.000 for both.
- Original: 497 calls, precision 0.791, FDR 0.209 (104 unplanted calls).
- PoolSNP 1.1: 464 calls, precision 0.847, FDR 0.153 (71 unplanted calls).

### What the unplanted calls are
Almost all unplanted calls carry the alternative allele in one or two reads per library, and no
library has more than three. That is the sequencing-error pattern, not a shared polymorphism:
the count filter sums reads across libraries, so scattered single errors can pass `min-count`.
This is recorded as a finding about the filter, not as a verdict on individual calls. The spec
says unplanted calls are not automatically false, and here the evidence points to errors but the
simulation does not prove it.

### Consistency checks
- The truth file agrees with the MPILEUP: carriers show the alt; non-carriers show it only as
  single reads (18 cases, all count 1 at depths 19 to 58), which is the error model.
- Known-answer tests for the metric script (hand-derived values): shared, unique, Jaccard,
  precision, sensitivity. A mutant that broke the precision formula and a mutant that dropped
  the detectable definition were each caught by a test.

### Separating biology from formatting
- No multiallelic records were produced in either run (one ALT per simulated site), so the
  multiallelic comparison is NOT measured.
- Header differences are formatting only: the `contig` lines (1.1 writes them), the redefined
  AD and FREQ `Number` fields, descriptions, and an invalid `##Parameters` line in the original
  (`Number=15`, `Number=0.95`). None of these changes a call.

### Not done
- Multiallelic representation: needs a dataset with two planted alternative alleles.
- Harder detectability designs (weak alleles near the thresholds).
- Real data: not available here.

## Stage 15 results (documentation, section 16)

### Written
- `README.md` rewritten. It covers every section 16 topic, with 29 headings and no broken anchors (checked
  by script). The original installation and bioconda text, the authorship line and the licence are kept.
- `docs/ALGORITHM.md`, `docs/MIGRATION.md`, `docs/BENCHMARKS.md`.
- `CHANGELOG.md`: Stage 10 to 14 entries and the known gaps of 1.1.0.

### Claims checked against the code or a run (not written from memory)
- Shell defaults, option list and exit codes: read from `PoolSNP.sh`. Every 1.0.5 key is still accepted.
- Nearest-rank rank `ceil(total × p)`: read from `maxcov.get_quantile`.
- Bad-site rule: read from `snpcalling.bad_site_row`.
- HQ depth excludes N, deletions, reference skips and low-quality bases: checked with `parse_library`.
- Missing-data rule with `miss-frac`: checked on a four-library site. A fraction equal to the limit is kept;
  a fraction above it is dropped.
- Header and sample-field layout, sync layout (six values per library): read from real output.
- The legacy commands reproduce the 1.0.5 records on the test data.
- Stdin (`mpileup=-`) is **not** supported: the README first said it was, and was corrected.
- Duplicate names in `names=` are **not** rejected: documented as a known gap.

### Corrections made during the checks
- The README claimed stdin support and duplicate-name rejection; both were wrong and were corrected.
- The exit-code table had a wrong mapping for exits 8 and 9; corrected to the shell's lines.
- The lock is the directory `PREFIX.lock`; now stated.
- `MIGRATION.md` claimed identical bad-site rows; only the format was checked, so the claim was narrowed.
- The README's missing-data section was missing although the contents list linked to it; written and checked.

### Not done
- Continuous integration (section 17) is the next stage and is not written.
- The docs do not claim any runtime result beyond the measured small dataset.
- No citation or DOI exists in the repository, so none is given; the README says so.
