# Benchmarks

The full record is in `DEVELOPMENT.md` (Stage 13) and the raw results are in `benchmarks/results_baseline_small.tsv`.
This page states what was measured and what was not.

## Method

- Synthetic MPILEUP datasets from `benchmarks/make_mpileup.py`, seeded, and checked by the shared parser before timing.
- Each configuration run under `/usr/bin/time -v`. A run with a non-zero exit is kept in the table and excluded from
  every statistic.
- Each configuration repeated three times. The median and the range are reported.
- The machine is shared with other users. The load average is recorded with every run (during the reported runs it was
  between 5 and 7), so absolute times vary between days.

## Measured: small dataset (20,000 positions, 10 libraries, 2 contigs)

Median wall time in seconds over three runs.

| configuration | 1 worker | 2 | 4 | 8 | 16 | records |
|---|---|---|---|---|---|---|
| PoolSNP 1.0.5 | 8.58 | 5.08 | 3.73 | 3.15 | 2.90 | 278 |
| 1.1 legacy | 2.82 | 1.66 | 1.06 | 1.08 | 1.08 | 278 |
| 1.1 corrected | 2.97 | 1.77 | 1.10 | 1.11 | 1.14 | 254 |
| 1.1 hq | 2.99 | 1.74 | 1.11 | 1.12 | 1.14 | 254 |

- Legacy records match 1.0.5 exactly at every worker count.
- Corrected output is identical at every worker count.
- Speed does not improve beyond four workers on this size.
- The parser fast path made the whole pipeline about 1.6 times faster (3.00 s to 1.86 s, one worker, same window),
  with identical output.

Peak RAM: 1.0.5 about 18 MB; 1.1 about 28 MB at one worker and about 52 MB at two or more.

## Not measured

- Medium (200,000 positions) and large (1,000,000 positions) datasets.
- Sample sizes of 25, 50, 100 and 200 libraries.
- Chunk-size sweeps (`--chunk-lines` has not been varied in a benchmark).
- pigz against gzip decompression in the runner.
- Maximum-coverage stage timing at scale.
- The 5–10 times target for maximum-coverage runtime on large multisample datasets. **Not demonstrated.**

These were not run because the machine is shared and the large runs would take a long time; they can be run with
`benchmarks/run_benchmarks.py --dataset medium` or `--dataset large`.

## Reproducing

    python3 benchmarks/run_benchmarks.py --dataset small --jobs 1,2,4,8,16 --repeats 3

The results file is `benchmarks/results.tsv`. Generated data and the extracted v1.05 code are not committed
(see `.gitignore`).
