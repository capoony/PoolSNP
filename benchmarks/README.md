# PoolSNP benchmarks (section 14)

Reproducible synthetic MPILEUP benchmarks. Nothing here is a performance claim until a row
exists in `results.tsv`; every number in the notes traces to a row.

## Files
- `make_mpileup.py`: seeded generator for synthetic MPILEUP. Every line is checked with the
  shared parser before it is written. The same arguments and seed give identical bytes.
- `timing.py`: runs one command under `/usr/bin/time -v`. A non-zero exit is `ok = False`.
  Temporary disk usage is sampled during the run, not only at the end.
- `run_benchmarks.py`: builds a dataset and a matching reference, runs each configuration
  `--repeats` times, and appends one TSV row per run. A failed run stays in the table with
  empty timing fields.

## Usage
    python3 benchmarks/run_benchmarks.py --dataset small --jobs 1,2,4,8,16 --repeats 3

Datasets: `small` (20,000 positions, 10 libraries), `medium` (200,000, 25), `large`
(1,000,000, 50). Data and original-code extraction go to `benchmarks/data` and
`benchmarks/_original_v1.05` (both git-ignored).

## Configurations
- `poolsnp11_corrected`: default corrected calling, raw coverage.
- `poolsnp11_legacy`: `calling-mode=legacy legacy-percentile=1`.
- `poolsnp11_hq`: `coverage-mode=hq`.
- `original_v1.05`: commit 0197a5c, extracted with `git archive` (working tree unchanged).

## Equivalence (checked before any speed comparison)
- Legacy mode with `legacy-percentile=1` gives the original's VCF records exactly
  (0 differing lines at jobs 1, 2, 4, 8 and 16 on the small dataset).
- Corrected and HQ modes give different records by design, so they are labelled
  `same_output_as_original = False` and are not compared as equal-work speed-ups.

## Known constraint: the original needs matching contig names
The original takes its contig list from the reference FASTA and writes empty thresholds
for contigs that are not in the MPILEUP. It then reports no records and exits 0. The
runner therefore writes a reference whose contig names match each dataset.
