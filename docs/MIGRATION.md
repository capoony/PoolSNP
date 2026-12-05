# Migrating from PoolSNP 1.0.5 to 1.1

## What stays the same

- The command line: every 1.0.5 `key=value` option is still accepted with the same meaning.
- The main output files: a gzipped VCF, a max-coverage file and an optional bad-sites file.
- The bad-sites file format (`chrom`, `pos`, then one flag per library), which PoolGEN_var reads. The rows
  themselves can differ, because the sites that are reported differ (see below).

## What changes, and why

| Change | Effect on output | Kind |
|---|---|---|
| Coverage decided before allele filtering (corrected mode) | can remove or add sites | methodological |
| Fixed allele-frequency denominator | can remove sites | methodological |
| Nearest-rank maximum-coverage percentile (issue #15) | can change a threshold by one unit | methodological |
| N and `<` `>` no longer alleles | can change allele counts | methodological |
| Raw depth is the default coverage | can change missing-library decisions | methodological |
| VCF header: `Number` values corrected, contig lines added, run settings recorded | header only | formatting |
| `GT:RD:AD:DP:FREQ` legacy sample fields kept; AD and FREQ declared `Number=.` | header only | formatting |
| `vcf-format=standard` (`AD:DP:AF`) | sample fields | formatting (optional) |
| GNU parallel no longer used | none (speed only) | performance |
| Unknown options rejected (exit 11) | a misspelt option now stops the run | safety |
| QC report, sync output, `--version`, `--help` | new files and output | additions |

The methodological changes are the reason a dataset can give different calls. They are not performance changes.

## Reproducing 1.0.5 results

Use both legacy settings:

    bash PoolSNP.sh mpileup=... reference=... names=... max-cov=... \
        calling-mode=legacy legacy-percentile=1 ...

Each setting changes one thing: `calling-mode=legacy` restores the 1.0.5 calling order, and `legacy-percentile=1`
restores the 1.0.5 threshold. On the test data, this combination gives VCF records identical to 1.0.5.

Even with both settings, the **header differs** (formatting only). The record lines are the comparison that matters.

## Expected differences in calls

On a simulated dataset with planted variants (`benchmarks/scientific/`), 1.1 reported 464 sites and 1.0.5 reported 497.
All 464 were also reported by 1.0.5. The 33 extra 1.0.5 sites were unplanted and monomorphic after the corrected
global filter. This is one simulated dataset, so expect differences of a different size on real data.

To see which rule changed a call, compare the thresholds (`PREFIX-cov-*.txt`), the bad-sites files and the QC
report of both runs.

## Things 1.0.5 did that 1.1 does not do

- It required GNU parallel. 1.1 does not.
- It silently ignored unknown options. 1.1 stops with exit 11.
- It wrote its outputs under their final names. 1.1 writes them under temporary names and renames them only when the
  run succeeds, so a failed run leaves no final output.
- Its outputs for a contig name not in the reference were silently empty (see the benchmark notes). 1.1 uses the
  contig names in the MPILEUP; a contig without a threshold is not reported.

## Checking a migration

1. Run 1.1 with `calling-mode=legacy legacy-percentile=1` and compare the records with 1.0.5 (ignore the header).
2. Run 1.1 with the default settings and compare the calls with the 1.0.5 calls at the same positions.
3. Check the differences with the comparison script (`benchmarks/scientific/compare_calls.py`).
