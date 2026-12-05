#!/usr/bin/env python3
"""Write the VCF header for PoolSNP (version 1.1).

Used by PoolSNP.sh instead of an echo -e block, so that the Number values are
valid VCF cardinalities and the contig lines come from the reference index.

usage: write_vcf_header.py --out FILE --ref REF_FAI --samples A,B,C
           --vcf-format legacy|standard --min-cov N --max-cov X --min-count N
           --min-freq X --miss-frac X --base-quality N --calling-mode M
           --coverage-mode M --percentile-method M --reference-path PATH
"""

# Author: Martin Kapun

import argparse
import datetime
import sys


def read_fai(path):
    """Return [(name, length)] from a samtools .fai index, in file order."""
    contigs = []
    with open(path, encoding="latin-1") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                contigs.append((fields[0], fields[1]))
    return contigs


def header_lines(args, contigs):
    date = datetime.date.today().strftime("%Y%m%d")
    lines = [
        "##fileformat=VCFv4.2",
        "##fileDate=" + date,
        "##source=PoolSnp-1.1.0",
        "##reference=" + args.reference_path,
    ]
    for name, length in contigs:
        lines.append("##contig=<ID=%s,length=%s>" % (name, length))
    # Run settings are plain ##key=value lines (not INFO/FORMAT-style structured lines),
    # so that they do not declare a Number or Type that they do not have.
    lines += [
        "##PoolSNP_CallingMode=" + args.calling_mode,
        "##PoolSNP_CoverageMode=" + args.coverage_mode,
        "##PoolSNP_PercentileMethod=" + args.percentile_method,
        "##PoolSNP_MinCov=" + args.min_cov,
        "##PoolSNP_MaxCov=" + args.max_cov,
        "##PoolSNP_MinCount=" + args.min_count,
        "##PoolSNP_MinFreq=" + args.min_freq,
        "##PoolSNP_MaximumMissingFraction=" + args.miss_frac,
        "##PoolSNP_BaseQual=" + args.base_quality,
        '##INFO=<ID=ADP,Number=1,Type=Float,Description="Average per-library depth of retained observations, over libraries that are not missing">',
        '##INFO=<ID=NC,Number=1,Type=Integer,Description="Number of libraries not called (empty after filtering)">',
    ]
    if args.vcf_format == "standard":
        lines += [
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths: reference count, then one count per ALT allele (zeros kept)">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth: sum of AD over the library">',
            '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele frequency of each ALT allele within the library (six decimals)">',
        ]
    else:
        lines += [
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype (pseudo-genotype, see documentation)">',
            '##FORMAT=<ID=RD,Number=1,Type=Integer,Description="Reference Counts">',
            '##FORMAT=<ID=AD,Number=.,Type=Integer,Description="Alternative allele counts, only for the ALT alleles present in the sample (no REF count)">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total Depth">',
            '##FORMAT=<ID=FREQ,Number=.,Type=Float,Description="Variant allele frequency, only for the ALT alleles present in the sample">',
        ]
    return lines


def main(argv=None):
    parser = argparse.ArgumentParser(description="Write the PoolSNP VCF header")
    parser.add_argument("--out", required=True)
    parser.add_argument("--ref", required=True, help="reference .fai index (may be empty)")
    parser.add_argument("--reference-path", required=True)
    parser.add_argument("--samples", required=True, help="comma-separated library names")
    parser.add_argument("--vcf-format", choices=("legacy", "standard"), required=True)
    parser.add_argument("--min-cov", required=True)
    parser.add_argument("--max-cov", required=True)
    parser.add_argument("--min-count", required=True)
    parser.add_argument("--min-freq", required=True)
    parser.add_argument("--miss-frac", required=True)
    parser.add_argument("--base-quality", required=True)
    parser.add_argument("--calling-mode", required=True)
    parser.add_argument("--coverage-mode", required=True)
    parser.add_argument("--percentile-method", required=True)
    args = parser.parse_args(argv)

    contigs = read_fai(args.ref) if args.ref else []
    lines = header_lines(args, contigs)
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
    columns += [s for s in args.samples.split(",") if s]
    lines.append("\t".join(columns))
    with open(args.out, "w", encoding="latin-1") as handle:
        handle.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
