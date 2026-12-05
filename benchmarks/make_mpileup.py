#!/usr/bin/env python3
"""Generate reproducible synthetic MPILEUP datasets for PoolSNP benchmarks (section 14).

Every parameter from the specification is configurable. The same arguments and seed always
give the same bytes, so a benchmark dataset can be regenerated exactly.

Each library at each position gets a DEPTH drawn from a gamma distribution around the mean
coverage (coverage heterogeneity controls its spread). Bases are drawn from the reference
base with probability 1 - error rate, otherwise from the other bases. A fraction of the
library-position pairs is missing (zero depth), SNP sites carry an alternative base in some
libraries, and indel markers are inserted at the given frequency. Every line is validated by
the shared parser before it is written, so a benchmark never times malformed input.

Output: plain text in SAMtools MPILEUP layout, one line per position, no header lines
(the parser does not accept comment lines).
"""

# Author: Martin Kapun

import argparse
import os
import random
import sys

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts")
sys.path.insert(0, SCRIPTS)

from mpileup import MpileupError, parse_library  # noqa: E402  (needs the sys.path line above)

BASES = "ACGT"
QUALITY_CHAR = "I"  # Phred 40 in Phred+33: every base passes the base-quality threshold


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", required=True, help="output MPILEUP file")
    p.add_argument("--positions", type=int, required=True, help="total genomic positions")
    p.add_argument("--libraries", type=int, required=True, help="pooled sequencing libraries")
    p.add_argument("--mean-coverage", type=float, default=30.0, help="mean DEPTH per library")
    p.add_argument("--coverage-cv", type=float, default=0.3,
                   help="coefficient of variation of coverage (0 gives constant coverage)")
    p.add_argument("--contigs", type=int, default=1, help="number of contigs")
    p.add_argument("--contig-lengths", default="",
                   help="comma-separated contig lengths; default splits --positions evenly")
    p.add_argument("--snp-density", type=float, default=0.01,
                   help="fraction of positions that carry an alternative allele")
    p.add_argument("--error-rate", type=float, default=0.005,
                   help="per-base sequencing error rate")
    p.add_argument("--missing-rate", type=float, default=0.02,
                   help="fraction of library-position pairs with zero coverage")
    p.add_argument("--indel-frequency", type=float, default=0.01,
                   help="fraction of library-position pairs with an indel marker")
    p.add_argument("--seed", type=int, default=1, help="random seed (same seed, same output)")
    p.add_argument("--truth", default="",
                   help="optional TSV listing every planted variant (for accuracy evaluation)")
    p.add_argument("--no-validate", action="store_true",
                   help="skip the parser check of every line (validation is on by default)")
    return p.parse_args(argv)


def contig_layout(args):
    """Return [(name, length)] for the requested contigs."""
    if args.contig_lengths:
        lengths = [int(x) for x in args.contig_lengths.split(",") if x]
    else:
        base, extra = divmod(args.positions, args.contigs)
        lengths = [base + (1 if i < extra else 0) for i in range(args.contigs)]
    if sum(lengths) != args.positions:
        raise SystemExit("contig lengths sum to %d, not --positions %d"
                         % (sum(lengths), args.positions))
    return [("chr%d" % (i + 1), n) for i, n in enumerate(lengths) if n > 0]


def draw_depth(rng, mean, cv):
    """Gamma-distributed depth with the requested mean and coefficient of variation."""
    if cv <= 0:
        return max(0, int(round(mean)))
    shape = 1.0 / (cv * cv)
    scale = mean / shape
    return max(0, int(round(rng.gammavariate(shape, scale))))


def library_cell(rng, ref, alt, depth, error_rate, indel):
    """Return (bases, quality) for one library at one position; each has length depth.

    alt is the alternative base carried by this library (None for reference-only).
    An observation is the reference base (forward '.' or reverse ','), the alternative base
    (forward letter or reverse lowercase), or a sequencing error. An indel marker, when
    requested, is attached to the first observation as '-2NN' and adds no observation.
    """
    if depth == 0:
        return "*", "*"
    symbols = []
    for _ in range(depth):
        forward = rng.random() < 0.5
        if rng.random() < error_rate:
            base = rng.choice([b for b in BASES if b != ref])
        elif alt is not None and rng.random() < 0.5:
            base = alt
        else:
            base = ref
        if base == ref:
            symbols.append("." if forward else ",")
        else:
            symbols.append(base if forward else base.lower())
    if indel:
        symbols[0] = symbols[0] + "-2" + rng.choice(BASES) + rng.choice(BASES)
    return "".join(symbols), QUALITY_CHAR * depth


def build_line(rng, args, contig, pos, ref, alt):
    """One MPILEUP line: contig, position, reference, then (depth, bases, quality) per library."""
    fields = [contig, str(pos), ref]
    for lib in range(args.libraries):
        if rng.random() < args.missing_rate:
            depth = 0
        else:
            depth = draw_depth(rng, args.mean_coverage, args.coverage_cv)
        indel = depth > 1 and rng.random() < args.indel_frequency
        # the alternative allele is carried by even-numbered libraries only (a pooled SNP)
        lib_alt = alt if (alt is not None and lib % 2 == 0) else None
        bases, quality = library_cell(rng, ref, lib_alt, depth, args.error_rate, indel)
        fields += [str(depth), bases, quality]
    return "\t".join(fields)


def generate(args, out_handle, truth_handle=None):
    """Write every position; return the number of positions written.

    truth_handle, when given, receives one line per planted variant:
    contig, position, reference, alternative and the carrying libraries (1-based, comma-separated).
    """
    rng = random.Random(args.seed)
    rows = 0
    if truth_handle is not None:
        truth_handle.write("contig\tpos\tref\talt\tcarrier_libraries\n")
    for contig, length in contig_layout(args):
        for pos in range(1, length + 1):
            ref = rng.choice(BASES)
            alt = None
            if rng.random() < args.snp_density:
                alt = rng.choice([b for b in BASES if b != ref])
            line = build_line(rng, args, contig, pos, ref, alt)
            if not args.no_validate:
                validate_line(line, args)
            out_handle.write(line + "\n")
            if alt is not None and truth_handle is not None:
                carriers = [str(lib + 1) for lib in range(args.libraries) if lib % 2 == 0]
                truth_handle.write("%s\t%d\t%s\t%s\t%s\n"
                                   % (contig, pos, ref, alt, ",".join(carriers)))
            rows += 1
    return rows


def validate_line(line, args):
    """Exit with an error if the shared parser rejects the line, so malformed data is never timed."""
    k = line.split("\t")
    ref = k[2]
    for lib in range(args.libraries):
        depth, bases, quals = k[3 + 3 * lib], k[4 + 3 * lib], k[5 + 3 * lib]
        try:
            parse_library(bases, quals, ref, depth, 15, 33, contig=k[0], pos=k[1], library=lib + 1)
        except MpileupError as error:
            raise SystemExit("generated an invalid MPILEUP line: %s" % error)


def main(argv=None):
    args = parse_args(argv)
    if args.positions < 1 or args.libraries < 1 or args.contigs < 1:
        raise SystemExit("--positions, --libraries and --contigs must be at least 1")
    for name, value in [("snp-density", args.snp_density), ("error-rate", args.error_rate),
                        ("missing-rate", args.missing_rate),
                        ("indel-frequency", args.indel_frequency)]:
        if not 0.0 <= value <= 1.0:
            raise SystemExit("--%s must be between 0 and 1" % name)
    truth_handle = open(args.truth, "w", encoding="latin-1") if args.truth else None
    try:
        with open(args.out, "w", encoding="latin-1") as handle:
            rows = generate(args, handle, truth_handle)
    finally:
        if truth_handle is not None:
            truth_handle.close()
    print("wrote %d positions to %s" % (rows, args.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
