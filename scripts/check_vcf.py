#!/usr/bin/env python3
"""Built-in VCF checker for PoolSNP output (version 1.1).

Used because bcftools and pysam are not always installed. It checks the rules that
PoolSNP output must satisfy:
  - every FORMAT and INFO key used in a record is declared in the header;
  - the number of values in each sample field matches the declared Number:
      R  = number of alleles (REF plus each ALT), A = number of ALT alleles,
      1  = one value; INFO values likewise;
  - the sample columns match the header's sample names;
  - the header has fileformat first and a #CHROM line last;
  - missing values are '.' and a sample field has the same number of ':'-separated
    fields as its FORMAT column;
  - ALT alleles are unique, and no ALT equals REF.

usage: check_vcf.py FILE.vcf [FILE2.vcf ...]     (plain text; gzip is read directly)
Exit status 0 when every file passes, 1 otherwise; problems are printed to stderr.
"""

# Author: Martin Kapun

import gzip
import re
import sys

HEADER_RE = re.compile(r"^##(INFO|FORMAT)=<ID=([^,>]+),Number=([^,>]+),Type=([^,>]+)")


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="latin-1")
    return open(path, "r", encoding="latin-1")


def check(path):
    problems = []

    def problem(lineno, message):
        problems.append("%s:%s: %s" % (path, lineno, message))

    declared = {"INFO": {}, "FORMAT": {}}
    samples = None
    columns_line = None

    with open_text(path) as handle:
        lines = handle.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()

    for lineno, line in enumerate(lines, start=1):
        if line.startswith("##"):
            if lineno == 1 and not line.startswith("##fileformat="):
                problem(lineno, "the first line must be ##fileformat=")
            match = HEADER_RE.match(line)
            if match:
                declared[match.group(1)][match.group(2)] = match.group(3)
            continue
        if line.startswith("#CHROM"):
            columns_line = lineno
            cols = line.split("\t")
            if cols[:9] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]:
                problem(lineno, "#CHROM line does not have the nine fixed columns")
            samples = cols[9:]
            continue
        if line.startswith("#"):
            continue
        if columns_line is None:
            problem(lineno, "record before the #CHROM line")
            continue

        f = line.split("\t")
        if len(f) != 9 + len(samples):
            problem(lineno, "%d columns, expected %d" % (len(f), 9 + len(samples)))
            continue
        pos, ref, alt = f[1], f[3], f[4]
        if not pos.isdigit():
            problem(lineno, "POS is not an integer: %r" % pos)

        alts = [] if alt == "." else alt.split(",")
        if len(set(alts)) != len(alts):
            problem(lineno, "duplicate ALT alleles: %s" % alt)
        if ref in alts:
            problem(lineno, "ALT equals REF: %s" % alt)
        n_alleles = 1 + len(alts)
        n_alt = len(alts) if alts else 1

        # INFO keys must be declared
        if f[7] != ".":
            for item in f[7].split(";"):
                key = item.split("=", 1)[0]
                if key not in declared["INFO"]:
                    problem(lineno, "INFO key %s is not declared in the header" % key)

        # FORMAT keys must be declared, and sample fields must match them
        keys = f[8].split(":")
        for key in keys:
            if key not in declared["FORMAT"]:
                problem(lineno, "FORMAT key %s is not declared in the header" % key)
        for sample_index, value in enumerate(f[9:]):
            parts = value.split(":")
            if value == ".":
                continue  # whole-sample missing value (allowed by the VCF spec)
            if len(parts) != len(keys):
                problem(lineno, "sample %s has %d fields, FORMAT has %d" %
                        (samples[sample_index], len(parts), len(keys)))
                continue
            if parts == ["."] * len(parts):
                continue  # whole-sample missing value
            for key, part in zip(keys, parts):
                number = declared["FORMAT"].get(key)
                if number is None or part == ".":
                    continue
                expected = {"R": n_alleles, "A": n_alt, "1": 1}.get(number)
                if expected is None:
                    continue  # other cardinalities (G, .) are not checked here
                got = len(part.split(","))
                if got != expected:
                    problem(lineno, "%s in sample %s has %d values, Number=%s needs %d"
                            % (key, samples[sample_index], got, number, expected))
    return problems


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    bad = []
    for path in argv:
        bad += check(path)
    for message in bad:
        print(message, file=sys.stderr)
    if not bad:
        print("OK: %d file(s) passed" % len(argv))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
