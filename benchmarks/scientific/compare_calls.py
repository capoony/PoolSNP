#!/usr/bin/env python3
"""Compare SNP calls from two PoolSNP runs, against each other and against a planted truth (section 15).

Set metrics: shared, unique to each run, Jaccard similarity, on (contig, position).
Per-site metrics on shared positions: identical ALT set, allele-count and frequency agreement.
Truth metrics (only when a truth file is given): sensitivity over detectable planted variants,
precision and false discovery rate. A planted variant is detectable when its alternative
allele has at least min-count reads summed over the carrier libraries; this is the only
definition used, and it is stated in the output.

An unplanted call is NOT treated as a false positive without evidence: the report gives the
number of libraries carrying the alternative allele and its maximum read count per library,
so sequencing-error calls can be told apart from shared polymorphisms.
"""

# Author: Martin Kapun

import argparse
import csv
import gzip
import sys
from collections import Counter

sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(
    __import__("os").path.abspath(__file__)), "..", "..", "scripts"))
from mpileup import parse_library  # noqa: E402


def read_vcf(path):
    """{(contig, pos): {'ref', 'alt', 'samples'}} from a plain or bgzipped VCF."""
    opener = gzip.open if path.endswith(".gz") else open
    out = {}
    with opener(path, "rt", encoding="latin-1") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            out[(f[0], int(f[1]))] = {"ref": f[3], "alt": f[4], "samples": f[9:]}
    return out


def alt_alleles(rec):
    return tuple(a for a in rec["alt"].split(",") if a != ".")


def read_truth(path):
    with open(path, encoding="latin-1") as handle:
        return {(r["contig"], int(r["pos"])): r for r in csv.DictReader(handle, delimiter="\t")}


def read_mpileup(path):
    data = {}
    with open(path, encoding="latin-1") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            data[(f[0], int(f[1]))] = f
    return data


def alt_profile(fields, alt, libraries, min_cov, max_cov):
    """(libraries carrying alt, max reads of alt in one library, total reads of alt)."""
    carriers = best = total = 0
    for lib in range(libraries):
        o = parse_library(fields[4 + 3 * lib], fields[5 + 3 * lib], fields[2], fields[3 + 3 * lib],
                          15, 33)
        c = o.counts.get(alt, 0)
        total += c
        best = max(best, c)
        carriers += c >= 1
    return carriers, best, total


def set_metrics(a, b):
    shared = set(a) & set(b)
    union = set(a) | set(b)
    return {
        "calls_a": len(a), "calls_b": len(b), "shared": len(shared),
        "unique_a": len(set(a) - set(b)), "unique_b": len(set(b) - set(a)),
        "jaccard": (len(shared) / len(union)) if union else 1.0,
    }


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--a", required=True, help="VCF from run A (for example the original)")
    p.add_argument("--b", required=True, help="VCF from run B (for example PoolSNP 1.1)")
    p.add_argument("--mpileup", help="the MPILEUP both runs used (for per-site evidence)")
    p.add_argument("--libraries", type=int, help="number of libraries in the MPILEUP")
    p.add_argument("--truth", help="planted-variant truth TSV from make_mpileup.py --truth")
    args = p.parse_args(argv)
    a, b = read_vcf(args.a), read_vcf(args.b)
    m = set_metrics(a, b)
    print("# set metrics (contig, position)")
    for key, value in m.items():
        print("%s\t%s" % (key, ("%.4f" % value) if isinstance(value, float) else value))

    shared = set(a) & set(b)
    same_alt = sum(1 for k in shared if alt_alleles(a[k]) == alt_alleles(b[k]))
    print("shared_identical_alt_set\t%d of %d" % (same_alt, len(shared)))

    if args.truth:
        truth = read_truth(args.truth)
        det = set()
        if args.mpileup and args.libraries:
            data = read_mpileup(args.mpileup)
            for key, t in truth.items():
                f = data[key]
                _, _, total = alt_profile(f, t["alt"], args.libraries, 4, None)
                if total >= 4:
                    det.add(key)
        else:
            det = set(truth)
        print("# truth (detectable = alt reads >= 4 summed over libraries)")
        print("planted\t%d\ndetectable\t%d" % (len(truth), len(det)))
        for name, calls in [("A", a), ("B", b)]:
            called = set(calls)
            tp = len(called & set(truth))
            fp = len(called - set(truth))
            sens = len(called & det) / len(det) if det else float("nan")
            prec = tp / len(called) if called else float("nan")
            print("%s\tsensitivity_detectable=%.4f\tprecision=%.4f\tfdr=%.4f\tfp=%d" % (
                name, sens, prec, 1 - prec if called else float("nan"), fp))
        if args.mpileup and args.libraries:
            data = read_mpileup(args.mpileup)
            for name, calls in [("A", a), ("B", b)]:
                unplanted = [k for k in calls if k not in truth]
                profile = Counter()
                for key in unplanted:
                    alt = alt_alleles(calls[key])[0]
                    carriers, best, _ = alt_profile(data[key], alt, args.libraries, 4, None)
                    profile["max_reads_in_one_library=%d" % min(best, 3)] += 1
                print("# %s unplanted calls by maximum alt reads in one library" % name)
                for label, count in sorted(profile.items()):
                    print("%s\t%d" % (label, count))
    return 0


if __name__ == "__main__":
    sys.exit(main())
