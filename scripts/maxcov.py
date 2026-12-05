#!/usr/bin/env python3
"""Streaming maximum-coverage estimation for PoolSNP (version 1.1).

The MPILEUP is read once, sequentially. For every contig, one histogram of raw
depths is kept per sequencing library. When the contig ends, the threshold of
each library is the nearest-rank empirical quantile of its histogram, and one
output line is written:

    CONTIG<TAB>threshold_library1,threshold_library2,...

Only the CHROM and DEPTH columns are used (raw coverage). Every MPILEUP position
is counted, including positions with zero depth. Genomic positions that are
absent from the MPILEUP are not added. Positions whose coverage equals the
threshold are retained, so the fraction of positions above a threshold can
differ slightly from the nominal upper-tail probability, because coverage is
discrete.

Positions of each contig must form one contiguous block of the MPILEUP. Contig
names are never used as file names, so any name is accepted.

Input: plain text, gzip or BGZF files (detected from the gzip magic bytes, not
the file name), or standard input ('-'). Standard input is read in one pass.
An optional external decompressor (for example 'pigz -dc -p 4') can replace
Python's gzip module for files.
"""
import argparse
import gzip
import io
import math
import os
import shlex
import subprocess
import sys
from collections import defaultdict
from contextlib import contextmanager
from fractions import Fraction

# Author: Martin Kapun

GZIP_MAGIC = b"\x1f\x8b"
PROGRESS_INTERVAL = 1000000


class MpileupFormatError(ValueError):
    """Raised when an MPILEUP does not match the supported layout."""


def _to_fraction(value):
    """Convert a percentile (float, int, str or Fraction) to an exact Fraction."""
    if isinstance(value, Fraction):
        return value
    if isinstance(value, float):
        # repr gives the shortest decimal string, e.g. 0.7 -> Fraction(7, 10)
        return Fraction(repr(value))
    try:
        return Fraction(str(value))
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"invalid percentile cutoff '{value}'") from None


def parse_percentile(text):
    """Return a percentile cutoff as an exact Fraction in the interval (0, 1]."""
    cutoff = _to_fraction(text)
    if not 0 < cutoff <= 1:
        raise ValueError(
            f"percentile cutoff must satisfy 0 < cutoff <= 1, got '{text}'")
    return cutoff


def parse_absolute_threshold(text):
    """Return an absolute maximum-coverage threshold (a whole number >= 1)."""
    if not text.isdigit() or int(text) < 1:
        raise ValueError(
            f"absolute threshold must be a whole number >= 1, got '{text}'")
    return int(text)


def get_quantile(histogram, cutoff):
    """Return the nearest-rank empirical quantile of a depth histogram.

    histogram maps a depth to the number of positions with that depth. The rank
    is ceil(total * cutoff), computed with exact Fraction arithmetic so that
    floating-point rounding cannot move the rank across an integer boundary.
    """
    fraction = parse_percentile(cutoff)
    total = sum(histogram.values())
    if total == 0:
        raise ValueError("Empty coverage histogram")

    target = math.ceil(total * fraction)
    cumulative = 0
    for depth, count in sorted(histogram.items()):
        cumulative += count
        if cumulative >= target:
            return depth

    raise RuntimeError("Unable to calculate coverage quantile")


def get_legacy_quantile(histogram, cutoff):
    """Historical PoolSNP v1.05 percentile (kept for --legacy-percentile).

    The original code tested the cumulative count before adding the current
    depth, so the returned depth is one bin too high whenever the cutoff falls
    exactly on a bin boundary. Known defect: issue #15. Use only for
    reproducing v1.05 output.
    """
    fraction = parse_percentile(cutoff)
    total = sum(histogram.values())
    if total == 0:
        raise ValueError("Empty coverage histogram")

    cumulative = 0
    last = None
    for depth, count in sorted(histogram.items()):
        last = depth
        if cumulative / float(total) > float(fraction):
            return depth
        cumulative += count
    return last


def read_maxcov_file(path):
    """Read a coverage-threshold file: CONTIG<TAB>threshold,threshold,...

    Lines starting with '#' or 'calculating' are ignored.
    """
    thresholds = {}
    with open(path, "r", encoding="latin-1") as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("calculating"):
                continue
            contig, values = line.rstrip("\r\n").split("\t")
            thresholds[contig] = [int(x) for x in values.split(",")]
    return thresholds


def load_max_cov(value):
    """Interpret a max-cov argument as a coverage file or an absolute threshold.

    Returns (absolute_threshold, thresholds_by_contig). When a file is given,
    the absolute threshold is None; when a whole number is given, the dictionary
    is empty.
    """
    if os.path.isfile(value):
        return None, read_maxcov_file(value)
    try:
        return parse_absolute_threshold(value), {}
    except ValueError:
        raise ValueError(
            f"max-cov '{value}' is neither an existing file nor a whole-number threshold >= 1"
        ) from None



@contextmanager
def open_mpileup(path, decompressor=None):
    """Open an MPILEUP as a latin-1 text stream.

    path '-' reads standard input in one pass. A gzip file is decompressed with
    the external command in decompressor (for example 'pigz -dc -p 4') when one
    is given, otherwise with Python's gzip module. Plain-text input is never
    passed to the external decompressor.
    """
    if path == "-":
        raw = sys.stdin.buffer
        if raw.peek(2)[:2] == GZIP_MAGIC:
            with gzip.open(raw, "rt", encoding="latin-1") as handle:
                yield handle
        else:
            yield io.TextIOWrapper(raw, encoding="latin-1")
        return

    with open(path, "rb") as handle:
        is_gzip = handle.read(2) == GZIP_MAGIC

    if not is_gzip:
        with open(path, "r", encoding="latin-1") as handle:
            yield handle
    elif decompressor:
        command = shlex.split(decompressor) + [path]
        process = subprocess.Popen(command, stdout=subprocess.PIPE)
        consumer_failed = False
        try:
            yield io.TextIOWrapper(process.stdout, encoding="latin-1")
        except BaseException:
            # the consumer's error takes precedence; closing the pipe early can
            # make the decompressor exit non-zero (SIGPIPE), which is not a failure
            consumer_failed = True
            raise
        finally:
            process.stdout.close()
            return_code = process.wait()
            if return_code != 0 and not consumer_failed:
                raise RuntimeError(
                    f"external decompressor '{decompressor}' failed with exit code {return_code}")
    else:
        with gzip.open(path, "rt", encoding="latin-1") as handle:
            yield handle


def count_chunk(first_lineno, lines):
    """Count depths in one chunk of MPILEUP lines (worker function).

    first_lineno: global line number of lines[0], used in error messages.
    Returns a dict:
      runs:        list of [contig, histograms] in order of appearance; consecutive
                   lines of the same contig form one run. Each histogram list has one
                   defaultdict(int) per library.
      libraries:   number of libraries in this chunk (None if the chunk is empty)
      positions:   number of lines counted
      error:       None, or (lineno, message) for the first malformed line; counting
                   stops there and the caller raises.
    The function does no I/O and keeps no state between calls, so it can run in a
    worker process.
    """
    runs = []
    libraries = None
    current = None
    positions = 0
    for offset, line in enumerate(lines):
        lineno = first_lineno + offset
        fields = line.rstrip("\r\n").split("\t")
        n_fields = len(fields)
        chrom = fields[0]
        pos = fields[1] if n_fields > 1 else "?"

        if n_fields < 6 or (n_fields - 3) % 3 != 0:
            return _chunk_result(runs, libraries, positions, (
                lineno,
                f"line {lineno} ({chrom}:{pos}): expected CHROM POS REF followed by "
                f"DEPTH BASES QUAL triplets per library, found {n_fields} columns"))

        n_libraries = (n_fields - 3) // 3
        if libraries is None:
            libraries = n_libraries
        elif n_libraries != libraries:
            return _chunk_result(runs, libraries, positions, (
                lineno,
                f"line {lineno} ({chrom}:{pos}): {n_libraries} libraries found, "
                f"but {libraries} in the first position"))

        if not pos.isdigit():
            return _chunk_result(runs, libraries, positions, (
                lineno, f"line {lineno} ({chrom}:{pos}): POS is not a whole number"))

        depths = fields[3::3]
        bad = None
        for library, depth_text in enumerate(depths):
            if not depth_text.isdigit():
                bad = (
                    f"line {lineno} ({chrom}:{pos}, library {library + 1}): "
                    f"depth '{depth_text}' is not a non-negative integer")
                break
        if bad is not None:
            return _chunk_result(runs, libraries, positions, (lineno, bad))

        if current is None or runs[-1][0] != chrom:
            runs.append([chrom, [defaultdict(int) for _ in range(libraries)]])
            current = chrom
        hists = runs[-1][1]
        for library, depth_text in enumerate(depths):
            hists[library][int(depth_text)] += 1
        positions += 1

    return _chunk_result(runs, libraries, positions, None)


def _chunk_result(runs, libraries, positions, error):
    return {"runs": runs, "libraries": libraries, "positions": positions, "error": error}


def merge_chunks(results, cutoff, quantile):
    """Merge chunk results (in genomic order) into per-contig thresholds.

    results: list of count_chunk() results, in the order of the input file
    Returns a list of (contig, thresholds) in genomic order.
    Raises MpileupFormatError for malformed lines (the first one in file order),
    for a contig that reappears after another contig, for inconsistent library
    counts across chunks, and for empty input.
    """
    contig_order = []        # contigs in the order their first run started
    histograms = {}         # contig -> list of defaultdict(int), one per library
    libraries = None
    current = None
    for result in results:
        if result["error"] is not None:
            raise MpileupFormatError(result["error"][1])
        if result["libraries"] is not None:
            if libraries is None:
                libraries = result["libraries"]
            elif result["libraries"] != libraries:
                raise MpileupFormatError(
                    f"{result['libraries']} libraries found in a later chunk, "
                    f"but {libraries} earlier")
        for contig, hists in result["runs"]:
            if contig == current:
                # the run continues from the previous chunk
                target = histograms[contig]
            elif contig in histograms:
                raise MpileupFormatError(
                    f"contig '{contig}' reappears after other contigs; "
                    "positions of each contig must be contiguous")
            else:
                if libraries is None:
                    # cannot happen for a non-empty run, but never index with None
                    raise MpileupFormatError("MPILEUP contains no positions")
                contig_order.append(contig)
                target = [defaultdict(int) for _ in range(libraries)]
                histograms[contig] = target
            for library, hist in enumerate(hists):
                for depth, count in hist.items():
                    target[library][depth] += count
            current = contig

    if not contig_order:
        raise MpileupFormatError("MPILEUP contains no positions")
    return [(contig, [quantile(h, cutoff) for h in histograms[contig]])
            for contig in contig_order]


def compute_thresholds(lines, cutoff, jobs=1, chunk_lines=20000, legacy_percentile=False):
    """Return [(contig, thresholds)] for an MPILEUP line iterable.

    jobs == 1 counts chunks in the calling process; jobs > 1 counts them in a
    process pool. Chunks are merged in file order, so the result does not depend on
    jobs or chunk_lines. Malformed input raises MpileupFormatError with the same
    message in both cases.
    """
    cutoff = parse_percentile(cutoff)
    quantile = get_legacy_quantile if legacy_percentile else get_quantile

    def chunked():
        """Yield (first_lineno, [lines]) in file order."""
        buf, first = [], 1
        for lineno, line in enumerate(lines, start=1):
            if not buf:
                first = lineno
            buf.append(line)
            if len(buf) >= chunk_lines:
                yield first, buf
                buf = []
        if buf:
            yield first, buf

    if jobs <= 1:
        results = (count_chunk(first, chunk) for first, chunk in chunked())
        return merge_chunks(_stop_at_first_error(results), cutoff, quantile)

    import concurrent.futures

    window = 2 * jobs
    with concurrent.futures.ProcessPoolExecutor(max_workers=jobs) as pool:
        pending = []
        results = []
        for first, chunk in chunked():
            pending.append(pool.submit(count_chunk, first, chunk))
            if len(pending) >= window:
                results.append(pending.pop(0).result())
                if results[-1]["error"] is not None:
                    # stop at the first error in file order; cancel the rest
                    for future in pending:
                        future.cancel()
                    break
        else:
            results.extend(future.result() for future in pending)
            pending = []
    return merge_chunks(results, cutoff, quantile)


def _stop_at_first_error(results):
    """Yield chunk results up to and including the first one with an error."""
    for result in results:
        yield result
        if result["error"] is not None:
            return


def iter_contig_thresholds(lines, cutoff, log=sys.stderr, legacy_percentile=False):
    """Stream MPILEUP lines and yield (contig, thresholds) once per contig.

    lines: iterable of MPILEUP text lines.
    cutoff: upper percentile in (0, 1]; one threshold is returned per library.
    Only the CHROM, POS and DEPTH columns are parsed. One histogram per library
    is held for the current contig and released before the next contig starts.
    Malformed input raises MpileupFormatError with the line number, contig and
    position.
    """
    cutoff = parse_percentile(cutoff)
    quantile = get_legacy_quantile if legacy_percentile else get_quantile
    contig = None
    libraries = None
    histograms = None
    finished = set()
    positions = 0

    for lineno, line in enumerate(lines, start=1):
        fields = line.rstrip("\r\n").split("\t")
        n_fields = len(fields)
        chrom = fields[0]
        pos = fields[1] if n_fields > 1 else "?"

        if n_fields < 6 or (n_fields - 3) % 3 != 0:
            raise MpileupFormatError(
                f"line {lineno} ({chrom}:{pos}): expected CHROM POS REF followed by "
                f"DEPTH BASES QUAL triplets per library, found {n_fields} columns")

        n_libraries = (n_fields - 3) // 3
        if libraries is None:
            libraries = n_libraries
        elif n_libraries != libraries:
            raise MpileupFormatError(
                f"line {lineno} ({chrom}:{pos}): {n_libraries} libraries found, "
                f"but {libraries} in the first position")

        if not pos.isdigit():
            raise MpileupFormatError(
                f"line {lineno} ({chrom}:{pos}): POS is not a whole number")

        if chrom != contig:
            if contig is not None:
                yield contig, [quantile(h, cutoff) for h in histograms]
                finished.add(contig)
                histograms = None
            if chrom in finished:
                raise MpileupFormatError(
                    f"line {lineno}: contig '{chrom}' reappears after other contigs; "
                    "positions of each contig must be contiguous")
            contig = chrom
            histograms = [defaultdict(int) for _ in range(libraries)]

        for library, depth_text in enumerate(fields[3::3]):
            if not depth_text.isdigit():
                raise MpileupFormatError(
                    f"line {lineno} ({chrom}:{pos}, library {library + 1}): "
                    f"depth '{depth_text}' is not a non-negative integer")
            histograms[library][int(depth_text)] += 1

        positions += 1
        if positions % PROGRESS_INTERVAL == 0:
            print(f"{positions} positions processed", file=log)

    if contig is None:
        raise MpileupFormatError("MPILEUP contains no positions")
    yield contig, [quantile(h, cutoff) for h in histograms]


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Calculate per-contig, per-library maximum coverage thresholds "
                    "from an MPILEUP in a single streaming pass.")
    parser.add_argument("--mpileup", required=True,
                        help="MPILEUP file (plain, gzip or BGZF) or '-' for standard input")
    parser.add_argument("--cutoff", required=True,
                        help="upper coverage percentile in (0, 1], e.g. 0.95")
    parser.add_argument("--out", required=True,
                        help="output file with one line per contig")
    parser.add_argument("--legacy-percentile", action="store_true",
                        help="reproduce the v1.05 percentile (check-before-add, issue #15); "
                             "for comparison with the original output only")
    parser.add_argument("--decompressor", default=None,
                        help="optional external command that decompresses gzip input "
                             "to standard output, e.g. 'pigz -dc -p 4'")
    parser.add_argument("--jobs", type=int, default=1,
                        help="worker processes for counting (default 1). The output does "
                             "not depend on this value")
    parser.add_argument("--chunk-lines", type=int, default=20000,
                        help="MPILEUP lines per work unit (default 20000; chosen by benchmark)")
    args = parser.parse_args(argv)
    if args.jobs < 1:
        parser.error("--jobs must be at least 1")
    if args.chunk_lines < 1:
        parser.error("--chunk-lines must be at least 1")

    if args.cutoff.isdigit() and int(args.cutoff) >= 1:
        parser.error("an absolute threshold does not need estimation; "
                     "pass it directly to PoolSnp.py and bad-sites.py")

    try:
        cutoff = parse_percentile(args.cutoff)
    except ValueError as error:
        parser.error(str(error))

    tmp_out = args.out + ".tmp"
    try:
        with open_mpileup(args.mpileup, args.decompressor) as handle:
            thresholds_by_contig = compute_thresholds(
                handle, cutoff, jobs=args.jobs, chunk_lines=args.chunk_lines,
                legacy_percentile=args.legacy_percentile)
        with open(tmp_out, "w", encoding="latin-1") as out:
            for contig, thresholds in thresholds_by_contig:
                out.write(contig + "\t" + ",".join(str(t) for t in thresholds) + "\n")
        os.replace(tmp_out, args.out)
    except (ValueError, RuntimeError, OSError) as error:
        if os.path.exists(tmp_out):
            os.remove(tmp_out)
        print(f"maxcov.py: error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
