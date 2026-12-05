#!/usr/bin/env python3
"""Shared MPILEUP parser for PoolSNP (version 1.1).

Parses the bases column of SAMtools MPILEUP output one character at a time,
without regular expressions, repeated string replacement or whole-string
slicing. The base-quality column is advanced in step with the observations, so
each observation is paired with its own quality character.

Symbols handled (SAMtools mpileup):
  .  reference base, forward strand       ,  reference base, reverse strand
  A C G T  base, forward strand           a c g t  base, reverse strand
  N n      ambiguous base (counted separately, never as a canonical base)
  *  deleted base (placeholder, one quality character)
  #  deleted base on the reverse strand (placeholder, one quality character)
  +N...    insertion of N bases after the previous position (skipped)
  -N...    deletion of N bases after the previous position (skipped)
  >  <     reference skip: counted in DEPTH and has its own quality character,
           but it is not a base, so it is excluded from hq_depth and counts
  ^X       read start; X is the mapping quality (skipped)
  $        read end (skipped, no quality character)

Indel lengths may have several digits. The indel sequence is skipped and is not
counted as observations.

Observation semantics (per library, per position):
  raw_depth   the DEPTH column as reported by SAMtools (not recomputed)
  counts      high-quality A, C, G, T observations (reference matches resolved to REF)
  other       high-quality N observations, plus reference matches when REF is not A/C/G/T
  hq_depth    high-quality canonical A/C/G/T observations: sum(counts) (HQ_DP in prompt section 5.3)
  deletions   deletion placeholders ('*' and '#'), counted regardless of quality
  refskip     reference-skip observations ('>' and '<'), counted regardless of quality
  lowq        base observations below the base-quality threshold

Errors raise MpileupError and name the contig, position and library.
"""

# Author: Martin Kapun

REFERENCE_MATCH = ".,"


class MpileupError(ValueError):
    """Raised when an MPILEUP position cannot be parsed."""


class Observation:
    """Parsed nucleotide information for one library at one position."""

    __slots__ = ("raw_depth", "counts", "other", "deletions", "refskip", "lowq", "hq_depth")

    def __init__(self, raw_depth, counts, other, deletions, refskip, lowq, hq_depth):
        self.raw_depth = raw_depth
        self.counts = counts      # dict A/C/G/T -> high-quality count
        self.other = other        # high-quality N (plus reference matches for non-ACGT REF)
        self.deletions = deletions
        self.refskip = refskip
        self.lowq = lowq
        self.hq_depth = hq_depth


def _where(contig, pos, library):
    return f"{contig}:{pos}, library {library}"


def _empty_observation(raw_depth):
    return Observation(raw_depth, {"A": 0, "C": 0, "G": 0, "T": 0}, 0, 0, 0, 0, 0)


def _fast_counts(bases, quals, ref, raw_depth, base_quality, pc):
    """Observation counts for a plain column, or None when the general loop is needed.

    Applies only when every character is a reference match ('.' or ',') or a canonical base
    ('ACGT' or 'acgt'), there is one quality character per base, and every quality passes.
    For such a column the general loop does exactly this: each base is one observation, a
    reference match counts for the reference base, and nothing is 'other' or low quality.
    Returning None for anything else keeps the general loop as the only authority.
    """
    if len(bases) != raw_depth or len(quals) != raw_depth:
        return None
    if ref not in "ACGT":
        return None
    allowed = set(".,ACGTacgt")
    if any(c not in allowed for c in set(bases)):
        return None
    # the general loop keeps an observation when ord(quality) - pc >= base_quality;
    # any quality below that threshold sends the column to the general loop
    if any(ord(c) - pc < base_quality for c in set(quals)):
        return None
    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    for base in "ACGT":
        counts[base] = bases.count(base) + bases.count(base.lower())
    matches = bases.count(".") + bases.count(",")
    counts[ref] += matches
    total = sum(counts.values())
    return Observation(raw_depth, counts, 0, 0, 0, 0, total)


def parse_library(bases, quals, ref, depth, base_quality, pc=33,
                  contig="?", pos="?", library=0):
    """Parse one library's bases and quality columns at one position.

    bases:        MPILEUP bases column for this library
    quals:        matching base-quality column
    ref:          uppercase reference base at this position
    depth:        DEPTH column for this library (string)
    base_quality: minimum Phred base quality to keep an observation
    pc:           ASCII offset of the quality encoding (33 for Sanger / Illumina 1.8)
    """
    where = _where(contig, pos, library)

    if not depth.isdigit():
        raise MpileupError(f"{where}: depth '{depth}' is not a non-negative integer")
    raw_depth = int(depth)

    # zero coverage: DEPTH 0 with the placeholder '*' (or an empty string) in both
    # columns. A '*' with DEPTH > 0 is a deletion placeholder and is parsed below.
    if raw_depth == 0:
        if bases not in ("*", "") or quals not in ("*", ""):
            raise MpileupError(
                f"{where}: DEPTH 0 but bases '{bases}' and quality '{quals}' are not empty")
        return _empty_observation(0)
    if bases == "":
        raise MpileupError(f"{where}: DEPTH {raw_depth} but the bases column is empty")

    # fast path: a column made only of reference matches and canonical bases, with every
    # quality passing, is counted with str.count. Any other symbol falls through to the loop.
    fast = _fast_counts(bases, quals, ref, raw_depth, base_quality, pc)
    if fast is not None:
        return fast

    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    other = deletions = refskip = lowq = hq_depth = 0
    observations = 0
    q = 0   # index into quals; one quality character per observation
    i = 0   # index into bases
    n = len(bases)
    nq = len(quals)

    while i < n:
        c = bases[i]

        if c == "^":
            # read start: skip '^' and the mapping-quality character that follows
            if i + 1 >= n:
                raise MpileupError(f"{where}: read-start '^' without mapping quality")
            i += 2
            continue

        if c == "$":
            # read end: no observation and no quality character
            i += 1
            continue

        if c == "+" or c == "-":
            # indel: decimal length, then that many characters are skipped
            j = i + 1
            while j < n and bases[j] in DIGITS:
                j += 1
            if j == i + 1:
                raise MpileupError(f"{where}: indel '{c}' without a length")
            end = j + int(bases[i + 1:j])
            if end > n:
                raise MpileupError(f"{where}: indel runs past the end of the bases string")
            i = end
            continue

        is_observation = (c in REFERENCE_MATCH or c in CANONICAL or
                          c in CANONICAL_LOWER or c in AMBIGUOUS or
                          c in DELETION_PLACEHOLDERS or c in REFERENCE_SKIP)
        if not is_observation:
            raise MpileupError(f"{where}: unexpected character '{c}' in bases string")

        if q >= nq:
            raise MpileupError(f"{where}: bases and qualities are out of sync")
        observations += 1
        passes = ord(quals[q]) - pc >= base_quality
        q += 1
        i += 1

        if c in DELETION_PLACEHOLDERS:
            deletions += 1
            continue
        if c in REFERENCE_SKIP:
            refskip += 1
            continue
        if not passes:
            lowq += 1
            continue
        if c in REFERENCE_MATCH:
            if ref in counts:
                counts[ref] += 1
                hq_depth += 1
            else:
                other += 1
        elif c in AMBIGUOUS:
            other += 1
        else:
            counts[c.upper()] += 1
            hq_depth += 1

    if q != nq:
        raise MpileupError(
            f"{where}: {nq} quality characters but {q} observations in bases string")
    if observations != raw_depth:
        raise MpileupError(
            f"{where}: DEPTH {raw_depth} but {observations} observations in bases string")

    return Observation(raw_depth, counts, other, deletions, refskip, lowq, hq_depth)

CANONICAL = "ACGT"
CANONICAL_LOWER = "acgt"
AMBIGUOUS = "Nn"
DELETION_PLACEHOLDERS = "*#"
REFERENCE_SKIP = "<>"
DIGITS = "0123456789"
