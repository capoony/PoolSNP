#!/usr/bin/env python3
"""SNP-calling logic for PoolSNP (version 1.1).

Two explicitly distinguished calling modes (prompt section 5.4):

corrected (default)
    1. parse each library (shared parser, scripts/mpileup.py);
    2. apply the coverage-mode definition of library coverage (raw or hq);
    3. mark libraries failing the min/max coverage or the deletion criteria as
       missing; they contribute no alleles to discovery;
    4. evaluate the allowed fraction of missing libraries;
    5. aggregate allele counts over valid libraries only;
    6. filter alleles with a denominator fixed before filtering (order independent);
    7. report polymorphic positions.

legacy
    Reproduces the historical behaviour: allele counts of all libraries are
    pooled first; the allele filter removes entries while recalculating the
    denominator (order dependent); coverage is evaluated on the retained alleles.
    Known defects are kept only in this mode and are documented.

Coverage modes (section 5.3):
    raw  RAW_DP: the reported MPILEUP DEPTH column
    hq   HQ_DP:  canonical A/C/G/T observations with base quality >= threshold

RETAINED_DP is the number of observations for alleles retained after global
allele filtering. It is never used for library inclusion in corrected mode.
"""

# Author: Martin Kapun

CORRECTED = "corrected"
LEGACY = "legacy"
RAW = "raw"
HQ = "hq"
CALLING_MODES = (CORRECTED, LEGACY)
COVERAGE_MODES = (RAW, HQ)

BASES = ("A", "C", "G", "T")


def validate_modes(calling_mode, coverage_mode):
    """Raise ValueError for unknown mode names."""
    if calling_mode not in CALLING_MODES:
        raise ValueError(f"unknown calling mode '{calling_mode}'; use one of {CALLING_MODES}")
    if coverage_mode not in COVERAGE_MODES:
        raise ValueError(f"unknown coverage mode '{coverage_mode}'; use one of {COVERAGE_MODES}")


def library_coverage(obs, coverage_mode):
    """Return the coverage used for library filtering: RAW_DP or HQ_DP."""
    if coverage_mode == RAW:
        return obs.raw_depth
    if coverage_mode == HQ:
        return obs.hq_depth
    raise ValueError(f"unknown coverage mode '{coverage_mode}'")


def filter_alleles(allele_counts, min_count, min_freq):
    """Return alleles passing the global thresholds, with a fixed denominator.

    The total is computed once before filtering, so the result does not depend
    on dictionary insertion order or on which alleles were already removed.
    """
    total_depth = sum(allele_counts.values())
    if total_depth <= 0:
        return {}
    return {
        allele: count
        for allele, count in allele_counts.items()
        if count >= min_count and count / total_depth >= min_freq
    }


def filter_alleles_legacy(allele_counts, min_count, min_freq):
    """Historical filter: deletes entries while recalculating the denominator.

    Reproduces PoolSnp.py v1.05 lines 192-197 exactly. Used only in legacy mode.
    The result depends on the order of the dictionary, which is a known defect.
    """
    retained = dict(allele_counts)
    for allele, count in list(retained.items()):
        total = sum(retained.values())
        if count < min_count or count / float(total) < min_freq:
            del retained[allele]
    return retained


def library_missing(obs, min_cov, max_cov, coverage_mode):
    """True if a library fails the minimum or maximum coverage filter.

    Zero raw depth always counts as missing, as in the original code.
    """
    if obs.raw_depth == 0:
        return True
    cov = library_coverage(obs, coverage_mode)
    return cov < min_cov or cov > max_cov


def bad_site_row(chrom, pos, flags):
    """Return the bad-site line for one position, or None if it is not reported.

    flags: list of 0/1 per library, 1 when the library fails coverage.
    Same rule as the original bad-sites.py: a position is reported when its flags
    are mixed (at least one library passes and one fails) or when every library
    fails. A position where all libraries pass is not reported.
    """
    if not flags:
        return None
    if len(set(flags)) == 1 and flags[0] == 0:
        return None
    return f"{chrom}\t{pos}\t" + "".join(str(f) for f in flags)


def call_corrected(libraries, ref, min_cov, max_cov, min_count, min_freq,
                   miss_frac, coverage_mode):
    """Corrected SNP calling for one position (prompt section 5.2 steps 1-10).

    libraries: list of Observation objects, one per library, in MPILEUP order
    max_cov:   per-library maximum coverage thresholds (same order)

    Returns a dict with:
      missing           list of bool, True for libraries excluded from discovery
      missing_fraction  fraction of libraries classified as missing
      alleles           global allele counts over valid libraries, after filtering
      polymorphic       True when a non-reference allele passes all global thresholds
      site_fails_missing  True when missing_fraction > miss_frac
    Missing libraries contribute no allele counts to discovery.
    """
    n = len(libraries)
    missing = [library_missing(obs, min_cov, max_cov[j], coverage_mode)
               for j, obs in enumerate(libraries)]
    totals = {base: 0 for base in BASES}
    for j, obs in enumerate(libraries):
        if missing[j]:
            continue
        for base in BASES:
            totals[base] += obs.counts[base]

    present = {base: count for base, count in totals.items() if count}
    alleles = filter_alleles(present, min_count, min_freq)
    missing_fraction = sum(missing) / float(n) if n else 0.0
    polymorphic = any(base != ref for base in alleles)
    return {
        "missing": missing,
        "missing_fraction": missing_fraction,
        "alleles": alleles,
        "polymorphic": polymorphic,
        "site_fails_missing": missing_fraction > miss_frac,
    }


def call_legacy(libraries, ref, min_cov, max_cov, min_count, min_freq,
                miss_frac, coverage_mode=RAW):
    """Legacy SNP calling (PoolSnp.py v1.05 order), kept for reproducibility.

    All libraries are pooled first. The allele filter is the order-dependent
    legacy filter. Coverage is then evaluated on the retained alleles of each
    library; libraries that fail are missing. Only the per-library retained
    depth (RETAINED_DP) is used, as in the original code.
    """
    n = len(libraries)
    pooled = {base: 0 for base in BASES}
    for obs in libraries:
        for base in BASES:
            pooled[base] += obs.counts[base]
    present = {base: count for base, count in pooled.items() if count}
    alleles = filter_alleles_legacy(present, min_count, min_freq)

    missing = []
    for j, obs in enumerate(libraries):
        retained_dp = sum(obs.counts[b] for b in alleles)
        missing.append(retained_dp < min_cov or retained_dp > max_cov[j]
                       or obs.raw_depth == 0)
    missing_fraction = sum(missing) / float(n) if n else 0.0
    polymorphic = any(base != ref for base in alleles)
    return {
        "missing": missing,
        "missing_fraction": missing_fraction,
        "alleles": alleles,
        "polymorphic": polymorphic,
        "site_fails_missing": missing_fraction > miss_frac,
    }
