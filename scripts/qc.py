"""Quality-control counters for PoolSNP (prompt section 12).

Every counter is incremented by the same decision that writes the VCF or bad-site
row (poolsnp_core.process_line), so the report cannot disagree with the output.
Counters are merged in the same order as the output rows, so the report does not
depend on --jobs.

Site-level outcomes (one row per position) are mutually exclusive: each position
has exactly one outcome, recorded in the order the filters are applied.
Filter-level counts (failing coverage, failing missing-data, ...) overlap, because
one position can fail several filters; they are reported separately and documented
as such in the report itself.
"""

# Author: Martin Kapun

# site-level outcomes, mutually exclusive
OUT_MALFORMED = "malformed"
OUT_NOT_REPORTED = "not_reported"  # on a contig without a threshold, or not in a sync-only run
OUT_FAILED_MISSING = "failed_missing_data"  # too many libraries missing (miss-frac)
OUT_MONOMORPHIC = "monomorphic"  # no alternative allele passes the global filters
OUT_BIALLELIC = "biallelic_snp"  # one ALT allele
OUT_MULTIALLELIC = "multiallelic_snp"  # two or more ALT alleles
SITE_OUTCOMES = (OUT_MALFORMED, OUT_NOT_REPORTED, OUT_FAILED_MISSING, OUT_MONOMORPHIC,
                 OUT_BIALLELIC, OUT_MULTIALLELIC)

FILTER_COUNTERS = ("fail_coverage", "fail_deletion", "fail_missing", "fail_min_count",
                   "fail_min_freq")

VERSION = "1.1.0"

# A run that meets malformed input stops at the first bad position (exit 7, no final
# output, see PoolSnp.py), so a written report always has malformed = 0. The field is kept
# so the report states the count explicitly; a non-zero value could only come from a
# future mode that continues past bad input.
REPORT_NOTE_MALFORMED = (
    "a run with malformed input stops at the first bad position and writes no report; "
    "malformed = 0 in every written report")


class QCCounts:
    """Counts for one worker or for the whole run. Plain attributes, cheap to pickle."""

    def __init__(self):
        self.positions = 0  # MPILEUP lines read (blank lines excluded)
        self.outcomes = {name: 0 for name in SITE_OUTCOMES}
        # overlapping filter counts: a position may appear in several
        self.fail_coverage = 0  # at least one library fails min/max coverage
        self.fail_deletion = 0  # at least one library has deletion placeholders
        self.fail_missing = 0  # missing fraction above miss-frac
        self.fail_min_count = 0  # an alt allele fails min-count
        self.fail_min_freq = 0  # an alt allele fails min-freq
        # library-level, per library position in MPILEUP order
        self.lib_missing = []
        self.lib_raw_depth_sum = []
        self.lib_valid_sites = []
        self.lib_evaluated = []  # positions where the library was evaluated (reportable contigs)
        self.contigs = set()  # contigs with at least one reportable position

    def ensure_libraries(self, n):
        while len(self.lib_missing) < n:
            self.lib_missing.append(0)
            self.lib_raw_depth_sum.append(0)
            self.lib_valid_sites.append(0)
            self.lib_evaluated.append(0)

    def merge(self, other):
        self.positions += other.positions
        for name in SITE_OUTCOMES:
            self.outcomes[name] += other.outcomes[name]
        for name in FILTER_COUNTERS:
            setattr(self, name, getattr(self, name) + getattr(other, name))
        self.ensure_libraries(len(other.lib_missing))
        for j in range(len(other.lib_missing)):
            self.lib_missing[j] += other.lib_missing[j]
            self.lib_raw_depth_sum[j] += other.lib_raw_depth_sum[j]
            self.lib_valid_sites[j] += other.lib_valid_sites[j]
            self.lib_evaluated[j] += other.lib_evaluated[j]
        self.contigs |= other.contigs
        return self


def write_report(path, counts, params, runtimes, n_contigs, n_libraries, libraries):
    """Write the QC report as TSV with three labelled sections.

    Section columns: section, metric, value, scope, note.
      scope = site    one row per position (mutually exclusive outcomes sum to positions)
      scope = filter  overlapping counts: one position can fail several filters
      scope = library per-library value; library is the sample name
      scope = run     parameters, runtimes and software identity
    """
    rows = []

    def add(section, metric, value, scope, note="", library=""):
        rows.append((section, metric, value, scope, note, library))

    add("site", "input_positions", counts.positions, "site", "MPILEUP lines read")
    add("site", "processed_contigs", len(counts.contigs), "site",
        "contigs with at least one reportable position")
    add("site", "sequencing_libraries", n_libraries, "site", "libraries per position")
    add("site", "malformed_positions", 0, "site", REPORT_NOTE_MALFORMED)
    valid = counts.positions - counts.outcomes[OUT_MALFORMED]
    add("site", "valid_positions", valid, "site", "positions that were parsed")
    for name in (OUT_NOT_REPORTED, OUT_FAILED_MISSING, OUT_MONOMORPHIC,
                 OUT_BIALLELIC, OUT_MULTIALLELIC):
        add("site", "outcome_" + name, counts.outcomes[name], "site",
            "exactly one outcome per position")
    reported = counts.outcomes[OUT_BIALLELIC] + counts.outcomes[OUT_MULTIALLELIC]
    add("site", "reported_snps", reported, "site",
        "biallelic plus multiallelic positions with an alternative allele")
    add("filter", "positions_failing_coverage", counts.fail_coverage, "filter",
        "at least one library below min-cov or above max-cov; overlaps other filters")
    add("filter", "positions_with_deletion_placeholders", counts.fail_deletion, "filter",
        "at least one library has '*' or '#' placeholders; informational, not a rejection rule")
    add("filter", "positions_failing_missing_data", counts.fail_missing, "filter",
        "missing fraction above miss-frac; overlaps other filters")
    add("filter", "positions_failing_min_count", counts.fail_min_count, "filter",
        "an allele was dropped by min-count; overlaps other filters")
    add("filter", "positions_failing_min_freq", counts.fail_min_freq, "filter",
        "an allele was dropped by min-freq; overlaps other filters")

    for j, name in enumerate(libraries):
        missing = counts.lib_missing[j] if j < len(counts.lib_missing) else 0
        valid_sites = counts.lib_valid_sites[j] if j < len(counts.lib_valid_sites) else 0
        evaluated = counts.lib_evaluated[j] if j < len(counts.lib_evaluated) else 0
        frac = (missing / float(evaluated)) if evaluated else 0.0
        mean_raw = (counts.lib_raw_depth_sum[j] / float(evaluated)) if evaluated else 0.0
        add("library", "positions_evaluated", evaluated, "library",
            "positions on contigs with a threshold", name)
        add("library", "missing_fraction", "%.6f" % frac, "library",
            "positions_missing / positions_evaluated", name)
        add("library", "positions_missing", missing, "library", "", name)
        add("library", "positions_valid", valid_sites, "library", "", name)
        add("library", "mean_raw_depth", "%.4f" % mean_raw, "library",
            "mean DEPTH over positions_evaluated", name)

    for key in ("calling_mode", "coverage_mode", "percentile_method", "vcf_format",
                "min_cov", "max_cov", "min_count", "min_freq", "miss_frac",
                "base_quality", "allsites", "jobs", "command"):
        add("run", "param_" + key, params.get(key, ""), "run")
    add("run", "software", "PoolSNP " + VERSION, "run")
    for stage, seconds in runtimes:
        add("run", "runtime_seconds_" + stage, "%.3f" % seconds, "run")

    with open(path, "w", encoding="latin-1") as handle:
        handle.write("section\tmetric\tvalue\tscope\tnote\tlibrary\n")
        for row in rows:
            handle.write("\t".join(str(x) for x in row) + "\n")
