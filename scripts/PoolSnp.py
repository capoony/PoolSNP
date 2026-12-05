import os
import sys
import time
from optparse import OptionParser, OptionGroup
from maxcov import load_max_cov
from mpileup import MpileupError
import poolsnp_core
import qc
import snpcalling

# Author: Martin Kapun
# edits by  Siyuan Feng

#########################################################   HELP   #########################################################################
usage = """python3 %prog \
      --mpileup data.mpileup \
      --min-cov 10 \
      --max-cov data.cov \
      --min-count 10 \
      --min-freq 0.01 \
      --mis-frac 0.1 \
      --base-quality-threshold 15 \
      --names Kib32,Tam10 \
      --coding 1.8 \
      > output.vcf"""
parser = OptionParser(usage=usage)
helptext = """

H E L P :
_________
"""
group = OptionGroup(parser, helptext)
#########################################################   parameters   #########################################################################

parser.add_option("--mpileup", dest="m", help="A mpileup file")
parser.add_option(
    "--min-cov", dest="minc", help="The minimum coverage threshold: e.g. 10", default=10
)
parser.add_option(
    "--max-cov", dest="max", help="An input file with precomputed coverage thresholds"
)
parser.add_option(
    "--min-count",
    dest="mint",
    help="The minimum number of counts of the alternative allele across all samples pooled",
    default=3,
)
parser.add_option(
    "--min-freq",
    dest="minf",
    help="The minimum Frequency of the alternative allele across all samples pooled",
    default=0.01,
)
parser.add_option(
    "--miss-frac",
    dest="mis",
    help="The minimum Frequency of the alternative allele across all samples pooled",
    default=0.1,
)
parser.add_option(
    "--base-quality-threshold",
    dest="b",
    help="The Base-quality threshold for Qualities encoded in Sanger format (Illumina 1.8 format)",
    default=15,
)
parser.add_option(
    "--names",
    dest="n",
    help="a comma separted list of thenames of all samples in the mpileup file",
)
parser.add_option(
    "--coding", dest="c", help="the Illumina FASTQ quality coding", default=1.8
)
parser.add_option(
    "--allsites",
    dest="AS",
    help="1 if all sites should be report; 0 if only polymorphic sites",
)
parser.add_option(
    "--calling-mode",
    dest="calling_mode",
    default=snpcalling.CORRECTED,
    help="'corrected' (default) or 'legacy' (reproduces PoolSNP v1.05 filtering)",
)
parser.add_option(
    "--bad-sites",
    dest="badsites",
    default=None,
    help="optional output file: per-position library coverage flags (1 = fails coverage); "
    "written in the same pass as the VCF",
)
parser.add_option(
    "--coverage-mode",
    dest="coverage_mode",
    default=snpcalling.RAW,
    help="coverage definition for library filtering: 'raw' (default, reported DEPTH) or 'hq' (canonical high-quality)",
)
parser.add_option(
    "--vcf-format",
    dest="vcf_format",
    default="legacy",
    help="'legacy' (default; GT:RD:AD:DP:FREQ, unchanged for downstream users) or 'standard' "
    "(AD:DP:AF with AD = reference then ALT counts, six-decimal AF, no pseudo-genotype)",
)
parser.add_option(
    "--sync-out",
    dest="syncout",
    default=None,
    help="optional output file: unfiltered A:T:C:G:N:DEL counts per library for every "
    "position, in the PoPoolation2 sync layout (no header; written in the same pass)",
)
parser.add_option(
    "--jobs",
    dest="jobs",
    default=1,
    help="number of worker processes (default 1; output is identical for any value)",
)
parser.add_option(
    "--chunk-lines",
    dest="chunk_lines",
    default=5000,
    help="MPILEUP lines per work unit sent to a worker (default 5000)",
)
parser.add_option(
    "--qc-out",
    dest="qc_out",
    default=None,
    help="optional output file for the QC report (TSV); written only when the run succeeds",
)
parser.add_option(
    "--percentile-method",
    dest="percentile_method",
    default="nearest-rank",
    help="how the maximum-coverage percentile was computed, for the QC report: "
    "'nearest-rank' (default) or 'legacy' (v1.05)",
)
parser.add_option(
    "--report-max-cov",
    dest="report_max_cov",
    default=None,
    help="the maximum-coverage value as the user gave it, for the QC report (the shell passes "
    "this when it replaces a percentile with a threshold file)",
)
parser.add_option_group(group)
(options, args) = parser.parse_args()
snpcalling.validate_modes(options.calling_mode, options.coverage_mode)


################################### functions ######################################


def load_data(x):
    """import data either from a gzipped or or uncrompessed file or from STDIN"""
    import gzip

    if x == "-":
        y = sys.stdin
    elif x.endswith(".gz"):
        y = gzip.open(x, "rt", encoding="latin-1")
    else:
        y = open(x, "r", encoding="latin-1")
    return y


################################## parameters ########################################

if options.vcf_format not in ("legacy", "standard"):
    sys.exit("PoolSnp.py: error: --vcf-format must be 'legacy' or 'standard', got '%s'" % options.vcf_format)

jobs = int(options.jobs)
chunk_lines = int(options.chunk_lines)
if jobs < 1:
    sys.exit("PoolSnp.py: error: --jobs must be at least 1")
if chunk_lines < 1:
    sys.exit("PoolSnp.py: error: --chunk-lines must be at least 1")

minimumcov = int(options.minc)
phred = float(options.c)
# calculate correct PHRED score cutoff: ASCII-pc
pc = 64 if (phred >= 1.0 and phred < 1.8) else 33

############################ get MAX coverage threshold  #############################
# one absolute threshold for all contigs and libraries, or a contig-specific file
absolute_max, maximumcov = load_max_cov(options.max)

cfg = poolsnp_core.Config(
    minimumcov=minimumcov,
    minimumcount=int(options.mint),
    minimumfreq=float(options.minf),
    missfrac=float(options.mis),
    baseqthreshold=int(options.b),
    pc=pc,
    absolute_max=absolute_max,
    maximumcov=maximumcov,
    allsites=options.AS,
    calling_mode=options.calling_mode,
    coverage_mode=options.coverage_mode,
    vcf_format=options.vcf_format,
    write_sync=options.syncout is not None,
)

badsites_out = open(options.badsites, "w") if options.badsites else None
sync_out = open(options.syncout, "w") if options.syncout else None

############################ parse MPILEUP and write output ###########################

library_names = [x for x in (options.n or "").split(",") if x]
qc_counts = qc.QCCounts() if options.qc_out else None
run_started = time.time()
try:
    with load_data(options.m) as handle:
        poolsnp_core.run(handle, cfg, sys.stdout, badsites_out,
                         jobs=jobs, chunk_lines=chunk_lines, sync_out=sync_out,
                         qc=qc_counts)
except MpileupError as error:
    sys.exit("PoolSnp.py: error: " + str(error))
finally:
    if badsites_out is not None:
        badsites_out.close()
    if sync_out is not None:
        sync_out.close()

if options.qc_out:
    # written only after the run succeeded (an error exits above); the shell renames it
    # into place only after the final outputs are complete
    qc.write_report(
        options.qc_out, qc_counts,
        params={
            "calling_mode": options.calling_mode, "coverage_mode": options.coverage_mode,
            "percentile_method": options.percentile_method,
            "vcf_format": options.vcf_format, "min_cov": options.minc,
            "max_cov": options.report_max_cov or options.max, "min_count": options.mint, "min_freq": options.minf,
            "miss_frac": options.mis, "base_quality": options.b, "allsites": options.AS,
            "jobs": jobs,
            "command": os.environ.get("POOLSNP_COMMAND") or " ".join(sys.argv),
        },
        runtimes=[("pass", time.time() - run_started)],
        n_contigs=len(qc_counts.contigs), n_libraries=len(library_names),
        libraries=library_names,
    )
