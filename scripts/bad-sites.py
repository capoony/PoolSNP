import sys
from collections import defaultdict as d
from optparse import OptionParser, OptionGroup
import gzip
from maxcov import load_max_cov
from mpileup import MpileupError, parse_library
import snpcalling

# Author: Martin Kapun

#########################################################   HELP   #########################################################################
usage = """python3 %prog \
      --mpileup data.mpileup \
      --min-cov 10 \
      --max-cov data.cov \
      --min-count 10 \
      --min-freq 0.01 \
      --base-quality-threshold 15 \
      --names name1,name2 \
      --coding 1.8 \
      > output.vcf"""
parser = OptionParser(usage=usage)
helptext = """

H E L P :
_________

Print a string of 0 (not passing all critera) and 1 (passing all critera), where the position refers to the position in the MPILUP file for each SNP separately
"""
group = OptionGroup(parser, helptext)
#########################################################   parameters   #########################################################################

parser.add_option("--mpileup", dest="m", help="A mpileup file")
parser.add_option("--min-cov", dest="minc",
                  help="The minimum coverage threshold: e.g. 10", default=10)
parser.add_option("--max-cov", dest="max",
                  help="An input file with precomputed coverage thresholds")
parser.add_option("--base-quality-threshold", dest="b",
                  help="The Base-quality threshold for Qualities encoded in Sanger format (Illumina 1.8 format)", default=15)
parser.add_option("--coding", dest="c",
                  help="the Illumina FASTQ quality coding", default=1.8)

parser.add_option(
    "--coverage-mode",
    dest="coverage_mode",
    default=snpcalling.RAW,
    help="coverage definition, must match PoolSnp.py: 'raw' (default) or 'hq'",
)
parser.add_option_group(group)
(options, args) = parser.parse_args()
snpcalling.validate_modes(snpcalling.CORRECTED, options.coverage_mode)


################################### functions ######################################

def load_data(x):
    ''' import data either from a gzipped or or uncrompessed file or from STDIN'''
    if x == "-":
        y = sys.stdin
    elif x.endswith(".gz"):
        y = gzip.open(x, "rt", encoding="latin-1")
    else:
        y = open(x, "r", encoding="latin-1")
    return y


def keywithmaxvalue(D):
    ''' This function resturns the key for the maximum value in a dictionary'''
    newhash = d(list)
    for k, v in D.items():
        newhash[v].append(k)
    return newhash[max(newhash.keys())]


def splitter(l, n):
    ''' This generator function returns equally sized cunks of an list'''
    # credit: Meric Lieberman, 2012
    i = 0
    chunk = l[:n]
    while chunk:
        yield chunk
        i += n
        chunk = l[i:i + n]


################################## parameters ########################################


data = options.m
minimumcov = int(options.minc)
baseqthreshold = int(options.b)
phred = float(options.c)


############################ calculate PHRED cutoff  #############################

# calculate correct PHRED score cutoff: ASCII-pc

if phred >= 1.0 and phred < 1.8:
    pc = 64
else:
    pc = 33

############################ get MAX coverage threshold  #############################
# one absolute threshold for all contigs and libraries, or a contig-specific file
absolute_max, maximumcov = load_max_cov(options.max)
# print maximumcov
############################ parse MPILEUP ###########################################

# parse mpileup and store alternative alleles:

for line in load_data(data):
    if len(line.split("\t")) < 2:
        continue

    k = line[:-1].split('\t')
    CHR, POS, REF = k[:3]

    # only keep chromosomal arms with maximum coverage threshold
    if absolute_max is None and CHR not in maximumcov:
        # print CHR
        continue

    div = list(splitter(k, 3))
    libraries = div[1:]
    # per-library maximum coverage: absolute threshold or contig-specific values
    if absolute_max is not None:
        maxcovs = [absolute_max] * len(libraries)
    else:
        maxcovs = maximumcov[CHR]
    # loop through libraries
    totalalleles = d(int)
    alleles = d(lambda: d(int))
    covtest = []

    for j in range(len(libraries)):
        # quality filtering, read markers, indels, deletions and reference skips are
        # handled by the shared parser in scripts/mpileup.py
        try:
            obs = parse_library(
                libraries[j][1],
                libraries[j][2],
                REF,
                libraries[j][0],
                baseqthreshold,
                pc,
                contig=CHR,
                pos=POS,
                library=j + 1,
            )
        except MpileupError as error:
            sys.exit("bad-sites.py: error: " + str(error))
        # the same library coverage definition as PoolSnp.py (raw or hq; section 5.3)
        if snpcalling.library_missing(obs, minimumcov, maxcovs[j], options.coverage_mode):
            covtest.append(1)
        else:
            covtest.append(0)
    if len(set(covtest)) != 1:
        print(CHR + "\t" + POS + "\t" + "".join([str(x) for x in covtest]))
        continue
    if len(set(covtest)) == 1 and covtest[0] == 1:
        print(CHR + "\t" + POS + "\t" + "".join([str(x) for x in covtest]))
        continue
