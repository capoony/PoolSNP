#!/bin/bash

## strict mode: exit on errors, unset variables and failures inside pipelines
## (every optional option is initialised near the top, so set -u does not fire on normal runs)
set -euo pipefail

## PoolSNP

## Author: Martin Kapun
## test if Shell is indeed BASH

# Specify the scripts/ directory
SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS_DIR="$SCRIPTS_DIR/scripts"

###############################################
######### READ COMMANDLINE ARGUMENTS ##########
###############################################

POOLSNP_VERSION=1.1.0
## the command as the user typed it, for the QC report
POOLSNP_COMMAND="$0 $*"
export POOLSNP_COMMAND

## every option is initialised before use, so that set -u (strict mode) can be enabled;
## an empty value means "not given", and the defaults are applied after argument parsing
mpileup=""; out=""; ref=""; names=""; mac=""; mic=""; mico=""; mif=""; mis=""; bq=""
jobs=""; BS=""; wsync=""; AS=""; calling=""; covmode=""; legacyperc=""; vcffmt=""

## print help and version, then stop before any work starts
usage() {
  cat <<'USAGE'
PoolSNP 1.1.0: SNP calling from pooled-sequencing MPILEUP files

Usage: bash PoolSNP.sh key=value [key=value ...]

Required:
  mpileup=FILE        input MPILEUP (plain or gzip)
  output=PREFIX       output prefix; files are PREFIX.vcf.gz, PREFIX_BS.txt.gz, ...
  reference=FILE      reference FASTA (a .fai index is created if samtools is present)
  names=A,B,C         comma-separated library names, in MPILEUP column order
  max-cov=VALUE       maximum coverage: a percentile (e.g. 0.95), an absolute
                      integer, or a precomputed threshold file

Optional:
  min-cov=INT         minimum coverage per library (default 10)
  min-count=INT       minimum alternative allele count (default 20)
  min-freq=FLOAT      minimum alternative allele frequency (default 0.01)
  miss-frac=FLOAT     maximum fraction of libraries that may be missing (default 0.1)
  base-quality=INT    minimum base quality (default 15)
  jobs=INT            worker processes used for SNP calling (default 1)
  allsites=0|1        report non-polymorphic sites too (default 0); alias: all-sites=
  badsites=0|1        write the bad-sites file (default 1); alias: BS=
  write-sync=0|1      also write the unfiltered sync file (default 0)
  calling-mode=corrected|legacy          (default corrected)
  coverage-mode=raw|hq                   (default raw)
  legacy-percentile=0|1                  reproduce the v1.05 percentile (default 0)
  vcf-format=legacy|standard             (default legacy)

Other:
  --help, -h          show this help
  --version           show the version
USAGE
}

for i in "$@"; do
  case $i in
    --help|-h)
      usage
      exit 0
      ;;
    --version)
      echo "PoolSNP $POOLSNP_VERSION"
      exit 0
      ;;
  esac
done

for i in "$@"
do
  case $i in
    mpileup=*)
      mpileup="${i#*=}"
      ;;
    reference=*)
      ref="${i#*=}"
      ;;
    min-cov=*)
      mic="${i#*=}"
      ;;
    max-cov=*)
      mac="${i#*=}"
      ;;
    min-count=*)
      mico="${i#*=}"
      ;;
    min-freq=*)
      mif="${i#*=}"
      ;;
    miss-frac=*)
      mis="${i#*=}"
      ;;
    base-quality=*)
      bq="${i#*=}"
      ;;
    names=*)
      names="${i#*=}"
      ;;
    jobs=*)
      jobs="${i#*=}"
      ;;
    output=*)
      out="${i#*=}"
      ;;
    calling-mode=*)
      calling="${i#*=}"
      ;;
    coverage-mode=*)
      covmode="${i#*=}"
      ;;
    legacy-percentile=*)
      legacyperc="${i#*=}"
      ;;
    vcf-format=*)
      vcffmt="${i#*=}"
      ;;
    badsites=*|BS=*)
      BS="${i#*=}"
      ;;
    write-sync=*)
      wsync="${i#*=}"
      ;;
    allsites=*|all-sites=*)
      AS="${i#*=}"
      ;;
    *)
      # reject unknown keys: a misspelt option was silently ignored before (for example min_cov=)
      echo "unknown option '$i' (run bash PoolSNP.sh --help for the list of options)" >&2
      exit 11
      ;;
  esac
done

###############################################
######## GNU parallel is no longer required ###
###############################################
###############################################
######## TEST IF ALL PARAMETERS ARE SET #######
###############################################

## resolve user paths against the caller's directory before the script changes
## into its own directory (a relative output= was previously written into the repository)
abspath() {
  case "$1" in
    /*) printf '%s\n' "$1" ;;
    '') printf '\n' ;;
    *) printf '%s/%s\n' "$PWD" "$1" ;;
  esac
}
mpileup=$(abspath "${mpileup}")
ref=$(abspath "${ref}")
out=$(abspath "${out}")
if [ -n "$mac" ] && ! [[ $mac =~ ^[0-9.]+$ ]] && [ -e "$mac" ]; then mac=$(abspath "$mac"); fi

mpileup=${mpileup}
out=${out}
ref=${ref}
names=${names}

help='''
********************************
************ HELP **************
********************************


PoolSNP v. 1.05 - 13/11/2017

A typcial command line looks like this:

sh ~/PoolSNP.sh \
  mpileup=~/input.mpileup \       ## The input mpileup
output=~/output \               ## The output prefix
reference=~/reference.fa \      ## The reference FASTA file
names=sample1,sample2,sample3 \ ## A comma separated list of samples names according to the order in the mpileup file
min-cov=10 \                    ## sample-wise minimum coverage
max-cov=0.95 \                    ## Either the maximum coverage percentile to be computed or an input file
min-count=20 \                  ## minimum alternative allele count across all populations pooled
min-freq=0.001 \                ## minimum alternative allele frequency across all populations pooled
miss-frac=0.1 \                 ## maximum allowed fraction of samples not fullfilling all parameters
base-quality 15 \               ## minimum base quality for every nucleotide
jobs=10                         ## number of parallel jobs/cores used for the SNP calling

Please see below, which parameter is missing:
*******************************
'''

## bgzip writes the compressed outputs; check it before any work starts
if ! command -v bgzip >/dev/null 2>&1; then echo "bgzip is missing: install htslib (bgzip and tabix) and put it in PATH" >&2; exit 10; fi

if [ -z "$mpileup" ]; then echo "$help\nmpileup=~/input.mpileup is missing: The full path to the input mpileup needs to be specified" >&2; exit 1 ; fi
if [ -z "$out" ]; then echo "$help\noutput=~/output is missing: The full path to the output file prefix needs to be defined. The script will automatically append file extensions" >&2; exit 2 ; fi
if [ -z "$names" ]; then echo "$help\nComma separated list of names correpsonding to the samples in the mpileup file" >&2; exit 3; fi
if [ -z "$ref" ]; then echo "$help\nThe full path to the reference FASTA genome is missing" >&2; exit 3; fi
if [ -z "$mac" ]; then echo "$help\nEither provide an upper quantile cutoff (e.g. 0.95 to exclude all reads lager than the 95% coverage percentile) or input file" >&2; exit 4; fi
if [ -z "$mic" ]; then mic=10; fi
if [ -z "$mis" ]; then mis=0.1; fi
if [ -z "$mif" ]; then mif=0.01; fi
if [ -z "$mico" ]; then mico=20; fi
if [ -z "$bq" ]; then bq=15; fi
if [ -z "$jobs" ]; then jobs=1; fi
if [ -z "$BS" ]; then BS=1; fi
if [ -z "$wsync" ]; then wsync=0; fi
case "$wsync" in 0|1) ;; *) echo "write-sync must be 0 or 1, got '$wsync'" >&2; exit 8 ;; esac
if [ -z "$AS" ]; then AS=0; fi
if [ -z "$calling" ]; then calling=corrected; fi
if [ -z "$covmode" ]; then covmode=raw; fi
if [ -z "$legacyperc" ]; then legacyperc=0; fi
if [ -z "$vcffmt" ]; then vcffmt=legacy; fi
case "$vcffmt" in legacy|standard) ;; *) echo "vcf-format must be 'legacy' or 'standard', got '$vcffmt'" >&2; exit 6 ;; esac
case "$calling" in corrected|legacy) ;; *) echo "calling-mode must be 'corrected' or 'legacy', got '$calling'" >&2; exit 6 ;; esac
case "$covmode" in raw|hq) ;; *) echo "coverage-mode must be 'raw' or 'hq', got '$covmode'" >&2; exit 6 ;; esac
case "$legacyperc" in 0|1) ;; *) echo "legacy-percentile must be 0 or 1, got '$legacyperc'" >&2; exit 6 ;; esac

## numeric options are checked here, before any output is created, so that a bad value
## fails with a clear message instead of a later, generic calculation error
isint() { [[ $1 =~ ^[0-9]+$ ]]; }
isnum() { [[ $1 =~ ^[0-9]*\.?[0-9]+$ ]]; }
isbit() { [[ $1 = 0 || $1 = 1 ]]; }
if ! isint "$mic"; then echo "min-cov must be a whole number >= 0, got '$mic'" >&2; exit 6; fi
if ! isint "$mico"; then echo "min-count must be a whole number >= 0, got '$mico'" >&2; exit 6; fi
if ! isnum "$mif" || ! awk -v x="$mif" 'BEGIN{exit !(x>=0 && x<=1)}'; then echo "min-freq must be between 0 and 1, got '$mif'" >&2; exit 6; fi
if ! isnum "$mis" || ! awk -v x="$mis" 'BEGIN{exit !(x>=0 && x<=1)}'; then echo "miss-frac must be between 0 and 1, got '$mis'" >&2; exit 6; fi
if ! isint "$bq"; then echo "base-quality must be a whole number >= 0, got '$bq'" >&2; exit 6; fi
if ! isint "$jobs" || [ "$jobs" -lt 1 ]; then echo "jobs must be a whole number >= 1, got '$jobs'" >&2; exit 6; fi
if ! isbit "$BS"; then echo "badsites must be 0 or 1, got '$BS'" >&2; exit 6; fi
if ! isbit "$AS"; then echo "allsites must be 0 or 1, got '$AS'" >&2; exit 6; fi
if [ ! -f "$mpileup" ]; then echo "mpileup file not found: '$mpileup'" >&2; exit 1; fi
if [ ! -s "$ref" ]; then echo "reference FASTA not found or empty: '$ref'" >&2; exit 3; fi
if [ -f "$mac" ]; then
  :
elif isnum "$mac" && awk -v x="$mac" 'BEGIN{exit !(x>0 && x<=1)}'; then
  :
elif isint "$mac" && [ "$mac" -ge 1 ]; then
  :
else
  echo "max-cov must be a percentile in (0,1], a whole number >= 1, or an existing threshold file; got '$mac'" >&2; exit 4
fi

## change to home directory of scripts
BASEDIR=$(dirname $0)
cd $BASEDIR

## replace commas with tabs of name list
new=$(echo $names | tr ',' '\t')

## one run per output prefix: an atomic mkdir takes the lock, and only the run that
## created it removes it on exit (a second run with the same output= stops here, untouched)
if ! mkdir "$out.lock" 2>/dev/null; then
  echo "another PoolSNP run is writing to $out (lock $out.lock exists); choose a different output= or remove the lock if that run has died" >&2
  exit 12
fi
LOCK_HELD=1
## the lock is released without changing the exit status: a cleanup failure must not turn a success into a failure
release_lock() {
  if [ "${LOCK_HELD:-0}" = 1 ]; then rmdir "$out.lock" 2>/dev/null || true; fi
}
trap release_lock EXIT

## create temporary directory
mkdir -p $out/temp

###############################################
############### CREATE VCF HEADER #############
###############################################

## create VCF header (scripts/write_vcf_header.py: valid Number values, contig lines,
## plain ##PoolSNP_ run settings; the FORMAT definitions follow vcf-format)
REF_FAI="$ref.fai"
if [ ! -s "$REF_FAI" ] && command -v samtools >/dev/null 2>&1; then
  samtools faidx "$ref" 2>/dev/null || true
fi
if [ ! -s "$REF_FAI" ]; then
  echo "WARNING: no reference index $REF_FAI; the VCF header will have no contig lines" >&2
  REF_FAI=""
fi

python3 "$SCRIPTS_DIR/write_vcf_header.py" \
--out $out/temp/header.txt \
--ref "$REF_FAI" \
--reference-path "$ref" \
--samples "$names" \
--vcf-format $vcffmt \
--min-cov $mic \
--max-cov "$mac" \
--min-count $mico \
--min-freq $mif \
--miss-frac $mis \
--base-quality $bq \
--calling-mode $calling \
--coverage-mode $covmode \
--percentile-method $([ "$legacyperc" = 1 ] && echo legacy || echo nearest-rank) || { echo "could not write the VCF header" >&2; exit 8; }

###############################################
#### calculate max coverage when necessary ####
###############################################

# a whole number is an absolute maximum coverage threshold and a file is a precomputed threshold file; both bypass the calculation
# otherwise $mac is a percentile (e.g. 0.95) and the maximum coverage threshold of each chromosomal arm and sample is calculated in a single streaming pass
if ! [ -f $mac ] && ! [[ $mac =~ ^[0-9]+$ ]]

then

echo "Max coverage percentile $mac calculation started"
echo "*********************"
echo ""

## one streaming pass over the mpileup (see scripts/maxcov.py); no intermediate files
## use pigz for decompression when it is installed, otherwise Python's gzip module
DECOMP=""
if command -v pigz >/dev/null 2>&1; then DECOMP="pigz -dc -p $jobs"; fi

LEGACYFLAG=""
if [ "$legacyperc" = 1 ]; then LEGACYFLAG="--legacy-percentile"; fi

python3 "$SCRIPTS_DIR/maxcov.py" --mpileup "$mpileup" --cutoff "$mac" --out "$out-cov-$mac.txt" --jobs $jobs ${DECOMP:+--decompressor "$DECOMP"} $LEGACYFLAG || { echo "maximum coverage calculation failed" >&2; exit 5; }

echo "done"
echo ""

## once the calulations are done, point to the new coverage cutoff file
MAX_COV_INPUT="$mac"
mac=$out-cov-$mac.txt

fi

###############################################
################## RUN POOLSNP ################
###############################################

echo "PoolSNP started"
echo "*********************"
echo ""

## one PoolSnp.py run: the Python driver splits the mpileup into chunks and processes
## them in --jobs worker processes. Output is written in genomic order and does not
## depend on the number of jobs. Bad-site rows are written in the same pass when BS=1.
BSARG=""
if [[ $BS = 1 ]]
then
BSARG="--bad-sites $out.bs.tmp"
fi

## optional unfiltered allele counts (sync), written in the same pass when write-sync=1
SYNCARG=""
if [[ $wsync = 1 ]]
then
SYNCARG="--sync-out $out.sync.tmp"
fi

## final outputs are written under temporary names and renamed only after success
rm -f $out.vcf.tmp $out.bs.tmp $out.sync.tmp

## PoolSnp.py reads plain and gzip input directly
python3 "$SCRIPTS_DIR/PoolSnp.py" \
--mpileup "$mpileup" \
--min-cov $mic \
--max-cov $mac \
--min-freq $mif \
--miss-frac $mis \
--min-count $mico \
--base-quality-threshold $bq \
--names "$names" \
--allsites $AS \
--calling-mode $calling \
--coverage-mode $covmode \
--vcf-format $vcffmt \
--jobs $jobs \
$BSARG \
$SYNCARG \
--qc-out $out.qc.tmp \
--percentile-method $([ "$legacyperc" = 1 ] && echo legacy || echo nearest-rank) \
--report-max-cov "${MAX_COV_INPUT:-$mac}" \
> $out.vcf.tmp || RUN_STATUS=$?

## with set -e a failing command exits before a later $? check, so the status is captured here
RUN_STATUS=${RUN_STATUS:-0}
if [ $RUN_STATUS -ne 0 ]; then
  echo "PoolSNP failed (exit $RUN_STATUS): no final output was written" >&2
  rm -rf $out/temp $out.vcf.tmp $out.bs.tmp $out.sync.tmp $out.qc.tmp $out.vcf.gz $out\_BS.txt.gz $out\_sync.txt.gz $out\_qc.tsv
  rmdir $out 2>/dev/null || true
  exit 7
fi

## remove every final and temporary output; used by all failure paths after this point.
## the coverage file $out-cov-*.txt is kept on failure: it is a reusable input (max-cov=FILE)
## NOTE: must be defined after RUN_STATUS is read: a function definition resets $? to 0
fail_final() {
  echo "$2" >&2
  rm -rf $out/temp $out.vcf.tmp $out.bs.tmp $out.sync.tmp $out.qc.tmp $out.vcf.gz $out\_BS.txt.gz $out\_sync.txt.gz $out\_qc.tsv
  rmdir $out 2>/dev/null || true
  exit $1
}

echo "done"
echo ""

###############################################
##### write final outputs and remove temp files
###############################################

## VCF: header + records, BGZF-compressed (tabix-indexable)
cat $out/temp/header.txt $out.vcf.tmp | bgzip -c > $out.vcf.gz || fail_final 9 "bgzip failed: could not write $out.vcf.gz"
rm -f $out.vcf.tmp

if [[ $BS = 1 ]]
then
echo "BadSites written in the same pass"
echo "*********************"
echo ""
bgzip -c $out.bs.tmp > $out\_BS.txt.gz || fail_final 9 "bgzip failed: could not write $out\_BS.txt.gz"
rm -f $out.bs.tmp
echo "done"
echo ""
fi

if [[ $wsync = 1 ]]
then
echo "Unfiltered allele counts (sync) written in the same pass"
echo "*********************"
echo ""
bgzip -c $out.sync.tmp > $out\_sync.txt.gz || fail_final 9 "bgzip failed: could not write $out\_sync.txt.gz"
rm -f $out.sync.tmp
echo "done"
echo ""
fi

## QC report: written by PoolSnp.py under a temporary name; moved into place last, so that
## a failed run never leaves a report next to missing outputs (same-directory rename is atomic)
mv $out.qc.tmp $out\_qc.tsv || fail_final 9 "could not write the QC report $out\_qc.tsv"

rm -r $out/temp
