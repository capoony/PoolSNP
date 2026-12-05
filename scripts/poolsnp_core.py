#!/usr/bin/env python3
"""Per-position SNP calling and output for PoolSNP (version 1.1).

process_line() takes one MPILEUP line and the run configuration and returns
the VCF record (or None) and the bad-site row (or None). It has no side effects,
so it can run in worker processes and its output can be ordered afterwards.

The logic is the same as the Stage 5 PoolSnp.py body; Stage 6 only moved it
into a function. Output is byte-identical to the Stage 5 implementation.
"""

# Author: Martin Kapun

from collections import defaultdict as d

import qc as qc_module
import snpcalling
import sync_output
from mpileup import parse_library


class Config:
    """Settings shared by all workers. Plain attributes, so it pickles cheaply."""

    def __init__(self, minimumcov, minimumcount, minimumfreq, missfrac,
                 baseqthreshold, pc, absolute_max, maximumcov,
                 allsites, calling_mode, coverage_mode, vcf_format="legacy", write_sync=False):
        self.write_sync = write_sync
        self.vcf_format = vcf_format
        self.minimumcov = minimumcov
        self.minimumcount = minimumcount
        self.minimumfreq = minimumfreq
        self.missfrac = missfrac
        self.baseqthreshold = baseqthreshold
        self.pc = pc
        self.absolute_max = absolute_max
        self.maximumcov = maximumcov
        self.allsites = allsites
        self.calling_mode = calling_mode
        self.coverage_mode = coverage_mode


def process_line(line, cfg, qc=None):
    """Process one MPILEUP line.

    Returns (vcf_record, badsite_row, sync_row). Any of them may be None:
      vcf_record  is None when the site is not reported
      badsite_row is None when the site is not reported as a bad site
      sync_row    is None unless cfg.write_sync is set (see sync_output.py)
    qc: optional qc.QCCounts. When given, the decision made here is also counted.
        Counting never changes the returned values.
    Raises MpileupError for malformed input (the caller decides how to report it).
    """
    if len(line.split("\t")) < 2:
        return None, None, None

    k = line[:-1].split("\t")
    CHR, POS, REF = k[:3]
    libraries = [tuple(k[i:i + 3]) for i in range(3, len(k), 3)]
    if qc is not None:
        qc.positions += 1
        qc.ensure_libraries(len(libraries))

    # only keep chromosomal arms with a maximum coverage threshold. The sync output
    # needs no threshold, so sites on other contigs are still parsed when it is on.
    reportable = cfg.absolute_max is not None or CHR in cfg.maximumcov
    if not reportable and not cfg.write_sync:
        if qc is not None:
            qc.outcomes[qc_module.OUT_NOT_REPORTED] += 1
        return None, None, None

    libobs = [parse_library(libraries[j][1], libraries[j][2], REF, libraries[j][0],
                            cfg.baseqthreshold, cfg.pc, contig=CHR, pos=POS, library=j + 1)
              for j in range(len(libraries))]
    sync = sync_output.sync_row(CHR, POS, REF, libobs) if cfg.write_sync else None
    if not reportable:
        if qc is not None:
            qc.outcomes[qc_module.OUT_NOT_REPORTED] += 1
        return None, None, sync

    if cfg.absolute_max is not None:
        maxcovs = [cfg.absolute_max] * len(libraries)
    else:
        maxcovs = cfg.maximumcov[CHR]

    alleles = d(lambda: d(int))
    for j, obs in enumerate(libobs):
        for base, count in obs.counts.items():
            if count:
                alleles[j][base] += count

    flags = [1 if snpcalling.library_missing(o, cfg.minimumcov, maxcovs[j], cfg.coverage_mode)
             else 0
             for j, o in enumerate(libobs)]
    badsite = snpcalling.bad_site_row(CHR, POS, flags)
    if qc is not None:
        _count_libraries(qc, libobs, flags, cfg, maxcovs, CHR)

    result = None
    if cfg.calling_mode == snpcalling.CORRECTED:
        result = snpcalling.call_corrected(
            libobs, REF, cfg.minimumcov, maxcovs, cfg.minimumcount, cfg.minimumfreq,
            cfg.missfrac, cfg.coverage_mode)
        totalalleles = d(int, result["alleles"])
        if qc is not None:
            _count_corrected(qc, result, libobs, REF, cfg)
        if cfg.allsites == "0" and not result["polymorphic"]:
            if qc is not None:
                qc.outcomes[qc_module.OUT_FAILED_MISSING if result["site_fails_missing"]
                            else qc_module.OUT_MONOMORPHIC] += 1
            return None, badsite, sync
    else:
        pooled = d(int)
        for j in range(len(libraries)):
            for base, count in alleles[j].items():
                pooled[base] += count
        totalalleles = d(int, snpcalling.filter_alleles_legacy(
            dict(pooled), cfg.minimumcount, cfg.minimumfreq))
        if cfg.allsites == "0" and len(totalalleles) < 2:
            if qc is not None:
                qc.outcomes[qc_module.OUT_MONOMORPHIC] += 1
            return None, badsite, sync

    record = format_record(CHR, POS, REF, libraries, alleles, totalalleles,
                           result, maxcovs, cfg)
    if qc is not None:
        _count_outcome(qc, record, result, totalalleles, REF, cfg)
    return record, badsite, sync


def _count_libraries(qc, libobs, flags, cfg, maxcovs, CHR):
    """Library-level and overlapping per-site counts (see qc.py).

    Called only for positions on contigs with a threshold, so every library here was
    evaluated. The per-library denominator is therefore lib_evaluated.
    """
    qc.ensure_libraries(len(libobs))
    qc.contigs.add(CHR)
    if any(flags):
        qc.fail_coverage += 1
    if any(o.deletions for o in libobs):
        qc.fail_deletion += 1
    for j, obs in enumerate(libobs):
        qc.lib_evaluated[j] += 1
        qc.lib_missing[j] += flags[j]
        qc.lib_raw_depth_sum[j] += obs.raw_depth
        if not flags[j]:
            qc.lib_valid_sites[j] += 1


def _count_corrected(qc, result, libobs, REF, cfg):
    """Overlapping filter counts for corrected calling: missing data and allele filters."""
    if result["site_fails_missing"]:
        qc.fail_missing += 1
    # alleles present before the global filters that are dropped by them
    totals = {base: 0 for base in snpcalling.BASES}
    for j, obs in enumerate(libobs):
        if result["missing"][j]:
            continue
        for base in snpcalling.BASES:
            totals[base] += obs.counts[base]
    present = {base: c for base, c in totals.items() if c}
    dropped_count = dropped_freq = False
    total_depth = sum(present.values())
    for base, c in present.items():
        if base == REF or base in result["alleles"]:
            continue
        if c < cfg.minimumcount:
            dropped_count = True
        elif total_depth > 0 and c / total_depth < cfg.minimumfreq:
            dropped_freq = True
    if dropped_count:
        qc.fail_min_count += 1
    if dropped_freq:
        qc.fail_min_freq += 1


def _count_outcome(qc, record, result, totalalleles, REF, cfg):
    """Site outcome for a written record.

    A site that fails the missing-data filter is counted as such even when it is
    written (allsites=1), because that is the reason it has no SNP. Otherwise the
    outcome follows the number of ALT alleles.
    """
    alts = [a for a in totalalleles if a != REF]
    if result is not None and result["site_fails_missing"]:
        qc.outcomes[qc_module.OUT_FAILED_MISSING] += 1
    elif not alts:
        qc.outcomes[qc_module.OUT_MONOMORPHIC] += 1
    elif len(alts) == 1:
        qc.outcomes[qc_module.OUT_BIALLELIC] += 1
    else:
        qc.outcomes[qc_module.OUT_MULTIALLELIC] += 1


def standard_sample(alleleh, ALT, REF, missing):
    """Standards-compliant sample field for one pooled library (section 8).

    Format: AD:DP:AF   (no GT: a pool is not a diploid individual)
      AD  Number=R   reference count, then one count per ALT allele; absent alleles are 0
      DP  Number=1   sum of AD (the library's retained observations)
      AF  Number=A   ALT count / DP, one value per ALT, six decimals
    A missing library is written as '.' in every field, which is distinct from a valid
    library with zero counts (numeric 0 values).
    """
    if missing:
        return "."
    # format_record puts a '.' placeholder in ALT when there is no alternative allele;
    # it is not an allele, so it gets no count (AD then has one value: the reference)
    real_alt = [a for a in ALT if a != "."]
    counts = [alleleh.get(REF, 0)] + [alleleh.get(a, 0) for a in real_alt]
    DP = sum(counts)
    if not real_alt:
        af = []
    elif DP == 0:
        af = ["."] * len(real_alt)
    else:
        af = ["%.6f" % (alleleh.get(a, 0) / float(DP)) for a in real_alt]
    fields = [",".join(str(c) for c in counts), str(DP)]
    if af:
        fields.append(",".join(af))  # no AF field when there is no ALT allele (AF is Number=A)
    return ":".join(fields)


def format_record(CHR, POS, REF, libraries, alleles, totalalleles, result, maxcovs, cfg):
    """Build the VCF line for one position, or None if the site is filtered out.

    Same output code as the Stage 5 PoolSnp.py.
    """
    ALT = []
    for i in ["A", "T", "C", "G"]:
        if i == REF:
            continue
        if i not in totalalleles:
            continue
        ALT.append(i)
    if ALT == []:
        ALT.append(".")

    ADP = sum(totalalleles.values()) / len(libraries)
    samplelist = []
    miss = 0
    NC = 0

    standard = cfg.vcf_format == "standard"
    missing_text = "." if standard else "./.:.:.:.:."

    for j in range(len(libraries)):
        if j not in alleles:
            samplelist.append(missing_text)
            miss += 1
            continue

        alleleh = alleles[j]
        for k, v in alleleh.copy().items():
            if k != REF and k not in ALT:
                del alleleh[k]
        GT, AD, RD, FREQ = [], [], 0, []
        DP = sum(alleleh.values())

        if cfg.calling_mode == snpcalling.CORRECTED:
            library_missing = result["missing"][j]
        else:
            library_missing = DP < cfg.minimumcov or DP > maxcovs[j]
        if library_missing:
            samplelist.append(missing_text)
            miss += 1
            continue

        if standard:
            # empty library (no retained alleles): same missing marker, not a zero count
            if len(alleleh) == 0:
                NC += 1
                samplelist.append(missing_text)
                miss += 1
            else:
                samplelist.append(standard_sample(alleleh, ALT, REF, missing=False))
            continue

        if "*" in alleleh or len(alleleh) == 0:
            NC += 1
            samplelist.append("./.:.:.:.:.")
            miss += 1
            continue

        if len(alleleh) == 1 and REF in alleleh:
            samplelist.append("0/0:" + str(DP) + ":0:" + str(DP) + ":0.0")
            continue

        at = 0
        if len(alleleh) == 1:
            for i in range(len(ALT)):
                if ALT[i] in alleleh:
                    samplelist.append(
                        str(i + 1) + "/" + str(i + 1) + ":0:" + str(DP) + ":" + str(DP) + ":1.0")
                    at = 1
                    continue
        if at == 1:
            continue

        if REF in alleleh:
            GT.append(0)
        for i in range(len(ALT)):
            if ALT[i] in alleleh:
                GT.append(i + 1)
                AD.append(alleleh[ALT[i]])
                RD = DP - sum(AD)
                FREQ.append(round(alleleh[ALT[i]] / float(sum(alleleh.values())), 2))

        samplelist.append(
            "/".join([str(x) for x in GT]) + ":" + str(RD) + ":"
            + ",".join([str(x) for x in AD]) + ":" + str(DP) + ":"
            + ",".join([str(x) for x in FREQ]))

    if cfg.allsites == "0":
        if miss / float(len(libraries)) > cfg.missfrac:
            return None

    if standard:
        # ADP in the standard form: mean DP over the libraries that are not missing
        # (the legacy value divides by all libraries and is kept only for compatibility)
        valid_dp = [int(s.split(":")[1]) for s in samplelist if s != "."]
        adp = (sum(valid_dp) / float(len(valid_dp))) if valid_dp else 0.0
        return (CHR + "\t" + POS + "\t.\t" + REF + "\t" + ",".join(ALT)
                + "\t.\t.\tADP=" + ("%.2f" % adp) + ";NC=" + str(NC)
                + "\t" + ("AD:DP:AF" if ALT != ["."] else "AD:DP") + "\t" + "\t".join(samplelist))
    return (CHR + "\t" + POS + "\t.\t" + REF + "\t" + ",".join(ALT)
            + "\t.\t.\tADP=" + str(ADP) + ";NC=" + str(NC)
            + "\tGT:RD:AD:DP:FREQ\t" + "\t".join(samplelist))


# ---------------------------------------------------------------- chunked driver

_WORKER_CFG = None


def _init_worker(cfg):
    """Pool initializer: store the configuration once per worker process."""
    global _WORKER_CFG
    _WORKER_CFG = cfg


def _process_chunk(lines, with_qc=False):
    """Process a list of MPILEUP lines in a worker.

    Returns (vcf_rows, bs_rows, sync_rows), or (vcf_rows, bs_rows, sync_rows, qc_counts)
    when with_qc is set. Counts are per chunk, so they are merged in submission order.
    """
    vcf_rows = []
    bs_rows = []
    sync_rows = []
    counts = qc_module.QCCounts() if with_qc else None
    for line in lines:
        record, badsite, sync = process_line(line, _WORKER_CFG, counts)
        if record is not None:
            vcf_rows.append(record)
        if badsite is not None:
            bs_rows.append(badsite)
        if sync is not None:
            sync_rows.append(sync)
    if with_qc:
        return vcf_rows, bs_rows, sync_rows, counts
    return vcf_rows, bs_rows, sync_rows


def iter_chunks(handle, chunk_lines):
    """Yield lists of at most chunk_lines lines, preserving genomic order."""
    chunk = []
    for line in handle:
        chunk.append(line)
        if len(chunk) >= chunk_lines:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def run(handle, cfg, vcf_out, bs_out, jobs=1, chunk_lines=5000, max_outstanding=None,
        sync_out=None, qc=None):
    """Process the MPILEUP in order and write VCF, bad-site and sync rows.

    jobs == 1 runs in the calling process (no multiprocessing overhead).
    jobs > 1 runs chunks in a multiprocessing.Pool. Results come back in
    submission order (Pool.imap), so output is identical for any jobs value.
    At most max_outstanding chunks are queued at once, which bounds memory.
    Worker exceptions propagate to the caller; nothing is written after one.
    sync_out receives one row per position when cfg.write_sync is set.
    qc: optional qc.QCCounts. Per-chunk counts are merged into it in submission
        order, so the totals do not depend on jobs.

    Returns the number of VCF records written.
    """
    written = 0
    with_qc = qc is not None

    def absorb(result):
        nonlocal written
        if with_qc:
            vcf_rows, bs_rows, sync_rows, counts = result
            qc.merge(counts)
        else:
            vcf_rows, bs_rows, sync_rows = result
        written += _write(vcf_rows, bs_rows, sync_rows, vcf_out, bs_out, sync_out)

    if jobs <= 1:
        _init_worker(cfg)
        for chunk in iter_chunks(handle, chunk_lines):
            absorb(_process_chunk(chunk, with_qc))
        return written

    import multiprocessing

    if max_outstanding is None:
        max_outstanding = 2 * jobs
    with multiprocessing.Pool(jobs, initializer=_init_worker, initargs=(cfg,)) as pool:
        # Sliding window: at most max_outstanding chunks are submitted and not yet
        # written. Results are taken in submission order, so output order is the
        # genomic order regardless of which worker finishes first.
        pending = []
        for chunk in iter_chunks(handle, chunk_lines):
            pending.append(pool.apply_async(_process_chunk, (chunk, with_qc)))
            if len(pending) >= max_outstanding:
                absorb(pending.pop(0).get())
        for result in pending:
            absorb(result.get())
    return written


def _write(vcf_rows, bs_rows, sync_rows, vcf_out, bs_out, sync_out):
    for row in vcf_rows:
        vcf_out.write(row + "\n")
    if bs_out is not None:
        for row in bs_rows:
            bs_out.write(row + "\n")
    if sync_out is not None:
        for row in sync_rows:
            sync_out.write(row + "\n")
    return len(vcf_rows)
