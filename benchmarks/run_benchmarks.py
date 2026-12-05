#!/usr/bin/env python3
"""Reproducible PoolSNP benchmark runner (section 14).

Generates the synthetic datasets (benchmarks/make_mpileup.py), checks each one with the shared
parser, runs each configuration several times under /usr/bin/time -v, and writes one TSV row
per run. Summaries report the median and range over repeats; a failed run is kept in the table
and excluded from every timing statistic.

The machine is shared, so every repeat is recorded with the 1-minute load average at its start.
Nothing here is a claim about performance until the rows exist: the table is the result.
"""

# Author: Martin Kapun

import argparse
import hashlib
import json
import os
import statistics
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import timing  # noqa: E402  (needs the sys.path lines above)
from mpileup import parse_library  # noqa: E402

GENERATOR = os.path.join(HERE, "make_mpileup.py")
SHELL = os.path.join(ROOT, "PoolSNP.sh")

# Dataset sizes are chosen for the hardware (256 cores, 2 GB RAM, shared with other users):
# 'small' finishes in seconds; 'medium' and 'large' are run only when requested.
DATASETS = {
    "small": {"positions": 20000, "libraries": 10, "contigs": 2},
    "medium": {"positions": 200000, "libraries": 25, "contigs": 10},
    "large": {"positions": 1000000, "libraries": 50, "contigs": 50},
}
DATASET_DEFAULTS = {
    "mean_coverage": 30.0, "coverage_cv": 0.3, "snp_density": 0.01,
    "error_rate": 0.005, "missing_rate": 0.02, "indel_frequency": 0.01, "seed": 1,
}


def dataset_spec(name):
    """The full parameter set of a named dataset (defaults filled in)."""
    if name not in DATASETS:
        raise SystemExit("unknown dataset '%s'; choose from %s" % (name, sorted(DATASETS)))
    spec = dict(DATASETS[name])
    spec.update(DATASET_DEFAULTS)
    spec["name"] = name
    return spec


def generator_args(spec, out):
    return [sys.executable, GENERATOR, "--out", out,
            "--positions", str(spec["positions"]), "--libraries", str(spec["libraries"]),
            "--contigs", str(spec["contigs"]), "--mean-coverage", str(spec["mean_coverage"]),
            "--coverage-cv", str(spec["coverage_cv"]), "--snp-density", str(spec["snp_density"]),
            "--error-rate", str(spec["error_rate"]), "--missing-rate", str(spec["missing_rate"]),
            "--indel-frequency", str(spec["indel_frequency"]), "--seed", str(spec["seed"])]


def md5_of(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_average():
    try:
        return os.getloadavg()[0]
    except OSError:
        return None


def verify_dataset(path, spec):
    """Every line must parse with the shared parser; the count must match the request."""
    positions = 0
    with open(path, encoding="latin-1") as handle:
        for line in handle:
            k = line.rstrip("\n").split("\t")
            for lib in range(spec["libraries"]):
                parse_library(k[4 + 3 * lib], k[5 + 3 * lib], k[2], k[3 + 3 * lib], 15, 33,
                              contig=k[0], pos=k[1], library=lib + 1)
            positions += 1
    if positions != spec["positions"]:
        raise SystemExit("dataset has %d positions, expected %d" % (positions, spec["positions"]))
    return positions


def make_dataset(spec, data_dir):
    """Generate a dataset once (reused if it exists with the same parameters), then verify it."""
    os.makedirs(data_dir, exist_ok=True)
    path = os.path.join(data_dir, "%s.mpileup" % spec["name"])
    params_path = path + ".params.json"
    if os.path.exists(path) and os.path.exists(params_path):
        with open(params_path) as handle:
            if json.load(handle) == spec:
                return path
    r = subprocess.run(generator_args(spec, path), capture_output=True, text=True, check=False)
    if r.returncode != 0:
        raise SystemExit("dataset generation failed: " + r.stderr)
    verify_dataset(path, spec)
    with open(params_path, "w") as handle:
        json.dump(spec, handle, indent=2, sort_keys=True)
    return path


# ------------------------------------------------------------- configurations


def contig_names(spec):
    """The contig names the generator uses: chr1..chrN (one source for data and reference)."""
    return ["chr%d" % (i + 1) for i in range(spec["contigs"])]


def write_reference(spec, data_dir):
    """Write a FASTA whose contig names match the dataset; return its path.

    The original PoolSNP takes its contig list from the reference, so the reference and the
    dataset must agree. Otherwise the original silently writes empty thresholds and no records.
    """
    path = os.path.join(data_dir, "%s.fa" % spec["name"])
    names = contig_names(spec)
    base, extra = divmod(spec["positions"], spec["contigs"])
    lengths = [base + (1 if i < extra else 0) for i in range(spec["contigs"])]
    with open(path, "w") as handle:
        for name, length in zip(names, lengths):
            handle.write(">%s\n%s\n" % (name, "A" * length))
    subprocess.run(["samtools", "faidx", path], check=True, capture_output=True)
    return path


def library_names(count):
    """Sample names, one per library, in MPILEUP column order."""
    return ",".join("L%d" % (i + 1) for i in range(count))


def shell_args(mpileup, reference, output, jobs, libraries, extra=()):
    """Arguments for PoolSNP.sh with the standard test thresholds."""
    return ["bash", SHELL, "mpileup=%s" % mpileup, "reference=%s" % reference,
            "names=" + library_names(libraries), "max-cov=0.95",
            "min-cov=4", "min-count=4", "min-freq=0.01", "miss-frac=0.5", "jobs=%d" % jobs,
            "allsites=0", "output=%s" % output, *extra]


def original_args(mpileup, reference, output, jobs, libraries):
    """Original PoolSNP v1.05 (commit 0197a5c, extracted to ORIGINAL_DIR).

    ensure_original() must have run first; it is called by the runner before any original run.
    """
    return ["bash", os.path.join(ORIGINAL_DIR, "PoolSNP.sh"), "mpileup=%s" % mpileup,
            "reference=%s" % reference, "names=" + library_names(libraries), "max-cov=0.95", "min-cov=4",
            "min-count=4", "min-freq=0.01", "miss-frac=0.5", "jobs=%d" % jobs,
            "allsites=0", "output=%s" % output]


# the original code is extracted from git into this directory by ensure_original()
ORIGINAL_COMMIT = "0197a5c"
ORIGINAL_DIR = os.path.join(ROOT, "benchmarks", "_original_v1.05")


def ensure_original():
    """Extract the v1.05 source from git (the working tree is not modified)."""
    if os.path.exists(os.path.join(ORIGINAL_DIR, "PoolSNP.sh")):
        return ORIGINAL_DIR
    os.makedirs(ORIGINAL_DIR, exist_ok=True)
    archive = subprocess.run(["git", "-C", ROOT, "archive", ORIGINAL_COMMIT],
                             capture_output=True, check=False)
    if archive.returncode != 0:
        raise SystemExit("could not extract the original code from git: "
                         + archive.stderr.decode(errors="replace"))
    subprocess.run(["tar", "-x", "-C", ORIGINAL_DIR], input=archive.stdout, check=True)
    return ORIGINAL_DIR


def configurations(mpileup, reference, libraries, output_root, jobs_list):
    """Yield (label, argv, jobs) for every configuration in the comparison."""
    for jobs in jobs_list:
        out = os.path.join(output_root, "pool_j%d" % jobs)
        yield ("poolsnp11_corrected", shell_args(mpileup, reference, out, jobs, libraries), jobs)
        yield ("poolsnp11_legacy", shell_args(mpileup, reference, out + "_legacy", jobs, libraries,
                                              ["calling-mode=legacy", "legacy-percentile=1"]), jobs)
        yield ("poolsnp11_hq", shell_args(mpileup, reference, out + "_hq", jobs, libraries,
                                          ["coverage-mode=hq"]), jobs)
        yield ("original_v1.05", original_args(mpileup, reference, out + "_orig", jobs, libraries), jobs)


def summarise(values):
    """Median and range of the successful repeats; None when there are none."""
    values = [v for v in values if v is not None]
    if not values:
        return None, None, None
    return statistics.median(values), min(values), max(values)


# ------------------------------------------------------------- running the matrix

# configuration label -> whether its records are expected to equal the original's records
SAME_OUTPUT_AS_ORIGINAL = {
    "poolsnp11_corrected": False,  # corrected calling changes results (Stage 4 and 5)
    "poolsnp11_legacy": True,  # legacy mode with legacy-percentile=1 reproduces v1.05 records
    "poolsnp11_hq": False,  # HQ coverage changes the library filter
    "original_v1.05": True,
}

TSV_FIELDS = ["dataset", "label", "jobs", "repeat", "ok", "returncode", "wall_seconds",
              "user_seconds", "system_seconds", "peak_ram_kb", "peak_temp_bytes", "output_bytes",
              "records", "load_before", "same_output_as_original", "positions",
              "library_observations", "positions_per_second", "observations_per_second"]


def count_records(vcf_gz):
    """Number of VCF data records in a bgzipped VCF (0 if missing)."""
    if not os.path.exists(vcf_gz):
        return 0
    r = subprocess.run(["gzip", "-dc", vcf_gz], capture_output=True, check=False)
    return sum(1 for line in r.stdout.splitlines() if line and not line.startswith(b"#"))


def output_bytes(prefix):
    """Total size of the final output files written for one run prefix."""
    total = 0
    for suffix in [".vcf.gz", "_BS.txt.gz", "_sync.txt.gz", "_qc.tsv"]:
        if os.path.exists(prefix + suffix):
            total += os.path.getsize(prefix + suffix)
    return total


def run_matrix(spec, data_dir, results_path, jobs_list, repeats):
    """Run every configuration `repeats` times and append one TSV row per run."""
    mpileup = make_dataset(spec, data_dir)
    reference = write_reference(spec, data_dir)
    ensure_original()
    work = os.path.join(data_dir, "runs")
    os.makedirs(work, exist_ok=True)
    rows = []
    for label, argv, jobs in configurations(mpileup, reference, spec["libraries"], work, jobs_list):
        for repeat in range(1, repeats + 1):
            out_arg = [a for a in argv if a.startswith("output=")][0]
            prefix = out_arg.split("=", 1)[1]
            for suffix in [".vcf.gz", "_BS.txt.gz", "_sync.txt.gz", "_qc.tsv", "-cov-0.95.txt"]:
                if os.path.exists(prefix + suffix):
                    os.remove(prefix + suffix)
            load_before = load_average()
            measures = timing.run_timed(argv, watch_dir=work)
            records = count_records(prefix + ".vcf.gz")
            same = SAME_OUTPUT_AS_ORIGINAL[label]
            wall = measures.get("wall_seconds")
            ok = measures["ok"]
            positions = spec["positions"]
            obs = positions * spec["libraries"]
            rows.append({
                "dataset": spec["name"], "label": label, "jobs": jobs, "repeat": repeat,
                "ok": ok, "returncode": measures["returncode"],
                "wall_seconds": wall, "user_seconds": measures.get("user_seconds"),
                "system_seconds": measures.get("system_seconds"),
                "peak_ram_kb": measures.get("peak_ram_kb"),
                "peak_temp_bytes": measures.get("peak_temp_bytes"),
                "output_bytes": output_bytes(prefix), "records": records,
                "load_before": load_before, "same_output_as_original": same,
                "positions": positions, "library_observations": obs,
                "positions_per_second": (positions / wall) if (ok and wall) else None,
                "observations_per_second": (obs / wall) if (ok and wall) else None,
            })
    write_tsv(results_path, rows)
    return rows


def write_tsv(path, rows):
    """Write rows as TSV; None becomes an empty field, so a failed run is visible, not zero."""
    new = not os.path.exists(path)
    with open(path, "a", encoding="utf-8") as handle:
        if new:
            handle.write("\t".join(TSV_FIELDS) + "\n")
        for row in rows:
            cells = []
            for field in TSV_FIELDS:
                value = row[field]
                if value is None:
                    cells.append("")
                elif isinstance(value, float):
                    cells.append("%.4f" % value)
                else:
                    cells.append(str(value))
            handle.write("\t".join(cells) + "\n")


# ------------------------------------------------------------- command line


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--dataset", default="small", choices=sorted(DATASETS))
    parser.add_argument("--data-dir", default=os.path.join(HERE, "data"),
                        help="where generated datasets and run outputs are written")
    parser.add_argument("--results", default=os.path.join(HERE, "results.tsv"),
                        help="TSV file; one row per run (appended)")
    parser.add_argument("--jobs", default="1,2,4",
                        help="comma-separated worker counts (the spec asks for 1,2,4,8,16)")
    parser.add_argument("--repeats", type=int, default=3,
                        help="repeats per configuration (the machine is shared)")
    args = parser.parse_args(argv)
    jobs_list = [int(x) for x in args.jobs.split(",") if x]
    if any(j < 1 for j in jobs_list) or args.repeats < 1:
        raise SystemExit("--jobs values and --repeats must be at least 1")
    spec = dataset_spec(args.dataset)
    rows = run_matrix(spec, args.data_dir, args.results, jobs_list, args.repeats)
    failed = [r for r in rows if not r["ok"]]
    print("ran %d runs for dataset %s; %d failed" % (len(rows), spec["name"], len(failed)))
    for row in failed:
        print("FAILED: %s jobs=%s repeat=%s returncode=%s" % (
            row["label"], row["jobs"], row["repeat"], row["returncode"]))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
