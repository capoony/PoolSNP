#!/usr/bin/env python3
"""Time one command with /usr/bin/time -v and collect the measures from section 14.

A run that fails (non-zero exit status) is returned as failed and must not be reported as a
timing: callers check `ok` before using any number.
"""

# Author: Martin Kapun

import os
import re
import subprocess
import tempfile
import time

TIME_BIN = "/usr/bin/time"


def _seconds(text):
    """Parse a GNU time clock value: h:mm:ss, m:ss.ss, or plain seconds."""
    parts = text.strip().split(":")
    total = 0.0
    for part in parts:
        total = total * 60 + float(part)
    return total


def parse_time_report(text):
    """Extract the measures from `/usr/bin/time -v` output. Missing fields are None."""
    def grab(pattern, convert=float):
        match = re.search(pattern, text, re.MULTILINE)
        return convert(match.group(1)) if match else None

    return {
        "wall_seconds": grab(r"Elapsed \(wall clock\) time.*?: (\S+)", _seconds),
        "user_seconds": grab(r"User time \(seconds\): (\S+)"),
        "system_seconds": grab(r"System time \(seconds\): (\S+)"),
        "peak_ram_kb": grab(r"Maximum resident set size \(kbytes\): (\d+)", int),
        "exit_status": grab(r"Exit status: (\d+)", int),
    }


def dir_size_bytes(path):
    """Total size of every regular file under path (0 if it does not exist)."""
    total = 0
    if not os.path.exists(path):
        return 0
    for root, _, files in os.walk(path):
        for name in files:
            try:
                total += os.path.getsize(os.path.join(root, name))
            except OSError:
                pass
    return total


def run_timed(argv, cwd=None, env=None, watch_dir=None):
    """Run argv under /usr/bin/time -v and return the measures, with `ok` set.

    ok is False for any non-zero exit. Callers must not report timings from a run that is not ok.
    watch_dir: directory whose total size is sampled while the command runs, reported as the
    peak temporary disk usage (transient files are seen, not only the final state).
    """
    if not os.path.exists(TIME_BIN):
        raise SystemExit("/usr/bin/time is required for benchmarks (not found at %s)" % TIME_BIN)
    with tempfile.TemporaryDirectory() as tmp:
        report = os.path.join(tmp, "time.txt")
        cmd = [TIME_BIN, "-v", "-o", report, *argv]
        started = time.time()
        proc = subprocess.Popen(cmd, cwd=cwd, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        peak_tmp = 0
        while proc.poll() is None:
            if watch_dir is not None:
                peak_tmp = max(peak_tmp, dir_size_bytes(watch_dir))
            time.sleep(0.05)
        stdout, stderr = proc.communicate()
        with open(report, encoding="utf-8", errors="replace") as handle:
            measures = parse_time_report(handle.read())
    if watch_dir is not None:
        peak_tmp = max(peak_tmp, dir_size_bytes(watch_dir))
    measures.update({
        "ok": (proc.returncode == 0 and measures["exit_status"] == 0
               and measures["wall_seconds"] is not None),
        "returncode": proc.returncode,
        "started": started,
        "peak_temp_bytes": peak_tmp,
        "stdout": stdout,
        "stderr": stderr,
    })
    return measures
