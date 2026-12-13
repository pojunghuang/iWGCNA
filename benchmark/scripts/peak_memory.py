#!/usr/bin/env python3
"""Run a command inside the container and record its peak memory.

Replaces GNU `time -f %M` (not installed in the images; outside the container it would only
measure the `docker` client). Uses only the Python standard library, and runs with the system
/usr/bin/python3 that both images contain.

Usage:  peak_memory.py <out_csv_row_file> -- <command> [args...]

Writes one line "peak_rss_kb,cgroup_peak_kb,wall_seconds,exit_status":
  peak_rss_kb     maximum resident set size of the largest process in the command's process
                  tree (getrusage RUSAGE_CHILDREN ru_maxrss; the same value GNU time %M reports)
  cgroup_peak_kb  peak memory of the whole container (cgroup v2 memory.peak; includes page
                  cache); NA if the kernel does not provide it
  exit_status     exit status of the command (128 + signal number if it was killed)
"""
import resource
import subprocess
import sys
import time
from pathlib import Path

if len(sys.argv) < 4 or sys.argv[2] != "--":
    sys.exit("usage: peak_memory.py <out_file> -- <command> [args...]")
out_file, cmd = sys.argv[1], sys.argv[3:]

start = time.monotonic()
status = subprocess.call(cmd)
wall = time.monotonic() - start
if status < 0:  # killed by a signal (for example the OOM killer)
    status = 128 - status

peak_rss_kb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss  # kB on Linux
try:
    cgroup_peak_kb = int(Path("/sys/fs/cgroup/memory.peak").read_text()) // 1024
except (OSError, ValueError):
    cgroup_peak_kb = "NA"

Path(out_file).write_text(f"{peak_rss_kb},{cgroup_peak_kb},{wall:.3f},{status}\n")
sys.exit(status)
