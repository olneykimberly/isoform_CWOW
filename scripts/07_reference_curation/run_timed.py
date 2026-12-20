#!/usr/bin/env python3
"""Run a command and record wall time, CPU time and peak memory (GNU time is not installed).

usage: run_timed.py STATS.json -- command [args...]
Peak RSS is the largest resident set of any waited-for descendant (getrusage RUSAGE_CHILDREN),
i.e. the biggest single process, not the sum over a process tree. Use sacct MaxRSS for the job.
The command's exit code is returned unchanged.
"""
import json
import resource
import subprocess
import sys
import time

if len(sys.argv) < 4 or sys.argv[2] != "--":
    sys.exit(__doc__)
stats, cmd = sys.argv[1], sys.argv[3:]
t0 = time.time()
rc = subprocess.call(cmd)
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
out = {"command": cmd, "exit_code": rc, "wall_seconds": round(time.time() - t0, 1),
       "user_cpu_seconds": round(ru.ru_utime, 1), "system_cpu_seconds": round(ru.ru_stime, 1),
       "peak_rss_gb": round(ru.ru_maxrss / 1024 ** 2, 3), "start": time.strftime("%F %T", time.localtime(t0))}
with open(stats, "w") as fh:
    json.dump(out, fh, indent=2)
sys.exit(rc)
