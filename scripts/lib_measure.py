#!/usr/bin/env python3
# run one stage and write its time and peak memory to logs/<stage>.resources.tsv
# run_all.sh calls this for every stage
# the output of the stage goes straight through to the terminal and the log
#
# usage:
#   python scripts/lib_measure.py \
#       --stage 04_transfer_benchmark \
#       --out logs/04_transfer_benchmark.resources.tsv \
#       -- python scripts/04_transfer_benchmark.py
import argparse
import datetime
import subprocess
import sys
import time

import psutil

parser = argparse.ArgumentParser(description="time a command and follow its memory")
parser.add_argument("--stage", required=True)
parser.add_argument("--out", required=True)
parser.add_argument("cmd", nargs=argparse.REMAINDER)
args = parser.parse_args()
# the command of the stage is everything after --
cmd = args.cmd[1:] if args.cmd and args.cmd[0] == "--" else args.cmd

# start the stage and follow its memory until it ends
t0 = time.time()
proc = subprocess.Popen(cmd)
peak = 0
watched = psutil.Process(proc.pid)
# we add up the resident memory of the process and its children every half second
while proc.poll() is None:
    try:
        rss = watched.memory_info().rss + sum(c.memory_info().rss for c in watched.children(recursive=True))
        peak = max(peak, rss)
    except psutil.Error:
        pass
    time.sleep(0.5)
elapsed = time.time() - t0

# one header line and one row for the stage, then we exit with the code of the stage
with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("stage\telapsed_s\tpeak_rss_mb\texit_code\tfinished_at\n")
    fh.write(f"{args.stage}\t{elapsed:.0f}\t{peak / 1024 ** 2:.0f}\t{proc.returncode}\t"
             f"{datetime.datetime.now().isoformat(timespec='seconds')}\n")
sys.exit(proc.returncode)
