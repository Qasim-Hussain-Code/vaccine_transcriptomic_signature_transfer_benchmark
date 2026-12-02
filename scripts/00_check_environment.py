#!/usr/bin/env python3
# check that python and the packages are there, then write their versions and this machine to logs/
# this takes a few seconds
#
# usage:
#   python scripts/00_check_environment.py
import importlib
import os
import platform
import shutil
import sys

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "00_check_environment"
PACKAGES = ["numpy", "pandas", "scipy", "sklearn", "matplotlib", "yaml", "requests", "openpyxl", "pyarrow", "psutil"]

################## python and packages ##################
if sys.version_info < (3, 10):
    lb.say(STAGE, f"python {platform.python_version()} is too old, please use python 3.10 or newer")
    sys.exit(1)

rows = [("python", platform.python_version())]
missing = []
for name in PACKAGES:
    try:
        mod = importlib.import_module(name)
        rows.append((name, getattr(mod, "__version__", "unknown")))
    except ImportError:
        missing.append(name)
if missing:
    lb.say(STAGE, "these packages are missing: " + ", ".join(missing))
    lb.say(STAGE, "you can make the environment with: conda env create -f config/environment.yml")
    sys.exit(1)

################## this machine ##################
import psutil

os.makedirs(lb.DATA_DIR, exist_ok=True)
os.makedirs(lb.LOG_DIR, exist_ok=True)
ram_gb = psutil.virtual_memory().total / 1024 ** 3
free_gb = shutil.disk_usage(lb.DATA_DIR).free / 1024 ** 3
machine = [("system", f"{platform.system()} {platform.release()}"),
           ("logical_cpus", str(os.cpu_count())),
           ("ram_gb", f"{ram_gb:.1f}"),
           ("free_disk_gb_at_start", f"{free_gb:.1f}")]

# the data folder held 391 MB at the end of our run
# we ask for 2 GB to be safe
if free_gb < 2:
    lb.say(STAGE, f"only {free_gb:.1f} GB free where the data go, please free some space or use --data-dir")
    sys.exit(1)

################## versions and this machine to logs/ ##################
with open(os.path.join(lb.LOG_DIR, "versions.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("package\tversion\n")
    for name, version in rows:
        fh.write(f"{name}\t{version}\n")
with open(os.path.join(lb.LOG_DIR, "machine.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("item\tvalue\n")
    for name, value in machine:
        fh.write(f"{name}\t{value}\n")

lb.say(STAGE, f"python {platform.python_version()}, {len(PACKAGES)} packages found")
lb.say(STAGE, f"{ram_gb:.1f} GB RAM, {free_gb:.1f} GB free disk")
