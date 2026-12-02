#!/usr/bin/env python3
# download every file listed in config/sources.tsv into data/download/
# files that are already there are kept
# so you can stop this stage and start it again
# the size and md5 of every file go to results/data_provenance.csv
#
# usage:
#   python scripts/01_download_data.py
#   python scripts/01_download_data.py --only gene_info,hallmark
#   python scripts/01_download_data.py --force
import argparse
import datetime
import os
import sys
import time

import pandas as pd
import requests

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "01_download_data"
# on our connection NCBI answered 403 to the default user agent of the requests library
# so we send our own
HEADERS = {"User-Agent": "vaccine-signature-benchmark/1.0"}

################## read the options ##################
parser = argparse.ArgumentParser(description="download the public files of the benchmark")
parser.add_argument("--force", action="store_true", help="download every file again")
parser.add_argument("--only", default="", help="comma separated source_id values of config/sources.tsv, the default is all of them")
args = parser.parse_args()


def fetch(url, path, tries=6):
    # we write to a .part file and rename it at the end, so a broken download never looks finished
    # the process id in the name keeps two copies of this stage from writing into the same file
    # NCBI drops slow connections now and then
    # it also answers 403 for a while when one computer asks too often
    # so we wait one minute after the first failure and twice as long after every further failure
    part = f"{path}.{os.getpid()}.part"
    for attempt in range(1, tries + 1):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=300) as r:
                r.raise_for_status()
                with open(part, "wb") as fh:
                    for block in r.iter_content(1 << 20):
                        fh.write(block)
            os.replace(part, path)
            return
        except requests.RequestException as err:
            wait = 60 * 2 ** (attempt - 1)
            lb.say(STAGE, f"try {attempt} of {tries} failed for {os.path.basename(path)} ({err})")
            if attempt == tries:
                raise
            lb.say(STAGE, f"waiting {wait} s before the next try")
            time.sleep(wait)


################## download ##################
# download what is missing, or every file with --force
os.makedirs(lb.DOWNLOAD_DIR, exist_ok=True)
src = lb.sources()
wanted = [x.strip() for x in args.only.split(",") if x.strip()]
unknown = sorted(set(wanted) - set(src["source_id"]))
if unknown:
    lb.say(STAGE, "these are not in config/sources.tsv: " + ", ".join(unknown))
    sys.exit(1)
rows = []
missing = []
for item in src.itertuples(index=False):
    path = lb.download_file(item.file)
    if wanted and item.source_id not in wanted:
        pass
    elif args.force or not os.path.exists(path):
        lb.say(STAGE, f"downloading {item.file}")
        t0 = time.time()
        fetch(item.url, path)
        lb.say(STAGE, f"{item.file} done in {time.time() - t0:.0f} s")
        # a short pause between files keeps us well under the request rate NCBI allows
        time.sleep(5)
    else:
        lb.say(STAGE, f"{item.file} is already there")
    # with --only the other files may not be there yet
    # they stay out of the table until they are downloaded
    if not os.path.exists(path):
        missing.append(item.file)
        continue
    size = os.path.getsize(path)
    md5 = lb.md5sum(path)
    # when config/sources.tsv has an md5 column, every file is checked against it
    # a different md5 is reported but does not stop the run
    # our sources.tsv has no md5 column, because GEO rebuilds its matrix files from time to time
    # and the NCBI gene table changes every day
    # the md5 of every file we used goes to results/data_provenance.csv instead
    expected = getattr(item, "md5", None)
    if isinstance(expected, str) and expected and expected != md5:
        lb.say(STAGE, f"warning, {item.file} has md5 {md5} and config/sources.tsv expects {expected}")
    day = datetime.date.fromtimestamp(os.path.getmtime(path)).isoformat()
    rows.append({"source_id": item.source_id, "file": item.file, "url": item.url, "bytes": size,
                 "md5": md5, "downloaded_on": day, "licence": item.licence})

################## provenance ##################
prov = pd.DataFrame(rows)
lb.write_csv(prov, "data_provenance.csv")
total_mb = prov["bytes"].sum() / 1024 ** 2
lb.say(STAGE, f"{len(prov)} files, {total_mb:.0f} MB in data/download")
if prov["bytes"].min() == 0:
    lb.say(STAGE, "one of the files is empty, please run this stage again")
    sys.exit(1)
if missing:
    lb.say(STAGE, f"{len(missing)} files are not downloaded yet: " + ", ".join(missing))
    if not wanted:
        sys.exit(1)
