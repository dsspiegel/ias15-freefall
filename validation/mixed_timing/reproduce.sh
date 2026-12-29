#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C OMP_NUM_THREADS=1
if [ -e times.csv ] || [ -e pilot.csv ]; then
 echo "Existing data present. For a fresh run use a clean sibling copy of the source scripts. For timed resume use bash timing.sh." >&2
 exit 1
fi
python3 -m venv --without-pip .venv
source .venv/bin/activate
mkdir -p ic
bash build.sh
python3 run.py pilot >pilot.log
python3 search.py >search.log
python3 refine.py >refine.log
python3 common.py >common.log
python3 lock.py
bash timing.sh
python3 analyze.py
python3 report.py
python3 verify.py
