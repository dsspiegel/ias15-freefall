#!/bin/bash
# Full regeneration (about 8 minutes on an 8-core M2, 7 threads). Requires ../build.sh to have been run.
set -euo pipefail
cd "$(dirname "$0")"; ./build.sh
./build/sweep1000 ics
./build/ref1000 refs                       2>&1 | tee logs/refs.log
./build/sweep1000 runs                     >| logs/runs.log 2>&1
python3 analyze.py lists
./build/sweep1000 steps build/steps_list.txt >| logs/steps.log 2>&1
./build/ref1000 gmp build/gmp_list.txt     2>&1 | tee logs/gmp.log
./build/ref1000 replay build/steps_list.txt 2>&1 | tee logs/replay.log
python3 analyze.py
