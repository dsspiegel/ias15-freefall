#!/bin/bash
# Re-runs the flagged original-frame runs with step logging, then replays the steps in double-double (truncation error only).
set -euo pipefail
cd "$(dirname "$0")"; D=${OUTDIR:-data}; mkdir -p build/steps
sed 's/PAIRWISE/4/;s/RELPRS/5/' $D/boost_list.txt | awk '{print $1,$2,"1e-09",0,$3}' | STEPDIR=build/steps ./build/driver runs data/ics.csv > build/steps/rerun.csv
./build/refs replay $D/replay.csv $D/replay_list.txt
