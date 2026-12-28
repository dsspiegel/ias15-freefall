#!/bin/bash
# Usage: bash rerun.sh [workers]   (after build.sh). Repeats all 500 runs into build/rerun/ and compares them with data/rerun_runs.csv.
set -euo pipefail
cd "$(dirname "$0")"; W=${1:-2}; rm -rf build/rerun; mkdir -p build/rerun/data/shards; cd build/rerun
for s in $(seq 0 24); do for k in 0 1; do echo "rerun $k $s $((s+1))"; done; done | xargs -P "$W" -L 1 ../run7
awk 'FNR>1||NR==1' data/shards/rerun_runs_[01]_*.csv > runs.csv
python3 - <<'P'
import csv
def load(p): return {(r['system'],r['start'],r['rule']):(r['completed'],r['steps'],r['attempts'],r['rejected'],r['min_dt_hits']) for r in csv.DictReader(open(p))}
a,b=load('../../data/rerun_runs.csv'),load('runs.csv')
print('runs',len(b),'of',len(a),'| completed',sum(v[0]=='1' for v in b.values()),'| same completion, steps, retries and floor hits as the archive',sum(a[k]==b.get(k) for k in a))
P
