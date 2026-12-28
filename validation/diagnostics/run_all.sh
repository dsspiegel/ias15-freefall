#!/bin/bash
# Reproduces every CSV. Usage: ./build.sh && ./run_all.sh [rebound|reference|all] ; then python3 analyze.py
set -euo pipefail
cd "$(dirname "$0")"; W=${1:-all}
merge(){ out=$1; shift; awk 'FNR==1{h=0} /^#/{if(NR==FNR)print;next} !h{h=1;if(NR==FNR)print;next} {print}' "$@" > "$out.tmp"; mv "$out.tmp" "$out"; rm -f "$@"; }
if [ $W != reference ]; then
  # independent parts, at most 7 at a time
  printf '%s\n' physical0 physical1 physical2 physical3 physical4 physical5 aext 75 482 553 | xargs -P 7 -I{} sh -c './build/rebound_runs {} > logs/rebound_{}.log 2>&1'
  for k in ics runs; do o=$k; [ $k = runs ] && o=runs_triples; merge data/$o.csv data/part_${k}_{75,482,553,physical0,physical1,physical2,physical3,physical4,physical5}.csv; done
fi
if [ $W != rebound ]; then
  for a in triple_482 triple_553 physical triple_75; do ./build/reference $a > logs/ref_$a.out 2>&1; done   # each uses 6 threads
  for k in refs sensitivity replay; do merge data/$k.csv data/part_${k}_{triple_75,triple_482,triple_553,physical}.csv; done
fi
