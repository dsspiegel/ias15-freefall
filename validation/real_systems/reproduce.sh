#!/bin/bash
# Full regeneration from catalog.json. Usage: PY=/path/to/python-with-numpy-and-mpmath ./reproduce.sh   (about 6 minutes on an 8-core M2)
# No random numbers are used. Restartable: finished runs in data/raw_*.csv and data/refs_*.csv are skipped; delete them to start over.
set -euo pipefail
cd "$(dirname "$0")"; PY=${PY:-python3}; [ -x build/refs ] || ./build.sh
$PY make_systems.py; ./build/driver ics < data/systems.tsv >| data/ics.csv; $PY check_ics.py
$PY - <<'P'
import csv
I = list(csv.DictReader(l for l in open("data/ics.csv") if l[0] != "#")); q = lambda c: c["N"] == "11" and c["system"] == "2001_qw322"
for n, v in (("big", [c for c in I if q(c)]), ("rest", [c for c in I if c["N"] != "3" and not q(c)]), ("cross", [c for c in I if c["N"] == "3" and c["suite"] == "1"]), ("jac", [c for c in I if c["N"] == "3"])):
    open(f"data/refids_{n}.txt", "w").write("".join(c["id"]+"\n" for c in v))
P
NTHR=5 ./build/refs nbody data/refs_nbody_big.csv data/refids_big.txt 2>&1 | tee logs/refs_big.log &
NTHR=4 ./build/refs jacobi data/refs_jacobi.csv data/refids_jac.txt 2>&1 | tee logs/refs_jac.log; wait
./build/refs nbody data/refs_nbody.csv data/refids_rest.txt; ./build/refs nbody data/refs_nbody_cross.csv data/refids_cross.txt
for s in main tight extended; do $PY run.py $s | tee logs/run_$s.log; done
$PY analyze.py boostlist; mkdir -p build/steps; STEPDIR=build/steps $PY run.py boost | tee logs/run_boost.log
./steps.sh; $PY analyze.py all | tee logs/analysis.txt; $PY make_report.py
