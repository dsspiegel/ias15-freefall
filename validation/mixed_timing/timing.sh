#!/bin/bash
set -eu
cd "$(dirname "$0")"
source .venv/bin/activate
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
date >> environment.log
uptime >>environment.log
python3 run.py timed >>progress.log 2>>timing.err
date >>environment.log
uptime >>environment.log
